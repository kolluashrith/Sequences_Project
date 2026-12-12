"""Benchmarks the four sampling schemes on one or more genomes.

For every genome and every scheme (random minimizer, closed syncmer,
frequency-based minimizer, BPE) it measures:

  density       selected k-mers per k-mer position on the reference
  spacing       distribution of gaps between consecutive selected positions
                (mean, percentiles, max gap) plus a full gap histogram
  index memory  size of the seed index built from the reference, in bytes
  runtime       fit (training), sampling the reference, building the index,
                and per-read sampling and mapping
  conservation  per read: of the seeds the reference has over the read's true
                span, the fraction that the (mutated) read also selects at the
                same reference position with the same k-mer
  accuracy      each read is mapped to the original reference by seed voting and
                is called correct, wrong, ambiguous or unmapped
  divergence    conservation and accuracy are reported as curves against
                divergence: per mutation burden (the folders made by
                scripts/write_mutated_reads.sh) and per read divergence
                bucket, labelled with real-world ranges

How each scheme is used
  Every scheme is a k-mer sampler with the same k, so seeds are comparable:
  a selected position p means the seed seq[p : p+k].
    minimizer   (w, k)-minimizer, minimizers/minimizer.py
    syncmer     closed syncmer with s = k - w, syncmers/closed_syncmer.py.
                Its expected density 2/(k-s+1) = 2/(w+1) matches the minimizers.
    freqmin     frequency-based (w, k)-minimizer, freq_minimizers/freq_minimizer.py
    bpe         BPE token start positions, bpe/bpe_tokenizer.py; the seed is the
                k-mer starting at each token boundary. The vocabulary size is
                chosen so the density on the reference is as close as possible
                to 2/(w+1), so all four schemes are compared at matched density.
  Density sweep: everything above is repeated for each w in WINDOWS (set near
  the top of this file, w = 4, 6, 8, 10, 12, i.e. densities 0.40 to 0.15), and
  every output row carries w, the target density and the measured density.
  A scheme whose density is more than 10% off the target is marked
  matched = no (BPE cannot go below about 0.16 even at 16,384 tokens).
  Mutation burdens are whatever reads/mutated/<burden>/ folders exist.
  Fitting happens once, on the original reference, and is then frozen:
  k-mer counts for freqmin, merges for BPE (loaded from
  results/bpe/merges/<genome>_16384.tsv if it exists, otherwise trained).
  The reference index is built with the frozen scheme, and every read, exact
  or mutated, is sampled with the same frozen scheme.

Coordinates
  The same per-record coordinates as test_harness/fastq_sim.py: each FASTA
  record is uppercased and leading/trailing N's are stripped (so chr21 starts
  at its first non-N base). Each record is then split at every non-ACGT
  character, and each scheme runs on each ACGT stretch on its own, so no seed
  contains an N and no seed spans two records or an N gap.

Mapping (the design of the earlier Java harness)
  Every read seed is looked up in the index; seeds with more than MAX_OCC
  reference hits are skipped as repeats. Each hit votes for the diagonal
  (reference position - read position). Diagonals are grouped in bins of BAND
  bases and a candidate locus is two adjacent bins, so a small indel does not
  split the votes. The score is the number of distinct read seeds in it.
    unmapped   no usable hit
    ambiguous  another, non-overlapping candidate has the same best score
    correct    the best candidate contains a hit exactly at the read seed's
               true reference position (taken from the CIGAR in the read name)
    wrong      otherwise

Reads
  Reads whose true span touches an N gap of the reference are left out, since
  fastq_sim.py replaces inner N's with A's and such reads have no real source.
  For genomes/<group>/<name>.fna the reads are taken from
    reads/exact/<group>/<name>.fastq             (divergence 0)
    reads/mutated/<burden>/<group>/<name>.fastq  (one file per burden)
  Read names must be in the fastq_sim.py format:
    <id> <record>:<ref_start>-<ref_end> [CIGAR]
  By default MAX_READS reads are used per file, evenly spread over the file
  (every n-th read); --max-reads 0 uses all of them.

Output, in results/benchmark/<genome>/ (tab-separated):
  schemes.tsv      one row per scheme and w: parameters, density, spacing, index,
                   runtimes
  gaps.tsv         gap histogram: scheme, w, gap, count
  burden.tsv       one row per scheme, w and burden: accuracy, conservation, timing
  divergence.tsv   one row per scheme, w and per-read divergence bucket
A short summary is also printed.

Usage, from the repo root:
  python3 test_harness/benchmark.py genomes/bacteria/mycoplasma.fna
  python3 test_harness/benchmark.py genomes/bacteria --max-reads 0
  python3 test_harness/benchmark.py genomes/bacteria/ecoli.fna --k 15

AI Disclosure: Claude was used to separate out code into methods that could easily be read by graders. It also optimized some of my old methods by using packages that do it better. Basically a lot of organizational and error checking stuff was aided by AI. Again, it was verified and implemented by us.
"""

import argparse
import bisect
import re
import sys
import time
from array import array
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(ROOT))

from fastq_sim import collect_inputs, read_fasta  # noqa: E402
from minimizers.minimizer import extract_minimizers  # noqa: E402
from syncmers.closed_syncmer import closed_syncmers  # noqa: E402
from freq_minimizers.freq_minimizer import count_kmers, extract_freq_minimizers  # noqa: E402
from bpe.bpe_tokenizer import BPETokenizer, read_fastq  # noqa: E402

BAND = 32            # diagonal bin width, bases
MAX_OCC = 1000       # seeds with more reference hits than this are skipped
MAX_READS = 2000     # default reads per FASTQ file
RECORD_GAP = 10_000  # spacing between records in the global index coordinates
BPE_TRAIN_VOCAB = 16384

# Density sweep. Each w gives one matched target density 2/(w+1):
#   w = 4, 6, 8, 10, 12  ->  0.400, 0.286, 0.222, 0.182, 0.154
# Closed syncmers use s = k - w, so they need w < k; for w >= k they are skipped.
WINDOWS = [4, 6, 8, 10, 12]
MATCH_TOLERANCE = 0.10   # density within 10% of the target counts as matched

ACGT_RUN = re.compile("[ACGT]+")
CIGAR_OP = re.compile(r"(\d+)([=XID])")

# Real-world divergence ranges used to label burdens and per-read buckets.
DIVERGENCE_BUCKETS = [
    (0.0, 0.0, "0% (exact)"),
    (0.0, 0.001, "0-0.1% (below Illumina error)"),
    (0.001, 0.01, "0.1-1% (Illumina error)"),
    (0.01, 0.03, "1-3% (strain variation)"),
    (0.03, 0.05, "3-5% (up to species boundary, 95% ANI)"),
    (0.05, 0.15, "5-15% (beyond species boundary; long-read error)"),
    (0.15, float("inf"), ">15%"),
]


def divergence_label(d):
    if d == 0:
        return DIVERGENCE_BUCKETS[0][2]
    for lo, hi, label in DIVERGENCE_BUCKETS[1:]:
        if lo <= d < hi:
            return label
    return DIVERGENCE_BUCKETS[-1][2]


# --------------------------------------------------------------- reference

class Reference:
    """Records in fastq_sim coordinates, split into ACGT stretches."""

    def __init__(self, path):
        self.names, self.seqs, self.base = [], [], []
        self.segments = []          # (record index, start0, sequence)
        self.seg_starts = []        # per record: sorted ACGT stretch starts
        self.seg_ends = []          # per record: matching ends (exclusive)
        offset = 0
        for rid, raw in read_fasta(path):
            seq = raw.upper().strip("N")
            r = len(self.names)
            self.names.append(rid)
            self.seqs.append(seq)
            self.base.append(offset)
            offset += len(seq) + RECORD_GAP
            self.seg_starts.append([])
            self.seg_ends.append([])
            for m in ACGT_RUN.finditer(seq):
                self.segments.append((r, m.start(), m.group()))
                self.seg_starts[r].append(m.start())
                self.seg_ends[r].append(m.end())
        self.index_of = {n: i for i, n in enumerate(self.names)}
        self.acgt_bases = sum(len(s) for _, _, s in self.segments)

    def in_one_stretch(self, r, start, end):
        """True if 0-based inclusive [start, end] has only ACGT reference bases."""
        i = bisect.bisect_right(self.seg_starts[r], start) - 1
        return i >= 0 and end < self.seg_ends[r][i]


# ----------------------------------------------------------------- schemes
# Each adapter returns 0-based k-mer start positions in the sequence it is given
# (a read or one ACGT stretch of the reference). The scheme files are unchanged.

class Minimizer:
    name = "minimizer"

    def __init__(self, k, w):
        self.k, self.w = k, w
        self.params = f"k={k} w={w}"

    def fit(self, ref):
        pass

    def sample(self, seq):
        if len(seq) < self.k:
            return []
        return [p - 1 for p, _ in extract_minimizers(seq, self.k, self.w)]


class Syncmer:
    name = "syncmer"

    def __init__(self, k, w):
        self.k, self.s = k, k - w
        if self.s < 1:
            raise ValueError("closed syncmers need s = k - w >= 1 (choose w < k)")
        self.params = f"k={k} s={self.s}"

    def fit(self, ref):
        pass

    def sample(self, seq):
        return [p - 1 for p, _ in closed_syncmers(seq, self.k, self.s)]


class FreqMinimizer:
    name = "freqmin"

    def __init__(self, k, w, counts):
        self.k, self.w = k, w
        self.params = f"k={k} w={w}"
        self.counts = counts

    @staticmethod
    def fit(ref, k):
        """k-mer counts of the whole reference; done once and shared by every w."""
        counts = Counter()
        for _, _, s in ref.segments:
            if len(s) >= k:
                counts.update(count_kmers(s, k))
        return counts

    def sample(self, seq):
        if len(seq) < self.k:
            return []
        return [p - 1 for p, _ in extract_freq_minimizers(seq, self.k, self.w, self.counts)]


class BPE:
    name = "bpe"

    def __init__(self, k, w, fitted):
        tok, swept, acgt_bases, self.fit_note = fitted
        self.k = k
        target = 2 / (w + 1)
        # Match density: the vocabulary size whose token density on the reference
        # (token starts per ACGT base) is closest to 2/(w+1). Below about 0.16
        # even the largest vocabulary is too dense; the row is then not matched.
        best = min(swept, key=lambda v: abs(swept[v][0] / acgt_bases - target))
        self.tok = tok.truncated(best)
        self.params = f"k={k} vocab={best}"

    @staticmethod
    def fit(ref, genome_name):
        """Loads or trains the merges once and measures token density at many
        vocabulary sizes; shared by every w."""
        merges = ROOT / "results" / "bpe" / "merges" / f"{genome_name}_{BPE_TRAIN_VOCAB}.tsv"
        if merges.is_file():
            tok = BPETokenizer.load(merges)
            note = f"merges from {merges.relative_to(ROOT)}"
        else:
            tok = BPETokenizer.train("N".join(ref.seqs), BPE_TRAIN_VOCAB)
            note = f"trained to {BPE_TRAIN_VOCAB}"
        sizes = sorted({min(v, tok.vocab_size) for v in
                        [4 * 2 ** i for i in range(13)] + list(range(64, tok.vocab_size + 1, 64))
                        } | {tok.vocab_size})
        swept = tok.sweep("N".join(ref.seqs), sizes)
        return tok, swept, ref.acgt_bases, note

    def sample(self, seq):
        last = len(seq) - self.k
        return [p - 1 for p in self.tok.select(seq) if p - 1 <= last]


# --------------------------------------------------------- reference metrics

def sample_reference(scheme, ref):
    """Returns ({record: sorted array of 0-based seed starts}, gap Counter)."""
    positions = [array("l") for _ in ref.names]
    gaps = Counter()
    for r, start, seg in ref.segments:
        sel = scheme.sample(seg)
        out = positions[r]
        prev = None
        for p in sel:
            out.append(start + p)
            if prev is not None:
                gaps[p - prev] += 1
            prev = p
    return positions, gaps


def build_index(ref, positions, k):
    index = defaultdict(list)
    for r, pos in enumerate(positions):
        seq, base = ref.seqs[r], ref.base[r]
        for p in pos:
            index[seq[p:p + k]].append(base + p)
    return dict(index)


def index_bytes(index, k):
    """(Python bytes, compact bytes). Python bytes: the dict, its keys, lists
    and ints as measured by sys.getsizeof (this jumps when the dict resizes, so
    compare schemes on the compact size). Compact: what a packed index would
    take: 2 bits per base per distinct k-mer, a 4-byte offset per distinct
    k-mer and a 4-byte position per entry."""
    size = sys.getsizeof(index)
    gs = sys.getsizeof
    for key, hits in index.items():
        size += gs(key) + gs(hits)
        for h in hits:
            size += gs(h)
    entries = sum(len(h) for h in index.values())
    compact = len(index) * ((2 * k + 7) // 8 + 4) + entries * 4
    return size, compact


def percentile(sorted_counts, q):
    """q-th percentile of a gap histogram given as sorted (gap, count) pairs."""
    total = sum(c for _, c in sorted_counts)
    target = q * total
    run = 0
    for g, c in sorted_counts:
        run += c
        if run >= target:
            return g
    return 0


# -------------------------------------------------------------------- reads

def find_read_files(genome, reads_dir):
    """[(burden, path)] for the exact and mutated reads of one genome."""
    group, name = genome.parent.name, genome.stem
    out = []
    exact = reads_dir / "exact" / group / f"{name}.fastq"
    if exact.is_file():
        out.append((0.0, exact))
    mutated = reads_dir / "mutated"
    if mutated.is_dir():
        for d in mutated.iterdir():
            f = d / group / f"{name}.fastq"
            if d.name.startswith(".") or not f.is_file():
                continue
            try:
                out.append((float(d.name), f))
            except ValueError:
                pass
    return sorted(out)


def load_reads(path, max_reads):
    reads = list(read_fastq(path))
    if max_reads and len(reads) > max_reads:
        step = len(reads) / max_reads
        reads = [reads[int(i * step)] for i in range(max_reads)]
    return reads


class TrueAlignment:
    """Where a read really comes from, parsed from its fastq_sim name."""
    __slots__ = ("record", "ref_start", "ref_end", "ref_of", "match_runs", "divergence")

    def __init__(self, name, read_len, ref):
        fields = name.split()
        rec, _, span = fields[1].rpartition(":")
        if rec not in ref.index_of or span == "*-*":
            raise ValueError("unplaceable read")
        self.record = ref.index_of[rec]
        a, b = span.split("-")
        self.ref_start, self.ref_end = int(a) - 1, int(b) - 1     # 0-based inclusive
        cigar = fields[2] if len(fields) > 2 else f"{read_len}="
        self.ref_of = [-1] * read_len   # read offset -> 0-based ref position (-1: insertion)
        self.match_runs = []            # (ref start, read start, length) of '=' runs
        q, r, edits = 0, self.ref_start, 0
        for n, op in CIGAR_OP.findall(cigar):
            n = int(n)
            if op in "=X":
                if op == "=":
                    self.match_runs.append((r, q, n))
                else:
                    edits += n
                for i in range(n):
                    self.ref_of[q + i] = r + i
                q += n
                r += n
            elif op == "I":
                q += n
                edits += n
            else:
                r += n
                edits += n
        self.divergence = edits / read_len if read_len else 0.0


def map_read(seq, sel, aln, index, k, base):
    """Returns 'correct', 'wrong', 'ambiguous' or 'unmapped'."""
    bins = defaultdict(list)
    for q in sel:
        hits = index.get(seq[q:q + k])
        if not hits or len(hits) > MAX_OCC:
            continue
        for p in hits:
            bins[(p - q) // BAND].append((q, p))
    if not bins:
        return "unmapped"
    scores = {}
    for b in bins:
        for start in (b - 1, b):
            if start not in scores:
                qs = {q for q, _ in bins.get(start, ())}
                qs.update(q for q, _ in bins.get(start + 1, ()))
                scores[start] = len(qs)
    best = max(scores.values())
    tops = sorted(b for b, s in scores.items() if s == best)
    win = tops[0]
    if any(b - win >= 2 for b in tops):
        return "ambiguous"
    true_base = base[aln.record]
    for b in (win, win + 1):
        for q, p in bins.get(b, ()):
            t = aln.ref_of[q]
            if t >= 0 and p == true_base + t:
                return "correct"
    return "wrong"


def conservation(sel, aln, ref_positions, k):
    """(reference seeds over the span, seeds with no mutation inside,
    seeds the read also selects at the same reference position)."""
    pos = ref_positions[aln.record]
    lo = bisect.bisect_left(pos, aln.ref_start)
    hi = bisect.bisect_right(pos, aln.ref_end - k + 1)
    if hi <= lo:
        return 0, 0, 0
    selected = set(sel)
    runs = aln.match_runs
    run_starts = [r for r, _, _ in runs]
    intact = conserved = 0
    for p in pos[lo:hi]:
        i = bisect.bisect_right(run_starts, p) - 1
        if i < 0:
            continue
        r0, q0, n = runs[i]
        if p + k <= r0 + n:          # whole k-mer inside one '=' run
            intact += 1
            if q0 + (p - r0) in selected:
                conserved += 1
    return hi - lo, intact, conserved


class Tally:
    def __init__(self):
        self.reads = 0
        self.calls = Counter()
        self.divergence = 0.0
        self.cons_sum = self.ideal_sum = 0.0
        self.cons_reads = 0
        self.zero_conserved = 0
        self.ref_seeds = self.intact = self.conserved = 0
        self.read_seeds = self.read_bases = 0
        self.sample_s = self.map_s = 0.0

    def add(self, call, aln, n_ref, n_intact, n_cons, n_sel, read_len):
        self.reads += 1
        self.calls[call] += 1
        self.divergence += aln.divergence
        self.read_seeds += n_sel
        self.read_bases += read_len
        if n_ref:
            self.cons_reads += 1
            self.cons_sum += n_cons / n_ref
            self.ideal_sum += n_intact / n_ref
            self.ref_seeds += n_ref
            self.intact += n_intact
            self.conserved += n_cons
        if n_cons == 0:
            self.zero_conserved += 1

    HEADER = ["reads", "mean_divergence", "correct", "wrong", "ambiguous", "unmapped",
              "conservation", "ideal_conservation", "conserved_of_intact",
              "zero_conserved_reads", "read_density", "read_sample_us", "map_us"]

    def row(self):
        n = self.reads or 1
        c = self.cons_reads or 1
        return [self.reads, f"{self.divergence / n:.5f}",
                *(f"{self.calls[x] / n:.4f}" for x in ("correct", "wrong", "ambiguous", "unmapped")),
                f"{self.cons_sum / c:.4f}", f"{self.ideal_sum / c:.4f}",
                f"{self.conserved / self.intact:.4f}" if self.intact else "NA",
                f"{self.zero_conserved / n:.4f}",
                f"{self.read_seeds / self.read_bases:.4f}" if self.read_bases else "NA",
                f"{1e6 * self.sample_s / n:.1f}", f"{1e6 * self.map_s / n:.1f}"]


# --------------------------------------------------------------------- main

def write_tsv(path, header, rows):
    with open(path, "w") as f:
        f.write("\t".join(header) + "\n")
        for row in rows:
            f.write("\t".join(str(x) for x in row) + "\n")


def run_scheme(scheme, fit_s, w, target, ref, reads, k, kmer_positions,
               scheme_rows, gap_rows, burden_rows, div_rows):
    """Reference metrics, index and read metrics for one scheme at one density."""
    t1 = time.perf_counter()
    positions, gaps = sample_reference(scheme, ref)
    t2 = time.perf_counter()
    index = build_index(ref, positions, k)
    t3 = time.perf_counter()
    py_bytes, compact_bytes = index_bytes(index, k)

    n_sel = sum(len(p) for p in positions)
    entries = sum(len(h) for h in index.values())
    repeats = sum(1 for h in index.values() if len(h) > MAX_OCC)
    hist = sorted(gaps.items())
    n_gaps = sum(c for _, c in hist)
    mean_gap = sum(g * c for g, c in hist) / n_gaps if n_gaps else 0
    sd_gap = (sum(c * (g - mean_gap) ** 2 for g, c in hist) / n_gaps) ** 0.5 if n_gaps else 0
    density = n_sel / kmer_positions if kmer_positions else 0
    matched = "yes" if abs(density - target) <= MATCH_TOLERANCE * target else "no"
    lead = [scheme.name, scheme.params, w, f"{target:.4f}"]
    scheme_rows.append([
        *lead, n_sel, kmer_positions, f"{density:.4f}", matched,
        f"{mean_gap:.2f}", f"{sd_gap:.2f}",
        percentile(hist, 0.5), percentile(hist, 0.9), percentile(hist, 0.99),
        hist[-1][0] if hist else 0, len(index), entries, repeats,
        py_bytes, compact_bytes, f"{fit_s:.2f}", f"{t2 - t1:.2f}", f"{t3 - t2:.2f}"])
    gap_rows.extend([scheme.name, w, g, c] for g, c in hist)
    flag = "" if matched == "yes" else "  (density NOT matched)"
    print(f"  {scheme.name:9s} {scheme.params:16s} density {density:.4f}  "
          f"max gap {hist[-1][0] if hist else 0:4d}  index {py_bytes / 1e6:.1f} MB "
          f"(compact {compact_bytes / 1e6:.1f} MB)  sample {t2 - t1:.1f}s{flag}")

    by_bucket = defaultdict(Tally)
    for burden, rs in reads:
        tally = Tally()
        for seq, aln in rs:
            s0 = time.perf_counter()
            sel = scheme.sample(seq)
            s1 = time.perf_counter()
            call = map_read(seq, sel, aln, index, k, ref.base)
            s2 = time.perf_counter()
            counts = conservation(sel, aln, positions, k)
            for t in (tally, by_bucket[divergence_label(aln.divergence)]):
                t.add(call, aln, *counts, len(sel), len(seq))
                t.sample_s += s1 - s0
                t.map_s += s2 - s1
        r = tally.row()
        burden_rows.append([*lead, f"{density:.4f}", burden, divergence_label(burden), *r])
        print(f"    burden {burden:<6g} correct {r[2]} wrong {r[3]} ambiguous {r[4]} "
              f"unmapped {r[5]}  conservation {r[6]} (ideal {r[7]})  "
              f"zero-conserved {r[9]}")
    for _, _, label in DIVERGENCE_BUCKETS:
        if label in by_bucket:
            div_rows.append([*lead, f"{density:.4f}", label, *by_bucket[label].row()])


def benchmark_genome(genome, args):
    name = genome.stem
    print(f"== {name}")
    ref = Reference(genome)
    read_files = find_read_files(genome, args.reads_dir)
    if not read_files:
        print(f"  no reads found under {args.reads_dir} for {genome.parent.name}/{name}; "
              "only reference metrics will be reported")
    reads = []
    for burden, path in read_files:
        rs = []
        bad = in_gap = 0
        for rname, seq in load_reads(path, args.max_reads):
            try:
                aln = TrueAlignment(rname, len(seq), ref)
            except (ValueError, IndexError):
                bad += 1
                continue
            # Reads over an N gap of the reference (fastq_sim turns inner N's into
            # A's) have no real source, so they are left out.
            if not ref.in_one_stretch(aln.record, aln.ref_start, aln.ref_end):
                in_gap += 1
                continue
            rs.append((seq, aln))
        reads.append((burden, rs))
        note = (f", {in_gap} over N gaps left out" if in_gap else "") + \
               (f", {bad} unparseable left out" if bad else "")
        print(f"  reads: burden {burden:g}: {len(rs)} from {path}{note}")

    out_dir = args.out_dir / name
    out_dir.mkdir(parents=True, exist_ok=True)
    k = args.k
    t0 = time.perf_counter()
    counts = FreqMinimizer.fit(ref, k)
    freq_fit = time.perf_counter() - t0
    t0 = time.perf_counter()
    bpe_fitted = BPE.fit(ref, name)
    bpe_fit = time.perf_counter() - t0
    print(f"  fit once: freqmin counts {freq_fit:.1f}s, bpe {bpe_fit:.1f}s ({bpe_fitted[3]})")

    scheme_rows, gap_rows, burden_rows, div_rows = [], [], [], []
    kmer_positions = sum(max(0, len(s) - k + 1) for _, _, s in ref.segments)
    for w in WINDOWS:
        target = 2 / (w + 1)
        print(f"  -- w={w}, target density {target:.4f}")
        schemes = [(Minimizer(k, w), 0.0)]
        if w < k:
            schemes.append((Syncmer(k, w), 0.0))
        else:
            print("  syncmer   skipped: needs w < k (s = k - w)")
        schemes += [(FreqMinimizer(k, w, counts), freq_fit), (BPE(k, w, bpe_fitted), bpe_fit)]
        for scheme, fit_s in schemes:
            run_scheme(scheme, fit_s, w, target, ref, reads, k, kmer_positions,
                       scheme_rows, gap_rows, burden_rows, div_rows)

    write_tsv(out_dir / "schemes.tsv",
              ["scheme", "params", "w", "target_density", "selected", "kmer_positions",
               "density", "matched",
               "mean_gap", "sd_gap", "p50_gap", "p90_gap", "p99_gap", "max_gap",
               "distinct_seeds", "index_entries", f"seeds_over_{MAX_OCC}",
               "index_bytes_python", "index_bytes_compact",
               "fit_s", "ref_sample_s", "index_build_s"], scheme_rows)
    write_tsv(out_dir / "gaps.tsv", ["scheme", "w", "gap", "count"], gap_rows)
    write_tsv(out_dir / "burden.tsv",
              ["scheme", "params", "w", "target_density", "density", "burden",
               "divergence_range", *Tally.HEADER], burden_rows)
    write_tsv(out_dir / "divergence.tsv",
              ["scheme", "params", "w", "target_density", "density", "read_divergence",
               *Tally.HEADER], div_rows)
    print(f"  wrote {out_dir}/schemes.tsv, gaps.tsv, burden.tsv, divergence.tsv")


def main():
    parser = argparse.ArgumentParser(
        description="Benchmark minimizer, closed syncmer, frequency minimizer and BPE sampling on genomes and their simulated reads.")
    parser.add_argument("genomes", nargs="+", help="FASTA files or folders of them")
    parser.add_argument("--k", type=int, default=15, help="seed length (default: 15)")
    parser.add_argument("--max-reads", type=int, default=MAX_READS, help=f"reads used per FASTQ file, 0 for all (default: {MAX_READS})")
    parser.add_argument("--reads-dir", type=Path, default=ROOT / "reads", help="folder with exact/ and mutated/ reads (default: reads)")
    parser.add_argument("--out-dir", type=Path, default=ROOT / "results" / "benchmark", help="output folder (default: results/benchmark)")
    args = parser.parse_args()
    if args.k <= 0:
        parser.error("k must be positive")
    genomes = [g for g in collect_inputs(args.genomes) if not g.name.startswith("._")]
    if not genomes:
        sys.exit("No FASTA files found.")
    for genome in genomes:
        benchmark_genome(genome, args)


if __name__ == "__main__":
    main()
