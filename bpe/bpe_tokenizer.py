"""Greedy byte-pair-encoding (BPE) tokenizer for DNA.

BPE splits a DNA sequence into variable-length tokens learned from a training genome.
It is the third sampling scheme in this project, next to minimizers and closed
syncmers: each token's start position (a "token boundary") plays the role of a
selected position.

How it works
  Training: start from the four bases A, C, G, T. Repeatedly count every adjacent
  pair of tokens, merge the most frequent pair into a new token everywhere it occurs
  (left to right, non-overlapping), and record the merge. Stop at the requested
  vocabulary size, or earlier if no pair occurs at least twice. Ties go to the pair
  with the smaller (left id, right id), so training is deterministic.

  Encoding: apply the learned merges to a new sequence, in the order they were
  learned. The result is a partition of the sequence into tokens.

  Vocabulary size = 4 bases + number of merges. The merges for a smaller vocabulary
  are always the first merges of a larger one, so one training run gives every
  smaller vocabulary too (see BPETokenizer.truncated and BPETokenizer.sweep).

Conventions
  - Positions are 1-based (position p is sequence[p-1]), in the coordinates of the
    sequence you pass in. This matches the other schemes and the test harness.
  - Lowercase bases are read as uppercase. Any other character (N, etc.) is a hard
    break: it belongs to no token, and no token spans it.
  - read_fasta joins the records of a multi-record FASTA (e.g. chromosome + plasmid)
    with an N between them, so no token spans two records.

Using it from Python (run from the repo root):

    from bpe.bpe_tokenizer import BPETokenizer, read_fasta

    tok = BPETokenizer.train(read_fasta("genomes/bacteria/ecoli.fna"), 4096)
    tok.save("ecoli_4096.tsv")
    tok = BPETokenizer.load("results/bpe/merges/ecoli_16384.tsv").truncated(4096)

    tokens = tok.encode("ACGTTGCA...")       # list of Token(position, length, seq, id)
    starts = tok.select("ACGTTGCA...")       # token start positions only (list of int)
    seeds  = tok.seeds("ACGTTGCA...", 8)     # tokens of at least 8 bases, e.g. as mapping seeds

Functions you can use
  BPETokenizer.train(sequence, vocab_size)  learn merges from a sequence
  BPETokenizer.load(path) / tok.save(path)  read / write a merges file
  tok.truncated(vocab_size)                 the same tokenizer with fewer merges
  tok.encode(sequence)                      tokens covering the sequence
  tok.select(sequence)                      token start positions (1-based)
  tok.seeds(sequence, min_length)           tokens of at least min_length bases
  tok.sweep(sequence, sizes)                token count and longest token at several
                                            vocabulary sizes, in one pass
  tok.vocab_size, tok.num_merges, tok.token_string(id), tok.merges
  read_fasta(path)                          one sequence from a FASTA file (.gz too)
  read_fastq(path)                          (name, sequence) for each read (.gz too)

encode, select and seeds are fast enough to call once per read: a 300 bp read takes
well under a millisecond.

Command line (run from the repo root):
  python3 bpe/bpe_tokenizer.py train  <train.fasta> <vocab_size> <merges.tsv> [max_train_bases]
  python3 bpe/bpe_tokenizer.py encode <merges.tsv> <input.fasta> [vocab_size]
  python3 bpe/bpe_tokenizer.py sweep  <merges.tsv> <input.fasta> <v1,v2,...>

  train   writes the merges file and prints a summary to stderr.
  encode  prints one line per token: position (1-based), length, token (tab-separated).
  sweep   prints, per vocabulary size: tokens, bases, density (tokens / bases),
          mean token length and longest token.

The merges file format is the same as the earlier Java version, so merges files in
results/bpe/merges/ work with this code unchanged.
"""

import gzip
import heapq
import re
import sys
import time
from array import array
from collections import namedtuple

NUM_BASES = 4
BASES = "ACGT"

# A, C, G, T (either case) -> 0..3; everything else -> 255 (a break)
_BASE_CODES = bytes(
    {ord("A"): 0, ord("C"): 1, ord("G"): 2, ord("T"): 3,
     ord("a"): 0, ord("c"): 1, ord("g"): 2, ord("t"): 3}.get(i, 255) for i in range(256))
_BREAK_RUN = re.compile(rb"\xff+")

Token = namedtuple("Token", "position length seq id")
Token.__doc__ = "One token: start position (1-based), length in bases, sequence, token id."


def _key(left, right):
    return (left << 32) | right


class _SymbolList:
    """Current tokens as a linked list over sequence positions.

    sym[i] is the id of the token starting at position i, or -1 if no token starts
    there (merged into the token on its left, or a break character)."""

    __slots__ = ("sym", "prev", "next")

    def __init__(self, sequence):
        codes = sequence.encode("ascii", "replace").translate(_BASE_CODES)
        n = len(codes)
        self.sym = array("i", iter(codes))  # iter: one int per byte, not raw bytes
        self.next = array("i", range(1, n + 1))
        self.prev = array("i", range(-1, n - 1))
        if n:
            self.next[n - 1] = -1
        for m in _BREAK_RUN.finditer(codes):
            s, e = m.span()
            self.sym[s:e] = array("i", [-1]) * (e - s)
            self.next[s:e] = array("i", [-1]) * (e - s)
            self.prev[s:e] = array("i", [-1]) * (e - s)
            if s > 0:
                self.next[s - 1] = -1
            if e < n:
                self.prev[e] = -1

    def pair_positions(self):
        """{pair key: array of positions} for every adjacent pair of bases."""
        sym, nxt = self.sym, self.next
        out = {}
        for i in range(len(sym) - 1):
            a = sym[i]
            if a >= 0 and nxt[i] != -1:
                k = _key(a, sym[i + 1])
                lst = out.get(k)
                if lst is None:
                    out[k] = lst = array("i")
                lst.append(i)
        return out


class BPETokenizer:
    """A trained BPE vocabulary: an ordered list of merges.

    Merge r joins tokens (left, right) into the new token with id 4 + r."""

    def __init__(self, merges=()):
        self._merges = []
        self._vocab = list(BASES)
        self._ranks = None  # pair key -> merge rank, built when first needed
        for left, right in merges:
            self._add_merge(left, right)

    # ---------------------------------------------------------------- basics

    @property
    def vocab_size(self):
        return len(self._vocab)

    @property
    def num_merges(self):
        return len(self._merges)

    @property
    def merges(self):
        """The merges in learned order, as (left id, right id) tuples."""
        return list(self._merges)

    def token_string(self, token_id):
        return self._vocab[token_id]

    def _add_merge(self, left, right):
        if not (0 <= left < len(self._vocab) and 0 <= right < len(self._vocab)):
            raise ValueError(f"merge refers to an unknown token id: {left}, {right}")
        self._merges.append((left, right))
        self._vocab.append(self._vocab[left] + self._vocab[right])
        self._ranks = None
        return len(self._vocab) - 1

    def truncated(self, vocab_size):
        """The same tokenizer using only its first (vocab_size - 4) merges."""
        if vocab_size < NUM_BASES:
            raise ValueError(f"vocabulary size must be at least {NUM_BASES}")
        return BPETokenizer(self._merges[:vocab_size - NUM_BASES])

    # -------------------------------------------------------------- training

    @classmethod
    def train(cls, sequence, vocab_size):
        """Learns merges from sequence until the vocabulary has vocab_size tokens,
        or until no adjacent pair occurs at least twice."""
        if vocab_size < NUM_BASES:
            raise ValueError(f"vocabulary size must be at least {NUM_BASES}")
        tok = cls()
        s = _SymbolList(sequence)
        sym, prev, nxt = s.sym, s.prev, s.next
        occ = s.pair_positions()
        counts = {k: len(v) for k, v in occ.items()}
        # max-heap via negated counts; ties -> smaller (left, right), i.e. smaller key
        heap = [(-c, k) for k, c in counts.items()]
        heapq.heapify(heap)

        while tok.vocab_size < vocab_size:
            best = None
            while heap:
                neg, k = heapq.heappop(heap)
                if counts.get(k, 0) == -neg:  # otherwise the entry is stale
                    best = (-neg, k)
                    break
            if best is None or best[0] < 2:
                break
            a, b = best[1] >> 32, best[1] & 0xFFFFFFFF
            new = tok._add_merge(a, b)
            touched = set()

            def change(k, d):
                counts[k] = counts.get(k, 0) + d
                touched.add(k)

            for i in sorted(occ.pop(best[1], ())):
                if sym[i] != a:
                    continue  # stale: position was merged into something else
                j = nxt[i]
                if j == -1 or sym[j] != b:
                    continue
                p, n = prev[i], nxt[j]
                if p != -1:
                    change(_key(sym[p], a), -1)
                change(best[1], -1)
                if n != -1:
                    change(_key(b, sym[n]), -1)
                sym[i] = new
                sym[j] = -1
                nxt[i] = n
                if n != -1:
                    prev[n] = i
                if p != -1:
                    k = _key(sym[p], new)
                    occ.setdefault(k, array("i")).append(p)
                    change(k, 1)
                if n != -1:
                    k = _key(new, sym[n])
                    occ.setdefault(k, array("i")).append(i)
                    change(k, 1)

            for k in touched:
                c = counts[k]
                if c > 0:
                    heapq.heappush(heap, (-c, k))
        return tok

    # -------------------------------------------------------------- encoding

    def _merge_ranks(self):
        if self._ranks is None:
            self._ranks = {_key(a, b): r for r, (a, b) in enumerate(self._merges)}
        return self._ranks

    def _apply_merges(self, sequence, on_rank=None):
        """Applies the merges to sequence, in merge order. Returns
        (symbol list, number of merges performed, longest token length).

        Only merges whose pair actually occurs are visited, which makes this fast
        for short sequences such as reads. on_rank(r, merged, longest), if given, is
        called before merge r is applied, with the number of merges performed and the
        longest token so far; returning False stops there."""
        s = _SymbolList(sequence)
        sym, prev, nxt = s.sym, s.prev, s.next
        ranks = self._merge_ranks()
        occ = {}  # merge rank -> positions where its pair occurs
        for k, positions in s.pair_positions().items():
            r = ranks.get(k)
            if r is not None:
                occ[r] = positions
        heap = list(occ)
        heapq.heapify(heap)
        merged = 0
        longest = 1 if any(t >= 0 for t in sym) else 0
        while heap:
            r = heapq.heappop(heap)
            if on_rank is not None and on_rank(r, merged, longest) is False:
                break
            a, b = self._merges[r]
            new = NUM_BASES + r
            before = merged
            for i in sorted(occ.pop(r)):
                if sym[i] != a:
                    continue  # stale: position was merged into something else
                j = nxt[i]
                if j == -1 or sym[j] != b:
                    continue
                p, n = prev[i], nxt[j]
                sym[i] = new
                sym[j] = -1
                nxt[i] = n
                if n != -1:
                    prev[n] = i
                merged += 1
                # New pairs contain the token just created, so their merges (if
                # any) come later than r.
                if p != -1:
                    r2 = ranks.get(_key(sym[p], new))
                    if r2 is not None:
                        if r2 not in occ:
                            occ[r2] = array("i")
                            heapq.heappush(heap, r2)
                        occ[r2].append(p)
                if n != -1:
                    r2 = ranks.get(_key(new, sym[n]))
                    if r2 is not None:
                        if r2 not in occ:
                            occ[r2] = array("i")
                            heapq.heappush(heap, r2)
                        occ[r2].append(i)
            if merged > before:
                longest = max(longest, len(self._vocab[new]))
        return s, merged, longest

    def encode(self, sequence):
        """Tokenizes sequence. Returns a list of Token(position, length, seq, id),
        in order, covering every A/C/G/T base exactly once. Positions are 1-based:
        the token is sequence[position-1 : position-1+length]."""
        sym = self._apply_merges(sequence)[0].sym
        vocab = self._vocab
        return [Token(i + 1, len(vocab[t]), vocab[t], t) for i, t in enumerate(sym) if t >= 0]

    def select(self, sequence):
        """Token start positions, 1-based (the scheme's "selected positions")."""
        return [i + 1 for i, t in enumerate(self._apply_merges(sequence)[0].sym) if t >= 0]

    def seeds(self, sequence, min_length):
        """Tokens of at least min_length bases. Short tokens such as single bases
        occur almost everywhere, so they make poor seeds for read mapping."""
        return [t for t in self.encode(sequence) if t.length >= min_length]

    def sweep(self, sequence, sizes):
        """Token count and longest token length at several vocabulary sizes, in one
        pass. The tokenization at vocabulary size v is the state after the first
        v - 4 merges, so this gives the same result as truncated(v).encode(sequence)
        for every v, much faster.

        Returns {v: (token_count, longest_token_length)}; sizes smaller than 4 or
        larger than this tokenizer's vocabulary are left out."""
        bases = _count_bases(sequence)
        todo = sorted(v for v in set(sizes) if NUM_BASES <= v <= self.vocab_size)
        out = {}

        def on_rank(r, merged, longest):
            # Merge r is about to run: every size v with v - 4 <= r is complete.
            while todo and todo[0] - NUM_BASES <= r:
                out[todo.pop(0)] = (bases - merged, longest)
            return bool(todo)

        _, merged, longest = self._apply_merges(sequence, on_rank)
        for v in todo:  # no later merge occurs in this sequence
            out[v] = (bases - merged, longest)
        return out

    # ------------------------------------------------------ saving and loading

    def save(self, path):
        """Writes one merge per line, in learned order: left id, right id, left
        token, right token, merged token (tab-separated). Only the ids are used when
        loading; the strings are for reading by eye."""
        with open(path, "w") as out:
            out.write(f"# DNA BPE merges; vocab_size={self.vocab_size}; "
                      f"base ids: A=0 C=1 G=2 T=3\n")
            out.write("#left_id\tright_id\tleft\tright\tmerged\n")
            for r, (a, b) in enumerate(self._merges):
                out.write(f"{a}\t{b}\t{self._vocab[a]}\t{self._vocab[b]}"
                          f"\t{self._vocab[NUM_BASES + r]}\n")

    @classmethod
    def load(cls, path):
        merges = []
        with open(path) as f:
            for line in f:
                line = line.strip()
                if line and not line.startswith("#"):
                    fields = line.split("\t")
                    merges.append((int(fields[0]), int(fields[1])))
        return cls(merges)


# -------------------------------------------------------------------- file input

def _open_text(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def read_fasta(path):
    """Reads every record of a FASTA file (plain or .gz) into one uppercase string.
    Records are joined with an N, so no token spans two records."""
    parts = []
    with _open_text(path) as f:
        record = None
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if record is not None:
                    parts.append("".join(record))
                record = []
            elif line:
                if record is None:
                    record = []
                record.append(line.upper())
        if record is not None:
            parts.append("".join(record))
    return "N".join(parts)


def read_fastq(path):
    """Yields (name, sequence) for each read of a FASTQ file (plain or .gz). name is
    the header line without the leading '@'."""
    with _open_text(path) as f:
        while True:
            header = f.readline()
            if not header:
                return
            seq = f.readline().strip()
            f.readline()
            f.readline()
            yield header[1:].rstrip("\n"), seq


def _count_bases(sequence):
    return sum(1 for c in sequence.encode("ascii", "replace").translate(_BASE_CODES)
               if c != 255)


# -------------------------------------------------------------- command line

USAGE = """Usage:
  python3 bpe/bpe_tokenizer.py train  <train.fasta> <vocab_size> <merges.tsv> [max_train_bases]
  python3 bpe/bpe_tokenizer.py encode <merges.tsv> <input.fasta> [vocab_size]
  python3 bpe/bpe_tokenizer.py sweep  <merges.tsv> <input.fasta> <v1,v2,...>"""


def main(argv):
    if not argv or argv[0] not in ("train", "encode", "sweep"):
        sys.exit(USAGE)
    cmd, args = argv[0], argv[1:]

    if cmd == "train":
        if len(args) < 3:
            sys.exit(USAGE)
        seq = read_fasta(args[0])
        vocab_size = int(args[1])
        if len(args) >= 4:
            seq = seq[:int(args[3])]
        t0 = time.time()
        tok = BPETokenizer.train(seq, vocab_size)
        secs = time.time() - t0
        tok.save(args[2])
        print(f"Trained on {_count_bases(seq)} bases: {tok.num_merges} merges, vocab size "
              f"{tok.vocab_size}, {secs:.1f} s -> {args[2]}", file=sys.stderr)
        if tok.vocab_size < vocab_size:
            print("Stopped early: no remaining pair occurs at least twice.", file=sys.stderr)

    elif cmd == "encode":
        if len(args) < 2:
            sys.exit(USAGE)
        tok = BPETokenizer.load(args[0])
        if len(args) >= 3:
            tok = tok.truncated(int(args[2]))
        out = sys.stdout
        out.write("position\tlength\ttoken\n")
        for t in tok.encode(read_fasta(args[1])):
            out.write(f"{t.position}\t{t.length}\t{t.seq}\n")

    else:  # sweep
        if len(args) < 3:
            sys.exit(USAGE)
        tok = BPETokenizer.load(args[0])
        seq = read_fasta(args[1])
        bases = _count_bases(seq)
        sizes = sorted(int(v) for v in args[2].split(","))
        stats = tok.sweep(seq, sizes)
        print("vocab_size\ttokens\tbases\tdensity\tmean_token_len\tmax_token_len")
        for v in sizes:
            if v not in stats:
                print(f"Skipping vocab size {v}: merges file only has {tok.vocab_size}",
                      file=sys.stderr)
                continue
            tokens, max_len = stats[v]
            print(f"{v}\t{tokens}\t{bases}\t{tokens / bases:.6f}\t{bases / tokens:.3f}\t{max_len}")


if __name__ == "__main__":
    main(sys.argv[1:])
