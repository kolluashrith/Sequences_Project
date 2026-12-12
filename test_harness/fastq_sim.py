"""Simulates error-free short reads from genome FASTA files and writes FASTQ.

For each input genome (by default every genomes/bacteria/*.fna):
  1. Each FASTA record (chromosome or plasmid) is cleaned on its own:
     leading and trailing N's are removed, and N's inside the sequence are
     replaced with A. Lowercase bases are converted to uppercase.
  2. Reads of fixed length (300 bp) are drawn at random start positions,
     chosen uniformly along the record. A record of length L gets round(coverage * L / length) reads.
  3. Every read is taken from the forward strand, exactly as it appears in the
     cleaned record.

The output is standard 4-line FASTQ, one file per genome:
  @<genome>.<n> <record_id>:<start>-<end>
  <sequence>
  +
  <quality>
Start and end are 1-based and inclusive on the cleaned record, so each read can be
traced back to where it came from. The reads have no errors, so every quality
character is the same placeholder ('I', Phred 40).

Mutated genomes (from scripts/mutate_genome.py): if a VCF with the same name sits
next to the FASTA (e.g. mutated/0.01/ecoli.fna + mutated/0.01/ecoli.vcf), reads
are taken from the mutated sequence and each name gives the read's true place
on the original cleaned reference, plus a CIGAR string:
  @<genome>.<n> <record_id>:<ref_start>-<ref_end> <cigar>
ref_start and ref_end are 1-based, inclusive, and are the reference positions
of the first and last read bases that have one. The CIGAR walks the read from
its first base against the reference from ref_start:
  =  read base equals the reference base   (read and reference both advance)
  X  substitution                          (read and reference both advance)
  I  inserted base, no reference position  (read advances)
  D  deleted reference bases               (reference advances)
e.g. "120=1X60=3D80=2I37=" is a 300 bp read whose 121st base is a substitution,
with 3 reference bases deleted after read base 181 and 2 inserted bases at read
bases 262-263. A read with no mutations is "300=" and then ref_end =
ref_start + 299. A read made only of inserted bases (only possible if
insertions are longer than the read) is written as <record_id>:*-*.

Usage, from the repo root (download the genomes first):
  python3 scripts/fastq_sim.py
  python3 scripts/fastq_sim.py genomes/bacteria/ecoli.fna --coverage 20 --seed 7
  python3 scripts/fastq_sim.py genomes/bacteria genomes/human --out-dir reads

Output (default): reads/<genome>.fastq

AI Disclosure: Again, used Claude for syntax edits and making sure there was no redundancy and checking for algorithm validity. Claude also suggested the CIGAR format as a way of saving the edits instead of just the starting base to allow for future downstream processing if needed as well. CIGAR was put in by Claude.
"""
import argparse
import bisect
import os
import random
import sys
import zlib
import re
from pathlib import Path

FASTA_SUFFIXES = (".fna", ".fa", ".fasta")


def read_fasta(path):
    """Yields (record_id, sequence) for each record in a FASTA file."""
    record_id, chunks = None, []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if record_id is not None:
                    yield record_id, "".join(chunks)
                record_id = line[1:].split()[0] if len(line) > 1 else "record"
                chunks = []
            else:
                chunks.append(line)
    if record_id is not None:
        yield record_id, "".join(chunks)


NON_ACGT = re.compile("[^ACGT]")

def clean_sequence(seq):
    """Goes through sequence and strips leading and trailing Ns. Then replaces all non-ACGT letters with A, which is one standard method of dealing with that."""
    return NON_ACGT.sub("A", seq.upper().strip("N"))


def read_vcf(path):
    """Returns ({record_id: reference length}, {record_id: [(pos0, ref, alt)]})
    from a VCF written by mutate_genome.py."""
    lengths, events = {}, {}
    with open(path) as f:
        for line in f:
            if line.startswith("##contig=<"):
                fields = dict(kv.split("=", 1) for kv in
                              line.strip()[len("##contig=<"):-1].split(","))
                lengths[fields["ID"]] = int(fields["length"])
            elif line.strip() and not line.startswith("#"):
                chrom, pos, _, ref, alt = line.split("\t")[:5]
                events.setdefault(chrom, []).append((int(pos) - 1, ref, alt))
    for evs in events.values():
        evs.sort()
    return lengths, events


class RefMap:
    """Maps positions on a mutated record back to the reference.

    The record is stored as runs of CIGAR operations (=, X, I, D), with the
    mutated and reference position where each run starts."""

    def __init__(self, record_id, ref_len, events, mutated):
        self.ops, self.mut_starts, self.ref_starts = [], [], []
        mut = ref = 0

        def add(op, n):
            nonlocal mut, ref
            if n <= 0:
                return
            if self.ops and self.ops[-1][0] == op:
                self.ops[-1][1] += n
            else:
                self.ops.append([op, n])
                self.mut_starts.append(mut)
                self.ref_starts.append(ref)
            if op != "D":
                mut += n
            if op != "I":
                ref += n

        for pos, r, a in events:
            add("=", pos - ref)
            if mutated[mut:mut + len(a)] != a:
                sys.exit(f"{record_id}: VCF does not match the mutated sequence "
                         f"at reference position {pos + 1}")
            if len(r) == len(a) == 1:
                add("X", 1)
            elif len(r) > len(a):          # deletion: anchor, then deleted bases
                add("=", 1)
                add("D", len(r) - 1)
            else:                          # insertion: anchor, then inserted bases
                add("=", 1)
                add("I", len(a) - 1)
        add("=", ref_len - ref)
        if mut != len(mutated) or ref != ref_len:
            sys.exit(f"{record_id}: VCF does not match the mutated sequence "
                     f"(lengths {len(mutated)} vs {mut} expected)")

    def locate(self, start, length):
        """Returns (ref_start, ref_end, cigar) for mutated bases
        [start, start + length); positions are 1-based, inclusive."""
        end = start + length
        i = bisect.bisect_right(self.mut_starts, start) - 1
        pos = start
        cigar, first_ref, last_ref = [], None, None
        while pos < end:
            op, n = self.ops[i]
            if op == "D":
                if pos > start:
                    cigar.append(f"{n}D")
            else:
                offset = pos - self.mut_starts[i]
                take = min(n - offset, end - pos)
                if op != "I":
                    r = self.ref_starts[i] + offset
                    if first_ref is None:
                        first_ref = r + 1
                    last_ref = r + take
                cigar.append(f"{take}{op}")
                pos += take
            i += 1
        if first_ref is None:
            return "*", "*", "".join(cigar)
        return first_ref, last_ref, "".join(cigar)


def simulate_genome(fasta, out_path, length, coverage, rng, quality_char):
    """Writes reads for one genome. Returns (total bases, total reads)."""
    name = fasta.stem
    quality = quality_char * length
    total_bases = total_reads = 0
    vcf_path = fasta.with_suffix(".vcf")
    vcf = read_vcf(vcf_path) if vcf_path.is_file() else None
    with open(out_path, "w") as out:
        for record_id, raw in read_fasta(fasta):
            seq = clean_sequence(raw)
            refmap = None
            if vcf is not None:
                if record_id not in vcf[0]:
                    sys.exit(f"{vcf_path} has no contig line for {record_id}")
                refmap = RefMap(record_id, vcf[0][record_id],
                                vcf[1].get(record_id, []), seq)
            L = len(seq)
            if L < length:
                print(f"  warning: {name}/{record_id} is {L} bp, shorter than the "
                      f"read length; skipped", file=sys.stderr)
                continue
            expected = coverage * L / length
            n_reads = round(expected)
            # Sort starts so the output is easier to inspect; order does not
            # matter to downstream tools.
            starts = sorted(rng.randint(0, L - length) for _ in range(n_reads))
            for start in starts:
                read = seq[start:start + length]
                total_reads += 1
                if refmap is None:
                    origin = f"{record_id}:{start + 1}-{start + length}"
                else:
                    ref_start, ref_end, cigar = refmap.locate(start, length)
                    origin = f"{record_id}:{ref_start}-{ref_end} {cigar}"
                out.write(f"@{name}.{total_reads} {origin}\n{read}\n+\n{quality}\n")
            total_bases += L
    return total_bases, total_reads


def collect_inputs(paths):
    files = []
    for p in map(Path, paths):
        if p.is_dir():
            files.extend(sorted(f for f in p.iterdir()
                                if f.suffix.lower() in FASTA_SUFFIXES
                                and not f.name.startswith(".")))
        elif p.is_file():
            files.append(p)
        else:
            sys.exit(f"Not found: {p}")
    return files


def main():
    parser = argparse.ArgumentParser(
        description="Simulate error-free reads from FASTA genomes and write FASTQ.")
    parser.add_argument("inputs", nargs="*", default=["genomes/bacteria"],
                        help="FASTA files or folders of them (default: genomes/bacteria)")
    parser.add_argument("--out-dir", default="reads",
                        help="output folder (default: reads)")
    parser.add_argument("--length", type=int, default=300,
                        help="read length in bp (default: 300)")
    parser.add_argument("--coverage", type=float, default=10.0,
                        help="mean coverage (default: 10)")
    parser.add_argument("--seed", type=int, default=42,
                        help="random seed (default: 42)")
    parser.add_argument("--quality-char", default="I",
                        help="placeholder quality character (default: I, Phred 40)")
    args = parser.parse_args()

    if args.length <= 0 or args.coverage <= 0 or len(args.quality_char) != 1:
        parser.error("length and coverage must be positive, quality-char one character")

    fastas = collect_inputs(args.inputs)
    if not fastas:
        sys.exit("No FASTA files found. Run scripts/download_bacteria.sh first.")
    os.makedirs(args.out_dir, exist_ok=True)

    for fasta in fastas:
        # Seed per genome, so each file's reads do not depend on which other
        # genomes are processed or in what order.
        rng = random.Random(args.seed * 1_000_003 + zlib.crc32(fasta.stem.encode()))
        out_path = Path(args.out_dir) / f"{fasta.stem}.fastq"
        bases, reads = simulate_genome(fasta, out_path, args.length, args.coverage,
                                       rng, args.quality_char)
        cov = reads * args.length / bases if bases else 0
        print(f"  {out_path}  {reads} reads, {bases} bp, {cov:.2f}x")


if __name__ == "__main__":
    main()
