"""Simulates error-free short reads from genome FASTA files and writes FASTQ.
 
For each input genome (by default every genomes/bacteria/*.fna):
  1. Each FASTA record (chromosome or plasmid) is cleaned on its own:
     leading and trailing N's are removed, and N's inside the sequence are
     replaced with A. Lowercase bases are converted to uppercase.
  2. Reads of fixed length (300 bp) are drawn at random start positions,
     chosen uniformly along the record. This is the Lander-Waterman model of
     shotgun sequencing: the number of reads covering each base then follows a
     Poisson distribution, with mean equal to the coverage (10x).
     A record of length L gets round(coverage * L / length) reads, or a
     Poisson-distributed number with that mean when --poisson-count is given.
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
 
Usage, from the repo root (download the genomes first):
  python3 scripts/simulate_reads.py
  python3 scripts/simulate_reads.py genomes/bacteria/ecoli.fna --coverage 20 --seed 7
  python3 scripts/simulate_reads.py genomes/bacteria genomes/human --out-dir reads
 
Output (default): reads/<genome>.fastq
"""

import argparse
import math
import os
import random
import sys
import zlib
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
 
 
def clean_sequence(seq):
    """Uppercases, strips leading/trailing N's, and replaces inner N's with A."""
    return seq.upper().strip("N").replace("N", "A")
 
 
def poisson(rng, mean):
    """Draws from a Poisson distribution (normal approximation for large means)."""
    if mean <= 0:
        return 0
    if mean > 1000:
        return max(0, round(rng.gauss(mean, math.sqrt(mean))))
    limit, k, p = math.exp(-mean), 0, 1.0
    while True:
        p *= rng.random()
        if p <= limit:
            return k
        k += 1
 
 
def simulate_genome(fasta, out_path, length, coverage, rng, poisson_count, quality_char):
    """Writes reads for one genome. Returns (total bases, total reads)."""
    name = fasta.stem
    quality = quality_char * length
    total_bases = total_reads = 0
    with open(out_path, "w") as out:
        for record_id, raw in read_fasta(fasta):
            seq = clean_sequence(raw)
            L = len(seq)
            if L < length:
                print(f"  warning: {name}/{record_id} is {L} bp, shorter than the "
                      f"read length; skipped", file=sys.stderr)
                continue
            expected = coverage * L / length
            n_reads = poisson(rng, expected) if poisson_count else round(expected)
            # Sort starts so the output is easier to inspect; order does not
            # matter to downstream tools.
            starts = sorted(rng.randint(0, L - length) for _ in range(n_reads))
            for start in starts:
                read = seq[start:start + length]
                total_reads += 1
                out.write(f"@{name}.{total_reads} {record_id}:{start + 1}-"
                          f"{start + length}\n{read}\n+\n{quality}\n")
            total_bases += L
    return total_bases, total_reads
 
 
def collect_inputs(paths):
    """Takes all input arguments on the command line and turns it into a list of files to parse and create FASTQ files for."""
    files = []
    for p in map(Path, paths):
        if p.is_dir():
            files.extend(sorted(f for f in p.iterdir()
                                if f.suffix.lower() in FASTA_SUFFIXES))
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
    parser.add_argument("--poisson-count", action="store_true",
                        help="draw the number of reads per record from a Poisson "
                             "distribution instead of fixing it")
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
                                       rng, args.poisson_count,
                                       args.quality_char)
        cov = reads * args.length / bases if bases else 0
        print(f"  {out_path}  {reads} reads, {bases} bp, {cov:.2f}x")
 
 
if __name__ == "__main__":
    main()
 