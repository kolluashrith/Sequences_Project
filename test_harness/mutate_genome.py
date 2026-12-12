"""Spikes random mutations into genome FASTA files at a set mutation burden.

For each input genome, every FASTA record is first cleaned exactly as in
fastq_sim.py (uppercase, leading/trailing N's removed, inner N's -> A), so
all coordinates refer to the same cleaned reference that unmutated reads use.

Mutation model
  Burden is the fraction of reference bases changed. A record of length L gets
  mutation events until round(burden * L) bases are changed, where a
  substitution changes 1 base, a deletion of n bp changes n bases and an
  insertion of n bp adds n bases. The last indel is shortened, if needed, so
  the total is exact.

  Each event is an indel with probability --indel-fraction (default 0.10, i.e.
  90% substitutions / 10% indels by event count), and an indel is an insertion
  or a deletion with equal probability.

  Substitutions are transitions (A<->G, C<->T) with probability
  titv / (titv + 1), else one of the two transversions, chosen at random. With
  the default --titv 2 that is 2/3 transitions.

  Indel lengths are geometric, P(n) = (1-p)^(n-1) * p with p = 1/--indel-mean,
  the length model behind affine gap penalties; lengths above --indel-max are
  redrawn. Inserted bases are a tandem duplication of the bases just before the
  insertion with probability --dup-fraction, otherwise random.

  Events are placed uniformly at random and never overlap: a deletion's anchor
  base (the base before it) and every deleted base, an insertion's anchor base,
  and a substituted base can each belong to only one event.

  Each record has its own random stream, seeded from --seed, the genome name
  and the record id, and the stream does not depend on the burden. So with the
  same seed, the mutations at a lower burden are (up to the last, possibly
  shortened, event) a subset of those at a higher burden.

Output, per genome, in --out-dir:
  <genome>.fna   the mutated genome; record ids are unchanged
  <genome>.vcf   every applied event, VCF 4.2, positions 1-based on the cleaned
                 reference. Indels use the usual anchor base:
                   deletion   POS=anchor  REF=anchor+deleted  ALT=anchor
                   insertion  POS=anchor  REF=anchor          ALT=anchor+inserted
                 fastq_sim.py reads this file to put true reference
                 coordinates in the read names.

Usage, from the repo root:
  python3 test_harness/mutate_genome.py genomes/bacteria/ecoli.fna --burden 0.01
  python3 test_harness/mutate_genome.py genomes/bacteria --burden 0.05 --out-dir mutated/0.05

AI Disclosure: Claude was used to aid in program design and syntax. Specifically, it was used to identify ways to introduce mutations while keeping track of the changes. It did the code dealing with the writing of the VCF files (which was simply an intermediate step to get the correct start bp in the read names for the mutated reads). It then checked the program to verify that the code written matches intentions, and suggested edits that were reviewed by us prior to implementation. Due to space restrictions, this file was only tested locally on a separate flash drive.

"""

import argparse
import math
import os
import random
import sys
import zlib
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fastq_sim import clean_sequence, collect_inputs, read_fasta  # noqa: E402

TRANSITION = {"A": "G", "G": "A", "C": "T", "T": "C"}
TRANSVERSIONS = {"A": "CT", "G": "CT", "C": "AG", "T": "AG"}
BASES = "ACGT"
MAX_TRIES = 1000  # placement attempts per event before giving up


def geometric_length(rng, mean, cap):
    if mean <= 1:
        return 1
    log_q = math.log(1 - 1 / mean)
    while True:
        n = 1 + int(math.log(1 - rng.random()) / log_q)
        if n <= cap:
            return n


def substitute(rng, base, titv):
    if rng.random() < titv / (titv + 1):
        return TRANSITION[base]
    return rng.choice(TRANSVERSIONS[base])


def mutate_record(seq, burden, rng, args):
    """Returns (mutated sequence, events, counts). Events are
    (pos0, kind, ref, alt) with pos0 the 0-based reference position used as POS,
    sorted by position."""
    L = len(seq)
    target = round(burden * L)
    used = bytearray(L)  # 1 = base already belongs to an event
    events = []
    changed = 0
    counts = {"SNV": 0, "INS": 0, "DEL": 0, "SNV_bp": 0, "INS_bp": 0, "DEL_bp": 0}

    while changed < target:
        if rng.random() < args.indel_fraction:
            kind = "INS" if rng.random() < 0.5 else "DEL"
            n = min(geometric_length(rng, args.indel_mean, args.indel_max),
                    target - changed)
        else:
            kind, n = "SNV", 1
        # Footprint: SNV -> [p]; INS -> [p] (anchor); DEL -> [p, p+n] (anchor + deleted)
        span = n + 1 if kind == "DEL" else 1
        if span > L:
            sys.exit(f"record of {L} bp is too short for a {n} bp deletion")
        for _ in range(MAX_TRIES):
            p = rng.randrange(L - span + 1)
            if not any(used[p:p + span]):
                break
        else:
            sys.exit(f"could not place a mutation after {MAX_TRIES} tries; "
                     f"burden {burden} is too high for this record")
        used[p:p + span] = b"\x01" * span

        if kind == "SNV":
            events.append((p, kind, seq[p], substitute(rng, seq[p], args.titv)))
        elif kind == "DEL":
            events.append((p, kind, seq[p:p + n + 1], seq[p]))
        else:
            if rng.random() < args.dup_fraction and p + 1 >= n:
                ins = seq[p + 1 - n:p + 1]  # tandem copy of the n bases ending at the anchor
            else:
                ins = "".join(rng.choice(BASES) for _ in range(n))
            events.append((p, kind, seq[p], seq[p] + ins))
        counts[kind] += 1
        counts[kind + "_bp"] += n
        changed += n

    events.sort()
    pieces, last = [], 0
    for p, kind, ref, alt in events:
        pieces.append(seq[last:p])
        pieces.append(alt)
        last = p + len(ref)
    pieces.append(seq[last:])
    return "".join(pieces), events, counts


def write_fasta(out, record_id, seq, width=80):
    out.write(f">{record_id}\n")
    for i in range(0, len(seq), width):
        out.write(seq[i:i + width] + "\n")


def mutate_genome(fasta, out_dir, burden, args):
    name = fasta.stem
    records = []
    for record_id, raw in read_fasta(fasta):
        seq = clean_sequence(raw)
        rng = random.Random(f"{args.seed}:{name}:{record_id}")
        mutated, events, counts = mutate_record(seq, burden, rng, args)
        records.append((record_id, len(seq), mutated, events, counts))

    with open(out_dir / f"{name}.fna", "w") as out:
        for record_id, _, mutated, _, _ in records:
            write_fasta(out, record_id, mutated)

    with open(out_dir / f"{name}.vcf", "w") as vcf:
        vcf.write("##fileformat=VCFv4.2\n")
        vcf.write(f"##source=mutate_genome.py burden={burden} seed={args.seed} "
                  f"indel_fraction={args.indel_fraction} indel_mean={args.indel_mean} "
                  f"indel_max={args.indel_max} titv={args.titv} "
                  f"dup_fraction={args.dup_fraction}\n")
        vcf.write(f"##reference={fasta} (cleaned: uppercase, end N's removed, "
                  f"inner N's -> A)\n")
        for record_id, L, *_ in records:
            vcf.write(f"##contig=<ID={record_id},length={L}>\n")
        vcf.write('##INFO=<ID=TYPE,Number=1,Type=String,Description="SNV, INS or DEL">\n')
        vcf.write('##INFO=<ID=LEN,Number=1,Type=Integer,Description="Bases changed">\n')
        vcf.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for record_id, _, _, events, _ in records:
            for p, kind, ref, alt in events:
                n = 1 if kind == "SNV" else abs(len(alt) - len(ref))
                vcf.write(f"{record_id}\t{p + 1}\t.\t{ref}\t{alt}\t.\tPASS\t"
                          f"TYPE={kind};LEN={n}\n")

    total = {k: sum(r[4][k] for r in records) for k in records[0][4]} if records else {}
    ref_bp = sum(r[1] for r in records)
    return ref_bp, total


def main():
    parser = argparse.ArgumentParser(
        description="Spike mutations into FASTA genomes; write mutated FASTA + VCF.")
    parser.add_argument("inputs", nargs="+", help="FASTA files or folders of them")
    parser.add_argument("--burden", type=float, required=True,
                        help="fraction of reference bases changed, e.g. 0.01")
    parser.add_argument("--out-dir", default="mutated", help="output folder (default: mutated)")
    parser.add_argument("--indel-fraction", type=float, default=0.10,
                        help="share of events that are indels (default: 0.10)")
    parser.add_argument("--indel-mean", type=float, default=2.0,
                        help="mean indel length, geometric (default: 2)")
    parser.add_argument("--indel-max", type=int, default=50,
                        help="longest indel (default: 50)")
    parser.add_argument("--titv", type=float, default=2.0,
                        help="transition/transversion ratio (default: 2)")
    parser.add_argument("--dup-fraction", type=float, default=0.5,
                        help="share of insertions that are tandem duplications (default: 0.5)")
    parser.add_argument("--seed", type=int, default=42, help="random seed (default: 42)")
    args = parser.parse_args()

    if not 0 <= args.burden < 1:
        parser.error("burden must be in [0, 1)")
    if not 0 <= args.indel_fraction <= 1 or not 0 <= args.dup_fraction <= 1:
        parser.error("indel-fraction and dup-fraction must be in [0, 1]")
    if args.indel_mean < 1 or args.indel_max < 1 or args.titv < 0:
        parser.error("indel-mean and indel-max must be >= 1, titv >= 0")

    fastas = collect_inputs(args.inputs)
    if not fastas:
        sys.exit("No FASTA files found.")
    out_dir = Path(args.out_dir)
    os.makedirs(out_dir, exist_ok=True)

    for fasta in fastas:
        ref_bp, t = mutate_genome(fasta, out_dir, args.burden, args)
        changed = t["SNV_bp"] + t["INS_bp"] + t["DEL_bp"]
        print(f"  {out_dir / fasta.stem}.fna  {changed} bp changed of {ref_bp} "
              f"({changed / ref_bp:.4%}): {t['SNV']} SNV, {t['INS']} INS "
              f"({t['INS_bp']} bp), {t['DEL']} DEL ({t['DEL_bp']} bp)")


if __name__ == "__main__":
    main()
