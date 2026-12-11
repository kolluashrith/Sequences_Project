"""Genome-level statistics for frequency-based minimizers vs random minimizers.

Description
    For each genome, counts its k-mers (the "training" of the frequency-based
    minimizer), then selects minimizers from the whole genome twice:
      * random:    ordered by crc32 hash only (the same positions as
                   minimizers/minimizer.py on sequences without N)
      * frequency: ordered by count in this genome, rarest first, hash on ties
    and reports, for several window sizes w:
      * density       selected k-mers / k-mers  (random expects about 2/(w+1))
      * repeat_frac   fraction of selected k-mers that occur 2+ times in the genome
                      (these seeds match more than one place)
      * mean_count    mean genome count of the selected k-mers

    This describes the scheme on whole genomes. It does not use reads; testing
    seeds on simulated reads is the job of the shared test harness.

Usage (from the repo root)
    python3 freq_minimizers/fm_stats.py <out_dir> <k> <w1,w2,...> <genome.fasta> ...

    Example:
        python3 freq_minimizers/fm_stats.py results/freq_minimizers 15 5,8,10,12,20 \\
            genomes/bacteria/*.fna genomes/human/chr21.fa

Output
    <out_dir>/kmer_counts.tsv   one row per genome: how repetitive its k-mers are
        genome  kmers  distinct  frac_count1  frac_count2_9  frac_count10plus
        (fractions are of k-mer occurrences, i.e. of positions in the genome)
    <out_dir>/density.tsv       one row per genome, w and scheme
        genome  k  w  scheme  selected  kmers  density  expected_random  repeat_frac  mean_count

    Memory: about 6 GB at the peak for chr21; under 1 GB for each bacterium.
"""

import gc
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))

from freq_minimizers.freq_minimizer import (  # noqa: E402
    count_kmers, kmer_keys, read_fasta, select_minimum_indices)


def genome_name(path):
    base = os.path.basename(path)
    for ext in (".gz", ".fna", ".fasta", ".fa"):
        if base.endswith(ext):
            base = base[: -len(ext)]
    return base


def count_row(name, counts):
    total = sum(counts.values())
    one = sum(c for c in counts.values() if c == 1)
    ten = sum(c for c in counts.values() if c >= 10)
    return [name, total, len(counts), f"{one / total:.4f}",
            f"{(total - one - ten) / total:.4f}", f"{ten / total:.4f}"]


def density_rows(name, seq, k, ws, counts, scheme, order_counts):
    keys = kmer_keys(seq, k, order_counts)
    valid = sum(key is not None for key in keys)
    rows = []
    for w in ws:
        sel = select_minimum_indices(keys, w)
        genome_counts = [counts.get(seq[i:i + k], 1) for i in sel]
        repeats = sum(c >= 2 for c in genome_counts)
        rows.append([name, k, w, scheme, len(sel), valid, f"{len(sel) / valid:.6f}",
                     f"{2 / (w + 1):.6f}", f"{repeats / len(sel):.4f}",
                     f"{sum(genome_counts) / len(sel):.3f}"])
    del keys
    gc.collect()
    return rows


def main(argv):
    if len(argv) < 5:
        sys.exit("Usage: python3 freq_minimizers/fm_stats.py "
                 "<out_dir> <k> <w1,w2,...> <genome.fasta> ...")
    out_dir, k = argv[1], int(argv[2])
    ws = [int(w) for w in argv[3].split(",")]
    os.makedirs(out_dir, exist_ok=True)
    count_rows = [["genome", "kmers", "distinct", "frac_count1",
                   "frac_count2_9", "frac_count10plus"]]
    dens_rows = [["genome", "k", "w", "scheme", "selected", "kmers", "density",
                  "expected_random", "repeat_frac", "mean_count"]]
    for path in argv[4:]:
        name = genome_name(path)
        print(f"{name} ...", file=sys.stderr, flush=True)
        seq = read_fasta(path)
        counts = count_kmers(seq, k)
        count_rows.append(count_row(name, counts))
        dens_rows += density_rows(name, seq, k, ws, counts, "random", {})
        dens_rows += density_rows(name, seq, k, ws, counts, "frequency", counts)
        del seq, counts
        gc.collect()
    for fname, rows in (("kmer_counts.tsv", count_rows), ("density.tsv", dens_rows)):
        with open(os.path.join(out_dir, fname), "w") as f:
            for row in rows:
                f.write("\t".join(map(str, row)) + "\n")
    print(f"Wrote {out_dir}/kmer_counts.tsv and {out_dir}/density.tsv", file=sys.stderr)


if __name__ == "__main__":
    main(sys.argv)
