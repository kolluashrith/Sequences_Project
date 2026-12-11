#!/usr/bin/env bash
# Tests the frequency-based minimizer code, then compares frequency-based and
# random minimizers on every genome: how repetitive each genome's k-mers are,
# and the density and repeat fraction of the selected k-mers at several w.
#
# Usage, from the repo root (download the genomes first):
#   scripts/freq_minimizers/fm_stats.sh
#
# Optional settings, as environment variables:
#   K=15                 k-mer length
#   WS=5,8,10,12,20      window sizes (w=8..12 matches BPE densities at 1024-16384 tokens)
#   PYTHON=python3
#
# Takes about 8 minutes, most of it chr21, which needs about 6 GB of memory.
#
# Output:
#   results/freq_minimizers/kmer_counts.tsv   how repetitive each genome's k-mers are
#   results/freq_minimizers/density.tsv       density and repeat fraction per genome, w, scheme
set -euo pipefail
cd "$(dirname "$0")/../.."

K="${K:-15}"
WS="${WS:-5,8,10,12,20}"
PYTHON="${PYTHON:-python3}"

echo "== Running tests"
"$PYTHON" freq_minimizers/test_freq_minimizer.py

shopt -s nullglob
genomes=(genomes/bacteria/*.fna genomes/human/*.fa)
if [ ${#genomes[@]} -eq 0 ]; then
    echo "No genomes found. Run scripts/download_bacteria.sh first." >&2
    exit 1
fi

echo "== Counting k-mers and selecting minimizers (k=$K, w=$WS)"
"$PYTHON" freq_minimizers/fm_stats.py results/freq_minimizers "$K" "$WS" "${genomes[@]}"
echo "Done."
