#!/usr/bin/env bash
# Simulates error-free reads from every genome with scripts/fastq_sim.py:
# 300 bp, forward strand, 10x Poisson per-base coverage with fixed read count, 
# uniform start distribution, one FASTQ file per genome.
#
# Usage, from the repo root (download the genomes first):
#   scripts/write_exact_fastqs.sh
#
# Optional settings, as environment variables:
#   LENGTH=300      read length in bp
#   COVERAGE=10     mean coverage
#   SEED=2026       random seed (the same seed gives the same reads)
#   PYTHON=python3
#
# Output:
#   reads/exact/bacteria/<name>.fastq   one file per genomes/bacteria/<name>.fna
#   reads/exact/human/chr21.fastq       from genomes/human/chr21.fa
#
# The bacteria give about 1.4 million reads (~850 MB); chr21 gives about
# 1.5 million reads (~950 MB).
#
# AI Disclosure: Claude helped generate the actual commands and put it in the correct syntax to run in the terminal.
#               Psuedocode was given to convey intent, and the resulting output was edited by us to match desired requirements.

set -euo pipefail #More strict error checking to make sure any issues with the script immediately throw error and are easily caught
cd "$(dirname "$0")/.." #Go to parent directory

#Set parameters
LENGTH="${LENGTH:-300}"
COVERAGE="${COVERAGE:-10}"
SEED="${SEED:-2026}"
PYTHON="${PYTHON:-python3}"
SIM=("$PYTHON" test_harness/fastq_sim.py --length "$LENGTH" --coverage "$COVERAGE" --seed "$SEED")

#Prevent strings with wildcards from turning into literals if no matches are found
shopt -s nullglob

#Create batch of files to run on and generate the fastq reads for
bacteria=(genomes/bacteria/*.fna)
human=(genomes/human/*.fa)
if [ ${#bacteria[@]} -eq 0 ] && [ ${#human[@]} -eq 0 ]; then
    echo "No genomes found. Run scripts/download_bacteria.sh first." >&2
    exit 1
fi

if [ ${#bacteria[@]} -gt 0 ]; then
    echo "== Bacteria"
    "${SIM[@]}" --out-dir reads/exact/bacteria "${bacteria[@]}"
fi
if [ ${#human[@]} -gt 0 ]; then
    echo "== Human"
    "${SIM[@]}" --out-dir reads/exact/human "${human[@]}"
fi

echo "== Done. Reads in reads/exact/bacteria/ and reads/exact/human/"