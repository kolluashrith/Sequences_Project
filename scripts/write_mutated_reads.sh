#!/usr/bin/env bash
# Mutates every genome at several mutation burdens with test_harness/mutate_genome.py,
# then simulates reads from each mutated genome with test_harness/fastq_sim.py.
# Read names give the true position on the original (cleaned) reference plus a
# CIGAR string; see test_harness/fastq_sim.py.
#
# Usage, from the repo root (download the genomes first):
#   scripts/write_mutated_reads.sh
#
# Optional settings, as environment variables:
#   BURDENS="0.001 0.005 0.01 0.02 0.05 0.1"   fractions of bases changed
#   INDEL_FRACTION=0.10   share of mutation events that are indels
#   INDEL_MEAN=2          mean indel length (geometric)
#   INDEL_MAX=50          longest indel
#   TITV=2                transition/transversion ratio
#   DUP_FRACTION=0.5      share of insertions that are tandem duplications
#   LENGTH=300 COVERAGE=10 SEED=2026 PYTHON=python3
#
# Output, for each burden B:
#   mutated/B/bacteria/<name>.fna + .vcf     mutated genome + applied mutations
#   mutated/B/human/chr21.fna + .vcf
#   reads/mutated/B/bacteria/<name>.fastq
#   reads/mutated/B/human/chr21.fastq
#
# AI Disclosure: Claude helped generate the actual commands and put it in the correct syntax to run in the terminal.
#               Psuedocode was given to convey intent, and the resulting output was edited by us to match desired requirements.
#
# *****************************************
#
# CRITICAL!!!!! DO NOT RUN THIS UNLESS YOU HAVE MINIMUM ***15 GB FREE DISK SPACE***! IT WILL EAT UP EVERYTHING AND MAKE YOUR
# COMPUTER SO UNBELIEVEABLY SLOW. THIS HAS WORKED BETTER ON A FLASH DRIVE FOR THIS VERY REASON. DO NOT GENERATE UNLESS
# YOU ABSOLUTELY NEED TO OR HAVE SUFFICIENT SPACE TO DO SO. YOU HAVE BEEN WARNED.
# 
# ******************************************

set -euo pipefail
cd "$(dirname "$0")/.."

BURDENS="${BURDENS:-0.001 0.005 0.01 0.02 0.05 0.1}"
LENGTH="${LENGTH:-300}"
COVERAGE="${COVERAGE:-10}"
SEED="${SEED:-2026}"
PYTHON="${PYTHON:-python3}"
MUT=("$PYTHON" test_harness/mutate_genome.py --seed "$SEED"
     --indel-fraction "${INDEL_FRACTION:-0.10}" --indel-mean "${INDEL_MEAN:-2}"
     --indel-max "${INDEL_MAX:-50}" --titv "${TITV:-2}"
     --dup-fraction "${DUP_FRACTION:-0.5}")
SIM=("$PYTHON" test_harness/fastq_sim.py --length "$LENGTH" --coverage "$COVERAGE" --seed "$SEED")

shopt -s nullglob
bacteria=(genomes/bacteria/*.fna)
human=(genomes/human/*.fa)
if [ ${#bacteria[@]} -eq 0 ] && [ ${#human[@]} -eq 0 ]; then
    echo "No genomes found. Run scripts/download_bacteria.sh first." >&2
    exit 1
fi

#This part actually does the mutation file generation and subsequent fastq file generation
for b in $BURDENS; do
    for group in bacteria human; do
        if [ "$group" = bacteria ]; then files=("${bacteria[@]}"); else files=("${human[@]}"); fi
        [ ${#files[@]} -eq 0 ] && continue
        echo "== Burden $b, $group: mutating"
        "${MUT[@]}" --burden "$b" --out-dir "mutated/$b/$group" "${files[@]}"
        echo "== Burden $b, $group: simulating reads"
        "${SIM[@]}" --out-dir "reads/mutated/$b/$group" "mutated/$b/$group"
    done
done

echo "== Done. Mutated genomes in mutated/, reads in reads/mutated/"
