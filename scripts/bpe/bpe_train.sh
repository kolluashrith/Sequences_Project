#!/usr/bin/env bash
# Compiles and tests the BPE code, then trains one tokenizer per genome, plus
# one on all 10 bacteria combined, and measures density at several
# vocabulary sizes.
#
# Usage, from the repo root (download the genomes first):
#   scripts/bpe/bpe_train.sh
#
# Optional settings, as environment variables:
#   VOCAB=16384                      largest vocabulary to train
#   SIZES=16,64,256,1024,4096,16384  vocabulary sizes for the density table
#   JAVA_MEM=6g                      Java memory; the combined and human runs need 3-4 GB
#
# Output:
#   results/bpe/merges/<genome>_<VOCAB>.tsv   learned merges (one tokenizer per genome)
#   results/bpe/density.tsv                   density for each genome and vocabulary size
set -euo pipefail
cd "$(dirname "$0")/../.."

VOCAB="${VOCAB:-16384}"
SIZES="${SIZES:-16,64,256,1024,4096,16384}"
JAVA_MEM="${JAVA_MEM:-6g}"
RUN="java -Xmx$JAVA_MEM -cp build"

echo "== Compiling"
javac -d build bpe/*.java
echo "== Running tests"
$RUN bpe.BPETest

shopt -s nullglob
genomes=(genomes/bacteria/*.fna genomes/human/*.fa)
if [ ${#genomes[@]} -eq 0 ]; then
    echo "No genomes found. Run scripts/download_bacteria.sh first." >&2
    exit 1
fi

# All bacteria in one file; awk adds a newline at the end of each file so
# records never run together. The tokenizer separates records with N.
bacteria=(genomes/bacteria/*.fna)
if [ ${#bacteria[@]} -gt 0 ]; then
    awk 1 "${bacteria[@]}" > genomes/all_bacteria.fna
    genomes+=(genomes/all_bacteria.fna)
fi

mkdir -p results/bpe/merges
out=results/bpe/density.tsv
printf "genome\tvocab_size\ttokens\tbases\tdensity\tmean_token_len\tmax_token_len\n" > "$out"

for fa in "${genomes[@]}"; do
    name=$(basename "${fa%.*}")
    merges="results/bpe/merges/${name}_${VOCAB}.tsv"
    echo "== $name"
    $RUN bpe.BPETokenizer train "$fa" "$VOCAB" "$merges"
    $RUN bpe.BPETokenizer sweep "$merges" "$fa" "$SIZES" \
        | awk -v g="$name" 'NR > 1 { print g "\t" $0 }' >> "$out"
done

echo "== Done. Merges in results/bpe/merges/, density table in $out"
