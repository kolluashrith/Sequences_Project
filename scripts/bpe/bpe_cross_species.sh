#!/usr/bin/env bash
# Cross-species test: tokenizes every genome with every trained tokenizer and
# records density, so you can compare a tokenizer on its own genome against
# the same tokenizer on other species.
#
# Usage, from the repo root (run scripts/bpe/bpe_train.sh first):
#   scripts/bpe/bpe_cross_species.sh
#
# Optional settings, as environment variables:
#   VOCAB=16384                 which trained merges files to use (must match bpe_train.sh)
#   SIZES=256,1024,4096,16384   vocabulary sizes to test
#   JAVA_MEM=6g
#
# Output:
#   results/bpe/cross_species.tsv   one row per (training genome, test genome, vocabulary size)
#
# With 10 bacteria, the combined set and chr21 this takes about 7 minutes.
set -euo pipefail
cd "$(dirname "$0")/../.."

VOCAB="${VOCAB:-16384}"
SIZES="${SIZES:-256,1024,4096,16384}"
JAVA_MEM="${JAVA_MEM:-6g}"
RUN="java -Xmx$JAVA_MEM -cp build"

javac -d build bpe/*.java

shopt -s nullglob
merges_files=(results/bpe/merges/*_"$VOCAB".tsv)
test_genomes=(genomes/bacteria/*.fna genomes/human/*.fa)
if [ ${#merges_files[@]} -eq 0 ] || [ ${#test_genomes[@]} -eq 0 ]; then
    echo "No merges or genomes found. Run scripts/bpe/bpe_train.sh first." >&2
    exit 1
fi

out=results/bpe/cross_species.tsv
printf "train_genome\ttest_genome\tvocab_size\ttokens\tbases\tdensity\tmean_token_len\tmax_token_len\n" > "$out"

for merges in "${merges_files[@]}"; do
    train=$(basename "$merges" "_$VOCAB.tsv")
    for fa in "${test_genomes[@]}"; do
        test=$(basename "${fa%.*}")
        echo "  trained on $train -> tokenizing $test"
        $RUN bpe.BPETokenizer sweep "$merges" "$fa" "$SIZES" \
            | awk -v a="$train" -v b="$test" 'NR > 1 { print a "\t" b "\t" $0 }' >> "$out"
    done
done

echo "== Done: $out"
