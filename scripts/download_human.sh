#!/usr/bin/env bash
# Downloads human chromosome 21 (hg38, about 46 Mb, 40 Mb excluding N) from UCSC
# into data/human/chr21.fa.
#
# Usage, from the repo root:
#   scripts/download_human.sh          # chr21
#   scripts/download_human.sh chr22    # or another chromosome
#
# Lowercase letters (soft-masked repeats) are read as normal bases; runs of N
# are skipped by the tokenizer.
set -euo pipefail
cd "$(dirname "$0")/.."

chrom="${1:-chr21}"
mkdir -p data/human
echo "Downloading $chrom (hg38) from UCSC..."
curl -fsSL "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/$chrom.fa.gz" \
    | gunzip > "data/human/$chrom.fa"
echo "  data/human/$chrom.fa"
