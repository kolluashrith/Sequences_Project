#!/usr/bin/env bash
# Gets one human chromosome from the GRCh38 / hg38 reference into
# genomes/human/<chrom>.fa. chr21 is about 46 Mb (40 Mb excluding N).
#
# Usage, from the repo root:
#   scripts/download_human.sh            # download chr21 from UCSC
#   scripts/download_human.sh chr22      # download another chromosome
#   HG38=path/to/hg38.fa.gz scripts/download_human.sh
#                                        # extract chr21 from an hg38 file you already
#                                        # have (.fa or .fa.gz) instead of downloading
#
# One chromosome, not the whole genome: the whole 3.1 Gb genome is too large to
# tokenize in memory, and the project plan uses a single chromosome.
# Lowercase letters (soft-masked repeats) are read as normal bases; runs of N are
# skipped by the tokenizer.

# AI Disclosure: Claude helped generate the actual commands and put it in the correct syntax to run in the terminal.
#               Psuedocode was given to convey intent, and the resulting output was edited by us to match desired requirements.

set -euo pipefail
cd "$(dirname "$0")/.."

chrom="${1:-chr21}"
out="genomes/human/$chrom.fa"
mkdir -p genomes/human

if [ -n "${HG38:-}" ]; then
    echo "Extracting $chrom from $HG38..."
    case "$HG38" in
        *.gz) reader="gunzip -c" ;;
        *)    reader="cat" ;;
    esac
    $reader "$HG38" | awk -v want=">$chrom" '/^>/ { keep = ($1 == want) } keep' > "$out"
    if [ ! -s "$out" ]; then
        echo "No sequence named $chrom found in $HG38" >&2
        rm -f "$out"
        exit 1
    fi
else
    echo "Downloading $chrom (hg38) from UCSC..."
    curl -fsSL --retry 5 "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/$chrom.fa.gz" \
        | gunzip > "$out"
fi
echo "  $out"
