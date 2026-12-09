#!/usr/bin/env bash
# Downloads the 10 bacterial reference genomes from NCBI RefSeq into
# data/bacteria/<species>.fna (about 45 Mb in total).
#
# Usage, from the repo root:
#   scripts/download_bacteria.sh
#
# The genomes span GC content from 29% to 72%. Three files (c_difficile,
# s_enterica, s_coelicolor) also contain plasmids as extra FASTA records.
set -euo pipefail
cd "$(dirname "$0")/.."

# accession          name             GC
GENOMES="
GCF_000009205.2 c_difficile
GCF_000013425.1 s_aureus
GCF_000008525.1 h_pylori
GCF_000006885.1 s_pneumoniae
GCF_000009045.1 b_subtilis
GCF_000005845.2 e_coli
GCF_000006945.2 s_enterica
GCF_000195955.2 m_tuberculosis
GCF_000006765.1 p_aeruginosa
GCF_000203835.1 s_coelicolor
"

accessions=$(echo "$GENOMES" | awk 'NF { print $1 }' | paste -sd, -)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT

echo "Downloading 10 genomes from NCBI..."
curl -fsSL -o "$tmp/bacteria.zip" \
    "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/$accessions/download?include_annotation_type=GENOME_FASTA"
unzip -q "$tmp/bacteria.zip" -d "$tmp"

mkdir -p data/bacteria
echo "$GENOMES" | while read -r acc name; do
    [ -z "$acc" ] && continue
    cat "$tmp"/ncbi_dataset/data/"$acc"/*.fna > "data/bacteria/$name.fna"
    echo "  data/bacteria/$name.fna  ($acc)"
done
