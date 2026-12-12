#!/usr/bin/env bash
# Downloads the 10 bacterial genomes from NCBI into genomes/bacteria/<name>.fna.
# Genomes with several replicons (extra chromosomes or plasmids) are saved as one
# file with one FASTA record per replicon. About 42 Mb in total.
#
# Usage, from the repo root:
#   scripts/download_bacteria.sh

# AI Disclosure: Claude helped generate the actual commands and put it in the correct syntax to run in the terminal.
#               Psuedocode was given to convey intent, and the resulting output was edited by us to match desired requirements.

set -euo pipefail
cd "$(dirname "$0")/.."

# name          NCBI accession(s), comma-separated
GENOMES="
mycoplasma      NC_000908.2
clostridium     NC_009089.1
ecoli           NC_000913.3
salmonella      NC_003197.2,NC_003277.2
bacillus        NC_000964.3
pseudomonas     NC_002516.2
streptomyces    NC_003888.3
helicobacter    NC_000915.1
deinococcus     NC_001263.1,NC_001264.1,NC_000958.1,NC_000959.1
vibrio          NC_002505.1,NC_002506.1
"

mkdir -p genomes/bacteria
echo "$GENOMES" | while read -r name ids; do
    [ -z "$name" ] && continue
    curl -fsS --retry 5 -o "genomes/bacteria/$name.fna" \
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=$ids&rettype=fasta&retmode=text"
    echo "  genomes/bacteria/$name.fna  ($ids)"
    sleep 0.5   # NCBI allows at most 3 requests per second without an API key
done
