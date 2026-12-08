This is the repository for the `Computational Genomics: Sequences` final project. 

Ashrith Kollu

Julia Tuinman

Mischa Kumar

## To download E. coli genome:
```
curl -o ecoli.fa "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_000913.3&rettype=fasta&retmode=text"
```

## .gitignore
* Ignored any genome files (as they are too large to be pushed into the repo)
* Ignored any .class files since those are just created from compiling

## Human genome
The human genome reference GRCh38 was downloaded from UCSC using `wget -c -t 10 https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz`. Accession GCA_000001405.15. 

## Bacterial genomes
10 bacterial genomes were downloaded from NCBI. They are described below.

| Species / strain | NCBI accession number(s) | Genome size (Mb) | GC content (%) | Sequence complexity | Repetitiveness | Genome architecture |
|---|---|---:|---:|---|---|---|
| *Mycoplasma genitalium* G37 | NC_000908.2 | 0.58 | 32 | Moderate | Low–moderate | 1 circular chromosome |
| *Clostridioides difficile* 630 | NC_009089.1 | 4.29 | 29 | Moderate | Moderate | 1 circular chromosome |
| *Escherichia coli* K-12 MG1655 | NC_000913.3 | 4.64 | 51 | High | Moderate–high | 1 circular chromosome |
| *Salmonella enterica* LT2 | NC_003197.2, NC_003277.2 | 4.95 | 52 | High | Moderate–high | 1 circular chromosome + plasmid |
| *Bacillus subtilis* 168 | NC_000964.3 | 4.22 | 44 | High | Moderate | 1 circular chromosome |
| *Pseudomonas aeruginosa* PAO1 | NC_002516.2 | 6.26 | 67 | High | Moderate–high | 1 circular chromosome |
| *Streptomyces coelicolor* A3(2) | NC_003888.3 | 8.67 | 72 | High | High | 1 linear chromosome |
| *Helicobacter pylori* 26695 | NC_000915.1 | 1.67 | 39 | Moderate–high | Moderate | 1 circular chromosome |
| *Deinococcus radiodurans* R1 | NC_001263.1, NC_001264.1, NC_001265.1 | 3.28 | 67 | High | Moderate | Multiple replicons |
| *Vibrio cholerae* N16961 | NC_002505.1, NC_002506.1 | 4.03 | 48 | High | Moderate | 2 circular chromosomes |