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
