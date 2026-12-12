# Comparing DNA Sampling Schemes

Final project for **Computational Genomics: Sequences**.

Ashrith Kollu · Julia Tuinman · Mischa Kumar

We compare four ways of sampling a DNA sequence: **minimizers**, **closed syncmers**,
**frequency-based minimizers** and a **byte-pair-encoding (BPE) tokenizer**. The first two
use a fixed (hash) ordering; the last two learn from k-mer or pair frequencies in a genome. We measure density, spacing and robustness to
mutations, and test whether those metrics predict how well each scheme seeds read mapping.

## Repository layout

```
README.md
.gitignore
minimizers/
    minimizer.py            (w, k)-minimizers, hash ordering
    minimizers.md           how the algorithm works, and results
syncmers/
    closed_syncmer.py       closed syncmers, hash ordering
    syncmers.md             how the algorithm works, and results
freq_minimizers/            frequency-based minimizers (rarest k-mer first)
    freq_minimizer.py       counting, selection, command line
    test_freq_minimizer.py  checks against brute force and minimizer.py
    fm_stats.py             genome-level comparison with random minimizers
    freq_minimizers.md      how the algorithm works, and results
bpe/                        BPE tokenizer (Python)
    bpe_tokenizer.py        training, encoding, command line
    test_bpe.py             checks against a brute-force version
    BPE.md                  BPE documentation and results
scripts/
    download_bacteria.sh    10 bacterial genomes   -> genomes/bacteria/
    download_human.sh       human chr21            -> genomes/human/
    bpe/
        bpe_train.sh            test, then train BPE on every genome
        bpe_cross_species.sh    tokenize every genome with every tokenizer
    freq_minimizers/
        fm_stats.sh             test, then compare with random minimizers on every genome
    write_exact_fastqs.sh   exact simulated reads    -> reads/exact/
    write_mutated_reads.sh  mutated genomes + reads  -> reads/mutated/<burden>/
results/
    bpe/                    BPE density tables, and the trained merges (merges/) the benchmark loads
    freq_minimizers/        k-mer repetitiveness and density tables (small, committed)
    benchmark/              benchmark tables per genome, and plots/ (committed)
docs/                       proposal, midterm presentation, project instructions
genomes/                    genome files (not committed; created by the scripts)
reads/
    exact/                  Exact-read simulated FASTQ files to evaluate performance accuracy
    mutated/                Mutated-read simulated FASTQ files to evaluate robustness
test_harness/
    fastq_sim.py            Generate a fastq file with randomly sampled reads from a specified reference file
    mutate_genome.py        Synthetically spike in mutations at various mutation burdens and save the mutated file
    benchmark.py            Run all four schemes on the reads: density, spacing, conservation, mapping, cost
    images.py               Plot the benchmark tables (needs matplotlib)
```

## Requirements

- Python 3.8 or newer (`python3 --version`). All the code uses only the standard library,
  except the plotting script `test_harness/images.py`, which needs matplotlib
  (`python3 -m pip install matplotlib`).
- `curl` (preinstalled on macOS)

## Genomes

Run all commands from the repo root. To download everything:

```bash
scripts/download_bacteria.sh
```

```bash
scripts/download_human.sh
```

### Bacterial genomes

10 bacterial genomes from NCBI, saved as `genomes/bacteria/<name>.fna`. Genomes with
several replicons are saved as one file, with one FASTA record per replicon.

| Name | Species / strain | NCBI accession number(s) | Genome size (Mb) | GC content (%) | Sequence complexity | Repetitiveness | Genome architecture |
|---|---|---|---:|---:|---|---|---|
| `mycoplasma` | *Mycoplasma genitalium* G37 | NC_000908.2 | 0.58 | 32 | Moderate | Low–moderate | 1 circular chromosome |
| `clostridium` | *Clostridioides difficile* 630 | NC_009089.1 | 4.29 | 29 | Moderate | Moderate | 1 circular chromosome |
| `ecoli` | *Escherichia coli* K-12 MG1655 | NC_000913.3 | 4.64 | 51 | High | Moderate–high | 1 circular chromosome |
| `salmonella` | *Salmonella enterica* LT2 | NC_003197.2, NC_003277.2 | 4.95 | 52 | High | Moderate–high | 1 circular chromosome + plasmid |
| `bacillus` | *Bacillus subtilis* 168 | NC_000964.3 | 4.22 | 44 | High | Moderate | 1 circular chromosome |
| `pseudomonas` | *Pseudomonas aeruginosa* PAO1 | NC_002516.2 | 6.26 | 67 | High | Moderate–high | 1 circular chromosome |
| `streptomyces` | *Streptomyces coelicolor* A3(2) | NC_003888.3 | 8.67 | 72 | High | High | 1 linear chromosome |
| `helicobacter` | *Helicobacter pylori* 26695 | NC_000915.1 | 1.67 | 39 | Moderate–high | Moderate | 1 circular chromosome |
| `deinococcus` | *Deinococcus radiodurans* R1 | NC_001263.1, NC_001264.1, NC_000958.1, NC_000959.1 | 3.28 | 67 | High | Moderate | 2 chromosomes + 2 plasmids |
| `vibrio` | *Vibrio cholerae* N16961 | NC_002505.1, NC_002506.1 | 4.03 | 48 | High | Moderate | 2 circular chromosomes |

<details>
<summary>Downloading the bacterial genomes one at a time instead</summary>

Each command fetches every replicon of a species in one file (NCBI accepts several
accessions separated by commas).

```bash
wget -c -t 10 -O ecoli.fna "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_000913.3&rettype=fasta&retmode=text"
```

```bash
wget -c -t 10 -O bacillus.fna "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_000964.3&rettype=fasta&retmode=text"
```

```bash
wget -c -t 10 -O mycoplasma.fna "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_000908.2&rettype=fasta&retmode=text"
```

```bash
wget -c -t 10 -O pseudomonas.fna "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_002516.2&rettype=fasta&retmode=text"
```

```bash
wget -c -t 10 -O streptomyces.fna "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_003888.3&rettype=fasta&retmode=text"
```

```bash
wget -c -t 10 -O clostridium.fna "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_009089.1&rettype=fasta&retmode=text"
```

```bash
wget -c -t 10 -O salmonella.fna "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_003197.2,NC_003277.2&rettype=fasta&retmode=text"
```

```bash
wget -c -t 10 -O helicobacter.fna "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_000915.1&rettype=fasta&retmode=text"
```

```bash
wget -c -t 10 -O deinococcus.fna "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_001263.1,NC_001264.1,NC_000958.1,NC_000959.1&rettype=fasta&retmode=text"
```

```bash
wget -c -t 10 -O vibrio.fna "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_002505.1,NC_002506.1&rettype=fasta&retmode=text"
```

</details>

### Human genome

The human reference is GRCh38 / hg38 (accession GCA_000001405.15) from UCSC. The full
genome can be downloaded with:

```bash
wget -c -t 10 https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz
```

The experiments use a single chromosome, chr21 (46 Mb, of which 40 Mb are not N): the
whole 3.1 Gb genome is too large to process in memory, and the project plan uses one
chromosome.
`scripts/download_human.sh` downloads chr21 on its own. If you already have the full
`hg38.fa.gz`, it can extract chr21 from that file instead:

```bash
HG38=path/to/hg38.fa.gz scripts/download_human.sh
```

### Mutated genomes

The synthetically-generated mutated genomes are generated at the same time as the fastqs for it; these stages are combined in the shell file at `scripts/write_mutated_reads.sh`.

## Running the schemes

### Minimizers

```bash
python3 minimizers/minimizer.py genomes/bacteria/ecoli.fna 15 10
```

Arguments: FASTA file, k, w. Prints `position  k-mer` for each selected k-mer, with
1-based positions. See [`minimizers/minimizers.md`](minimizers/minimizers.md) for how the
algorithm works, a worked example, and results, and
[Notes on the minimizer and syncmer code](#notes-on-the-minimizer-and-syncmer-code).

### BPE

Train and evaluate on every genome (about 10 minutes):

```bash
scripts/bpe/bpe_train.sh
```

Cross-species test (about 22 minutes):

```bash
scripts/bpe/bpe_cross_species.sh
```

See [`bpe/BPE.md`](bpe/BPE.md) for the individual commands and the results.

### Closed syncmers

```bash
python3 syncmers/closed_syncmer.py genomes/bacteria/ecoli.fna 15 11
```

Arguments: FASTA file, k, s (s < k). Prints `position  k-mer` for each selected k-mer, with
1-based positions. A k-mer is selected if its smallest s-mer is at its first or last
offset. See [`syncmers/syncmers.md`](syncmers/syncmers.md) for how the algorithm works, a
worked example, and results.

### Frequency-based minimizers

```bash
python3 freq_minimizers/freq_minimizer.py genomes/bacteria/ecoli.fna 15 10
```

Arguments: FASTA file, k, w, and optionally a second FASTA to count k-mers in (default: the
same file). Same output as the minimizer: `position  k-mer`, 1-based. The k-mers are
ordered by how often they occur in the genome, rarest first, with the crc32 hash as
tie-breaker, so with all counts equal it selects exactly what `minimizers/minimizer.py` does.

Compare with random minimizers on every genome (about 8 minutes; chr21 needs about 6 GB of memory):

```bash
scripts/freq_minimizers/fm_stats.sh
```

See [`freq_minimizers/freq_minimizers.md`](freq_minimizers/freq_minimizers.md) for how the algorithm works,
a worked example, and the results.

### Notes on the minimizer and syncmer code

- **Hash ordering.** Minimizers rank k-mers and closed syncmers rank s-mers by their
  `zlib.crc32` value, not lexicographically. The one-line function is duplicated:
  `kmer_hash` in `minimizers/minimizer.py` and `freq_minimizers/freq_minimizer.py` (as the
  tie-breaker), and `smer_hash` in `syncmers/closed_syncmer.py`.
  **If the hash is changed in one file, change it in the others**, so both schemes use the
  same ordering. Any change also changes which positions are selected, so results from
  before the change are not comparable with results after it.

### Test Harness

Generate both exact and mutated fastq files locally by running the shell files:

```bash
bash scripts/write_exact_fastqs.sh
bash scripts/write_mutated_fastqs.sh
```

For each fastq file, the actual base pairs of match start and end are in the read name (starting with @, first line of each segment). Bases are 1-indexed.

## Reproducing the results in the report

All commands run from the repo root. The tables and plots the report uses are already
committed under `results/`, so these steps are only needed to regenerate them.

1. **Download the genomes** (see [Genomes](#genomes)):

   ```bash
   scripts/download_bacteria.sh
   ```

   ```bash
   scripts/download_human.sh
   ```

2. **Simulate the reads.** First the exact reads, then the mutated genomes and their
   reads at burdens of 0.1, 0.5, 1, 2, 5 and 10%:

   ```bash
   bash scripts/write_exact_fastqs.sh
   ```

   ```bash
   bash scripts/write_mutated_reads.sh
   ```

3. **(Optional) Retrain BPE.** The trained merges are committed in
   `results/bpe/merges/`, and the benchmark loads them. To retrain:

   ```bash
   scripts/bpe/bpe_train.sh
   ```

4. **Run the benchmark** on every genome. It writes `schemes.tsv`, `gaps.tsv`,
   `burden.tsv` and `divergence.tsv` to `results/benchmark/<genome>/`:

   ```bash
   python3 test_harness/benchmark.py genomes/bacteria genomes/human
   ```

5. **Make the plots** (needs matplotlib), written to `results/benchmark/plots/`:

   ```bash
   python3 test_harness/images.py
   ```

6. **Compare repeat seeds of random and frequency-based minimizers** on whole genomes,
   written to `results/freq_minimizers/`:

   ```bash
   scripts/freq_minimizers/fm_stats.sh
   ```

Where each part of the report comes from:

| In the report | File |
|---|---|
| Figure 1 (seed conservation) | `results/benchmark/plots/conservation_vs_burden_mean.png` |
| Figure 2 (mapping accuracy) | `results/benchmark/plots/accuracy_vs_burden.png` |
| Figure 3 (gaps between seeds) | `results/benchmark/plots/gaps.png` |
| Density, conservation and mapping numbers | `results/benchmark/<genome>/schemes.tsv`, `burden.tsv`, `divergence.tsv` |
| Index size and runtime | `results/benchmark/plots/cost.tsv` |
| Repeat seeds (random vs frequency-based) | `results/freq_minimizers/density.tsv` |

## What is not committed

`.gitignore` excludes:

- **`genomes/`, `reads/` and genome files** (`*.fa`, `*.fna`, `*.fastq`, `*.gz`, `*.zip`): too
  large for git; recreate with the download scripts.
- **Token files** (`*_tokens.tsv`, `results/**/tokens/`): the full tokenization of a
  genome is tens of MB; recreate with `python3 bpe/bpe_tokenizer.py encode`.
- **`__pycache__/` and `*.pyc`:** Python's compiled-file cache.
