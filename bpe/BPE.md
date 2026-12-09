# BPE tokenizer

Greedy byte-pair-encoding (BPE) tokenizer for DNA, used as the third sampling scheme
alongside minimizers and closed syncmers.

| File | Contents |
|---|---|
| `BPETokenizer.java` | Training, encoding, saving/loading merges, command-line interface |
| `BPETest.java` | Checks against a slow brute-force version, plus hand-worked examples |

Both files are in the Java package `bpe`, so compile and run them **from the repo root**
and use the full class names (`bpe.BPETokenizer`, `bpe.BPETest`).

## How it works

**Training** starts from the four bases. It repeatedly finds the most frequent adjacent
pair of tokens, merges every occurrence of it (left to right, non-overlapping) into a
new token, and records the merge. It stops at the requested vocabulary size, or earlier
if no pair occurs twice. Ties go to the pair with the smaller token ids, so results are
deterministic.

**Encoding** applies the learned merges to a new sequence in the order they were
learned. The output is a partition of the sequence into tokens; each token's start
position is a **token boundary**, which plays the role of a "selected position".

Other details:

- **N and other non-ACGT characters** break the sequence: no token contains or spans
  them. Separate FASTA records (e.g. plasmids) are also kept apart. Lowercase
  (soft-masked) bases are read as normal bases. Positions are 0-based, in the original
  sequence coordinates.
- **Vocabulary size** = 4 bases + number of merges. The merges for a smaller vocabulary
  are always the first merges of a larger one, so a single training run covers every
  smaller size (`truncated(v)` in code, or the `sweep` command).
- **Speed:** pair counts are updated incrementally, so each merge touches only the
  positions where that pair occurs. Training to 16,384 tokens takes 1–11 s per
  bacterial genome and about 1 minute for chr21 or all 10 bacteria combined
  (about 2.5 GB of memory).

## Running everything

From the repo root, after downloading the genomes (see the main README):

```bash
scripts/bpe/bpe_train.sh
```

This compiles the code into `build/`, runs the tests, then for each genome in
`genomes/bacteria/` and `genomes/human/`, plus all bacteria combined:

- trains a tokenizer to 16,384 tokens → `results/bpe/merges/<genome>_16384.tsv`
- measures density at several vocabulary sizes → one table, `results/bpe/density.tsv`

Then the cross-species test, which tokenizes every genome with every trained tokenizer:

```bash
scripts/bpe/bpe_cross_species.sh
```

Output: `results/bpe/cross_species.tsv`, one row per (training genome, test genome,
vocabulary size).

Both scripts accept settings as environment variables, for example a larger vocabulary
or more memory:

```bash
VOCAB=65536 JAVA_MEM=8g scripts/bpe/bpe_train.sh
```

## Results files

Everything in `results/bpe/` is small enough to commit, and is recreated exactly by the
two scripts above.

| File | Contents |
|---|---|
| `merges/<genome>_16384.tsv` | Learned merges for one tokenizer, in order: `left_id`, `right_id`, `left`, `right`, `merged`. 12 files: the 10 bacteria, `chr21`, and `all_bacteria` (all 10 combined). `mycoplasma` stops at 10,831 tokens. |
| `density.tsv` | One row per genome and vocabulary size (16 to 16,384), each tokenizer on its own genome. Columns: `genome`, `vocab_size`, `tokens`, `bases`, `density`, `mean_token_len`, `max_token_len`. |
| `cross_species.tsv` | One row per training genome, test genome and vocabulary size (256 to 16,384). Columns: `train_genome`, `test_genome`, then the same columns as `density.tsv`. Rows at 16,384 for the `mycoplasma` tokenizer are missing, since it stops at 10,831. |

`density` is tokens divided by `bases` (ACGT bases only, N excluded), and
`mean_token_len` is its inverse.

## Individual commands

Compile:

```bash
javac -d build bpe/*.java
```

Run the tests (should print `All 2666 checks passed.`):

```bash
java -cp build bpe.BPETest
```

Train a tokenizer and save its merges. An optional last argument trains on only the
first N bases:

```bash
java -cp build bpe.BPETokenizer train genomes/bacteria/ecoli.fna 16384 results/bpe/merges/ecoli_16384.tsv
```

Tokenize a genome, optionally with a smaller vocabulary. This prints
`position  length  token`; the output is large, so it goes in an ignored folder:

```bash
mkdir -p results/bpe/tokens
```

```bash
java -cp build bpe.BPETokenizer encode results/bpe/merges/ecoli_16384.tsv genomes/bacteria/ecoli.fna 4096 > results/bpe/tokens/ecoli_4096_tokens.tsv
```

Measure density at several vocabulary sizes:

```bash
java -cp build bpe.BPETokenizer sweep results/bpe/merges/ecoli_16384.tsv genomes/bacteria/ecoli.fna 256,1024,4096,16384
```

For chr21 or other large inputs, give Java more memory with `-Xmx6g`, e.g.
`java -Xmx6g -cp build bpe.BPETokenizer train ...`.

## Results: density on each genome

Each tokenizer is trained and evaluated on the same genome. Density = tokens / ACGT
bases (boundaries per base). Full table, with more vocabulary sizes:
`results/bpe/density.tsv`. The learned merges are in `results/bpe/merges/`.

| Genome | GC | Density (V = 1,024) | Density (V = 4,096) | Density (V = 16,384) | Longest token (V = 4,096) | Longest token (V = 16,384) |
|---|---:|---:|---:|---:|---:|---:|
| `clostridium` | 29% | 0.219 | 0.185 | 0.158 | 19 | 2,013 |
| `mycoplasma` | 32% | 0.219 | 0.181 | — | 55 | — |
| `helicobacter` | 39% | 0.224 | 0.188 | 0.158 | 28 | 1,612 |
| `bacillus` | 44% | 0.231 | 0.196 | 0.168 | 10 | 1,533 |
| `vibrio` | 48% | 0.233 | 0.196 | 0.168 | 46 | 210 |
| `ecoli` | 51% | 0.231 | 0.196 | 0.169 | 18 | 1,189 |
| `salmonella` | 52% | 0.233 | 0.197 | 0.170 | 19 | 28 |
| `deinococcus` | 67% | 0.221 | 0.187 | 0.159 | 16 | 438 |
| `pseudomonas` | 67% | 0.220 | 0.185 | 0.159 | 11 | 29 |
| `streptomyces` | 72% | 0.214 | 0.181 | 0.156 | 11 | 34 |
| `chr21` (human) | 41% | 0.226 | 0.188 | 0.160 | 90 | 172 |
| all 10 bacteria | — | 0.230 | 0.197 | 0.172 | 10 | 40 |

*Mycoplasma genitalium* (0.58 Mb) stops at 10,831 tokens: beyond that, no pair of
tokens occurs twice in such a small genome.

What this shows:

- **Density falls slowly with vocabulary size.** Going from 1,024 to 16,384 tokens only
  lowers density from about 0.23 to about 0.16. A separate run with 65,536 tokens
  (`VOCAB=65536`) gives 0.14 on *E. coli*. Random-order minimizers have density
  2/(w+1): 0.18 at w = 10 and 0.095 at w = 20. So BPE can only be matched to
  minimizers and syncmers at the higher densities (roughly w ≤ 12).
- **Large vocabularies memorize repeats.** At 16,384 tokens, four genomes
  (*Clostridium*, *Helicobacter*, *Bacillus*, *E. coli*) have a token over 1,000 bases
  long: BPE has merged an entire repeated element (such as an rRNA operon or an
  insertion sequence) into one token. This matches Popova et al.'s finding that BPE
  vocabularies are driven by repeats. A mutation inside such a token changes a very
  long stretch of the tokenization, which should hurt robustness.
- **Small or repeat-rich genomes reach this point sooner.** At only 4,096 tokens,
  *Mycoplasma* already has a 55-base token and human chr21 a 90-base token (chr21 is
  full of repeats such as Alu elements).
- **Training on more genomes avoids this.** The tokenizer trained on all 10 bacteria
  has no token longer than 40 bases, because a repeat in one genome is not frequent
  enough across all of them to earn a merge.

## Results: cross-species test

Each genome is tokenized by every trained tokenizer, at vocabulary size 4,096 (the
largest size every tokenizer reaches, since *Mycoplasma* stops at 10,831). A higher
density means the vocabulary fits the genome worse: it needs more, shorter tokens to
cover the same sequence. Full table (all pairs, vocabulary sizes 256 to 16,384):
`results/bpe/cross_species.tsv`.

| Tokenized genome | GC | Own tokenizer | Other bacteria (mean) | All 10 bacteria | Human chr21 | Worst tokenizer |
|---|---:|---:|---:|---:|---:|---|
| `clostridium` | 29% | **0.185** | 0.219 | 0.202 | 0.196 | 0.283 (`streptomyces`) |
| `mycoplasma` | 32% | **0.181** | 0.216 | 0.203 | 0.198 | 0.272 (`streptomyces`) |
| `helicobacter` | 39% | **0.188** | 0.215 | 0.202 | 0.206 | 0.262 (`streptomyces`) |
| `bacillus` | 44% | **0.196** | 0.215 | 0.202 | 0.211 | 0.244 (`streptomyces`) |
| `vibrio` | 48% | **0.196** | 0.215 | 0.203 | 0.216 | 0.237 (`streptomyces`) |
| `ecoli` | 51% | **0.196** | 0.214 | 0.200 | 0.219 | 0.230 (`streptomyces`) |
| `salmonella` | 52% | **0.197** | 0.214 | 0.199 | 0.221 | 0.230 (`mycoplasma`) |
| `deinococcus` | 67% | **0.187** | 0.214 | 0.193 | 0.228 | 0.251 (`mycoplasma`) |
| `pseudomonas` | 67% | **0.185** | 0.214 | 0.191 | 0.229 | 0.252 (`mycoplasma`) |
| `streptomyces` | 72% | **0.181** | 0.218 | 0.190 | 0.236 | 0.265 (`mycoplasma`) |
| `chr21` (human) | 41% | **0.188** | 0.216 | 0.207 | — | 0.253 (`streptomyces`) |

What this shows:

- **Every genome is tokenized best by its own tokenizer.** A tokenizer from another
  bacterium raises density by 9–20% on average.
- **GC content explains the worst cases.** The worst tokenizer is always one from the
  opposite end of the GC range: the high-GC *Streptomyces* tokenizer on low-GC genomes,
  and the low-GC *Mycoplasma* tokenizer on high-GC genomes. *Clostridium* tokenized
  with the *Streptomyces* vocabulary has 53% higher density than with its own (0.283 vs
  0.185).
- **The human tokenizer transfers better to low-GC bacteria** (chr21 is 41% GC): 0.196
  on *Clostridium* but 0.236 on *Streptomyces*.
- **Training on all 10 bacteria is a good compromise:** within 1–12% of each genome's
  own tokenizer, and never close to the worst case.
- **The same pattern holds at 16,384 tokens** (see the full table), where *Clostridium*
  takes the place of *Mycoplasma* as the worst low-GC tokenizer.
- Minimizers and syncmers need no training, so their density does not depend on which
  genome they are used on. This is a cost specific to BPE.

These results cover density only. Whether robustness to mutations and read-mapping
accuracy also degrade across species still needs the shared test harness.

## Using BPE with the shared harness

- **Selected positions:** each token's start, from `encode(seq)`.
- **Seeds for read mapping:** tokens of at least some minimum length, from
  `BPETokenizer.filterByLength(tokens, minLen)`. Very short tokens such as single bases
  match almost everywhere in the genome.
- **Matching density:** pick the vocabulary size whose density in
  `results/bpe/density.tsv` is closest to the minimizer/syncmer density being compared.
