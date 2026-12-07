# BPE tokenizer

Greedy byte-pair-encoding (BPE) tokenizer for DNA, used as the third sampling scheme
alongside minimizers and closed syncmers.

| File | Contents |
|---|---|
| `BPETokenizer.java` | Training, encoding, saving/loading merges, command-line interface |
| `BPETest.java` | Checks against a slow brute-force version, plus hand-worked examples |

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
  them. FASTA records are also kept apart. Positions are 0-based, in the original
  sequence coordinates.
- **Vocabulary size** = 4 bases + number of merges. The merges for a smaller vocabulary
  are always the first merges of a larger one, so a single training run covers every
  smaller size (`truncated(v)` in code, or the `sweep` command).
- **Speed:** pair counts are updated incrementally, so each merge touches only the
  positions where that pair occurs. Training to 4,096 tokens on the whole *E. coli*
  genome (4.6 Mb) takes about 5 s.

## Usage

Compile, and run the tests:

```bash
javac BPETokenizer.java BPETest.java
```

```bash
java BPETest
```

Train a vocabulary and save its merges (the optional last argument trains on only the
first N bases):

```bash
java BPETokenizer train ecoli.fa 4096 ecoli_4096.tsv
```

Tokenize a genome, optionally with a smaller vocabulary. This prints
`position  length  token`:

```bash
java BPETokenizer encode ecoli_4096.tsv ecoli.fa 1024 > ecoli_tokens.tsv
```

Measure density at several vocabulary sizes, for matching density with the other schemes:

```bash
java BPETokenizer sweep ecoli_4096.tsv ecoli.fa 16,64,256,1024,4096
```

For the human chromosome, give Java more memory (e.g. `java -Xmx8g ...`), or train on a
sample with the `maxTrainBases` argument.

## Density on *E. coli* K-12 (trained and encoded on the same genome)

Density = tokens / ACGT bases (boundaries per base).

| Vocabulary size | Density | Mean token length | Max token length |
|---:|---:|---:|---:|
| 16 | 0.572 | 1.75 | 3 |
| 64 | 0.377 | 2.65 | 4 |
| 256 | 0.287 | 3.49 | 6 |
| 1,024 | 0.231 | 4.32 | 7 |
| 4,096 | 0.196 | 5.10 | 18 |

For comparison, random-order minimizers have density 2/(w+1): 0.18 at w = 10 and
0.095 at w = 20. To match the lower densities, BPE needs vocabularies larger than
4,096.

## Using BPE with the shared harness

- **Selected positions:** each token's start, from `encode(seq)`.
- **Seeds for read mapping:** tokens of at least some minimum length, from
  `BPETokenizer.filterByLength(tokens, minLen)`. Very short tokens such as single bases
  match almost everywhere in the genome.
- **Cross-species test:** train on one genome (`train`), then `encode` or `sweep` a
  different one with that merges file.
