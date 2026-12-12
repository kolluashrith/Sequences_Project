# Closed syncmers

A k-mer is a closed syncmer if its smallest s-mer (a substring of length s < k) is
its first or last s-mer. Unlike a minimizer, the choice looks only at the k-mer
itself, with no window. This folder implements closed syncmers with the same hash
ordering as the minimizers.

| File | What it is |
|---|---|
| `closed_syncmer.py` | the scheme: s-mer hashing, selection, command line |

## Why syncmers

Whether a minimizer is selected depends on its neighbours. A mutation can change a
nearby k-mer so that it becomes the new window minimum, or remove the old minimum.
Either way, a k-mer that the mutation never touched can lose its selection. In read
mapping, the read and the reference differ by sequencing errors and real variants,
and we want both to select the same seeds.

Syncmers (Edgar, 2021) avoid this. A k-mer is judged only by its own bases, so:

- the same k-mer is selected wherever it appears, and
- a mutation can only change the selection of the k-mers that contain it.

In the project, closed syncmers are the direct test of the claim that robustness to
mutation improves read mapping. They are compared with minimizers at the same
density.

## The algorithm

Notation: `seq` is the sequence, `k` the k-mer length, `s` the s-mer length
(s < k). Positions are **1-based**: position p is the k-mer `seq[p-1 : p-1+k]`.

### Step 1. Order the s-mers by hash

Each s-mer is given a number with `zlib.crc32`, the same function the minimizers use
for k-mers:

```python
def smer_hash(smer):
    return zlib.crc32(smer.encode())
```

### Step 2. Check where the smallest s-mer sits

A k-mer contains k − s + 1 overlapping s-mers. For each k-mer:

```
for each start position i of a k-mer:
    kmer = seq[i : i+k]
    hashes = [smer_hash(kmer[j : j+s]) for j in 0 .. k-s]
    smallest = min(hashes)
    if hashes[0] == smallest or hashes[-1] == smallest:
        select position i + 1
```

If the smallest hash occurs more than once in the k-mer, the k-mer is selected when
any copy is at either end.

### Worked example

`GATTACAGT` with k = 4 and s = 2. Each 4-mer contains three 2-mers:

| Position | 4-mer | 2-mers (crc32) | Smallest | Selected? |
|---|---|---|---|---|
| 1 | GATT | GA 4,282,038,843 · AT 3,300,784,470 · TT 4,077,395,778 | AT, middle | no |
| 2 | ATTA | AT 3,300,784,470 · TT 4,077,395,778 · TA 2,664,823,721 | TA, last | **yes** |
| 3 | TTAC | TT 4,077,395,778 · TA 2,664,823,721 · AC 1,198,423,185 | AC, last | **yes** |
| 4 | TACA | TA 2,664,823,721 · AC 1,198,423,185 · CA 2,606,137,151 | AC, middle | no |
| 5 | ACAG | AC 1,198,423,185 · CA 2,606,137,151 · AG 1,073,985,672 | AG, last | **yes** |
| 6 | CAGT | CA 2,606,137,151 · AG 1,073,985,672 · GT 2,464,636,624 | AG, middle | no |

Output: positions 2, 3 and 5. Positions 2 and 3 are adjacent, which shows the
clumping that makes syncmer spacing less even than minimizer spacing.

### Density

On random sequence with a random ordering, the smallest of the k − s + 1 s-mers is
equally likely to be at any offset. It lands at one of the two ends with probability

```
density = 2 / (k - s + 1)
```

To match a minimizer's density 2/(w + 1), set k − s = w, that is s = k − w. The test
harness does this: with k = 15, w = 10 uses s = 5.

### Spacing

With s = k − w, consecutive closed syncmers are at most w apart, the same bound as
minimizers. Within that bound the gaps are much less even: syncmers often come in
adjacent pairs, as in the example above, and then leave a long gap. At w = 10 on
*E. coli*, the gap standard deviation is 3.51 bp, against 2.87 bp for minimizers (see
[Results](#results)).

## Why a hash and not lexicographic order

The first Java version ordered s-mers lexicographically. The density formula assumes
a random ordering, and with lexicographic order s-mers like AAAAA would be "smallest"
far more often than chance in real DNA, because they are common in repeats and
low-complexity regions. That biases which k-mers are selected and can move the
density away from 2/(k − s + 1). We use `zlib.crc32` because it is deterministic (the
same s-mer always gets the same value, unlike Python's randomized `hash()`) and
built in. Using the same hash as `minimizers/minimizer.py` also means both schemes rank
substrings the same way, which keeps the comparison fair. See
[`minimizers/minimizers.md`](../minimizers/minimizers.md#why-a-hash-and-not-lexicographic-order)
for the full reasoning.

**Keep the hash the same in every file.** If `smer_hash` changes here, change
`kmer_hash` in `minimizers/minimizer.py` and `freq_minimizers/freq_minimizer.py` too.

## Using it

### Command line

```bash
python3 syncmers/closed_syncmer.py genomes/bacteria/ecoli.fna 15 5
```

Arguments: FASTA file, k, s (s < k). Prints one line per selected k-mer,
`position<TAB>k-mer`, with 1-based positions. All records in the FASTA are joined into
one sequence.

### From Python (run from the repo root)

```python
from syncmers.closed_syncmer import closed_syncmers, read_fasta

seq = read_fasta("genomes/bacteria/ecoli.fna")
picks = closed_syncmers(seq, k=15, s=5)   # [(position, kmer), ...], 1-based
positions = [p for p, _ in picks]
```

### In the test harness

`test_harness/benchmark.py` calls `closed_syncmers` with k = 15 and s = k − w for
w = 4, 6, 8, 10 and 12 (s = 11, 9, 7, 5 and 3).

### Tests

This folder has no test file yet. The density checks under [Results](#results) were run
by hand.

## Results

**Density on random sequence** (1 Mb of uniform random sequence, k = 15):

| s | Measured density | 2/(k − s + 1) |
|---|---|---|
| 11 | 0.4002 | 0.4000 |
| 5 | 0.1833 | 0.1818 |
| 3 | 0.1686 (300 kb sample) | 0.1538 |

**Density and gaps on the project's genomes** (from `results/benchmark/<genome>/schemes.tsv`):

| Genome | s (w) | Density | Target | Mean gap (bp) | SD of gap (bp) | Largest gap (bp) |
|---|---|---|---|---|---|---|
| *E. coli* | 11 (4) | 0.4001 | 0.400 | 2.50 | 1.28 | 4 |
| *E. coli* | 5 (10) | 0.1832 | 0.182 | 5.46 | 3.51 | 10 |
| *E. coli* | 3 (12) | 0.1721 | 0.154 | 5.81 | 4.09 | 12 |
| *Streptomyces* | 5 (10) | 0.1839 | 0.182 | 5.44 | 3.49 | 10 |
| chr21 | 5 (10) | 0.1876 | 0.182 | 5.33 | 3.51 | 10 |
| chr21 | 3 (12) | 0.1795 | 0.154 | 5.57 | 3.96 | 12 |

Density stays close to the formula down to s = 5. At **s = 3 it overshoots by 8–17%**
(0.166–0.180 against 0.154), so the benchmark flags it as unmatched on *E. coli* and
chr21. The cause is ties, not the genomes: on random sequence s = 3 also gives 0.169.
There are only 64 distinct 3-mers, so a 15-mer often contains its smallest 3-mer twice,
and the "either copy at an end" rule selects it if either copy is at an end. Counting
only k-mers whose smallest 3-mer occurs once gives 0.138 on the same random sequence.
At s = 5 ties are rare, and the two counts are 0.183 and 0.181.

**Cost.** Selecting closed syncmers on the whole *E. coli* genome (4.6 Mb, k = 15, s = 5)
takes about 8 s in single-threaded Python, against about 2 s for minimizers. The
reason is the implementation, not the scheme: each k-mer recomputes all k − s + 1
s-mer hashes, about k operations per position. A faster version would hash each s-mer
once and slide a window minimum over the s-mer hashes with a deque, as
`minimizers/minimizer.py` does.

### In the shared benchmark

`test_harness/benchmark.py` compares all four schemes on simulated 300 bp reads (see
the main README). With k = 15 and w = 10 (s = 5), here are the results for closed
syncmers, from `results/benchmark/<genome>/burden.tsv`. *Burden* is the share of the
genome's bases that were mutated. *Conservation* is the share of the reference's seeds
in a read's span that the read also selects. *Ceiling* is the share of those seeds
that contain no mutation, which is the most any scheme can conserve.

| Genomes | Burden | Conservation | Ceiling | Correct | Wrong |
|---|---|---|---|---|---|
| 10 bacteria (mean) | 0% | 1.000 | 1.000 | 99.10% | 0.00% |
| 10 bacteria (mean) | 1% | 0.872 | 0.872 | 99.11% | 0.00% |
| 10 bacteria (mean) | 5% | 0.497 | 0.497 | 99.00% | 0.01% |
| 10 bacteria (mean) | 10% | 0.237 | 0.237 | 98.65% | 0.07% |
| chr21 | 0% | 1.000 | 1.000 | 95.32% | 0.00% |
| chr21 | 1% | 0.874 | 0.874 | 95.37% | 0.00% |
| chr21 | 5% | 0.499 | 0.499 | 93.19% | 0.94% |
| chr21 | 10% | 0.236 | 0.236 | 90.48% | 1.56% |

Conservation equals the ceiling at every burden. A closed syncmer depends only on its
own bases, so every seed without a mutation inside is selected again. Minimizers
reach 0.456 at 5% burden, against 0.497 for syncmers. In bacteria this extra
conservation barely changes mapping. On chr21 at 10% burden, syncmers have the most
correct reads and the fewest wrong ones of the four schemes. For the comparison of
all four schemes, see the final report.