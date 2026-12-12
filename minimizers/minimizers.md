# Minimizers

A (w, k)-minimizer scheme slides a window of w consecutive k-mers along a sequence and
keeps the smallest k-mer in each window. This folder implements random-order
minimizers, where "smallest" means the smallest hash value. It is the baseline
scheme that the other three schemes are compared against.

| File | What it is |
|---|---|
| `minimizer.py` | the scheme: hashing, sliding-window selection, command line |

The frequency-based minimizer (`freq_minimizers/`) reuses this folder's selection
code and differs only in the ordering. Its tests check that, when every k-mer count
is equal, it selects exactly the same positions as `minimizer.py` (see
[Tests](#tests)).

## Why minimizers

Comparing two long sequences position by position is expensive. A 5 Mb genome has
about 5 million k-mers, and indexing all of them takes a lot of memory. Most of them
are also redundant: neighbouring k-mers share all but one base. Minimizers keep a
small subset of the k-mers while still guaranteeing that two sequences that share a
long enough stretch share a selected k-mer. They were introduced by Roberts et al.
(2004), and read mappers such as minimap2 (Li, 2018) use them to index genomes.

## The algorithm

Notation: `seq` is the sequence, `k` the k-mer length, `w` the number of consecutive
k-mers in a window. Positions are **1-based**: position p is the k-mer
`seq[p-1 : p-1+k]`.

### Step 1. Order the k-mers by hash

Each k-mer is given a number with `zlib.crc32`, and k-mers are compared by that
number:

```python
def kmer_hash(kmer):
    return zlib.crc32(kmer.encode())
```

### Step 2. Take the minimum of every window

For every window of w consecutive k-mers, select the k-mer with the smallest hash.
If two k-mers in a window have the same hash, the leftmost one wins. Neighbouring
windows overlap in w − 1 k-mers, so they often pick the same k-mer. A k-mer that is
the minimum of several windows in a row is recorded only once.

### Step 3. Do it in linear time with a monotonic deque

Recomputing the minimum of each window from scratch costs w comparisons per window.
Instead, `extract_minimizers` keeps a deque of k-mer indices whose hashes increase
from front to back:

```
for each k-mer index i:
    drop indices from the front that have left the window (index < i - w + 1)
    drop indices from the back whose hash is larger than hash[i]
        (they can never be a window minimum again)
    append i
    once at least w k-mers have been seen:
        the front of the deque is this window's minimum
        record it if it differs from the last recorded index
```

Each index is added once and removed at most once, so selection takes O(n) time for
n k-mers. Indices are popped from the back only when their hash is strictly larger,
so among equal hashes the earlier index stays in front, and the leftmost k-mer wins
ties.

### Worked example

`GATTACAGT` with k = 3 and w = 3. The seven 3-mers and their crc32 hashes:

| Position | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---|---|---|---|---|---|---|
| k-mer | GAT | ATT | TTA | TAC | ACA | CAG | AGT |
| crc32 | 267,430,398 | 1,019,753,304 | 1,274,590,760 | 2,453,877,008 | 1,419,137,829 | 2,353,479,932 | 1,562,866,378 |

| Window | k-mers | Minimum |
|---|---|---|
| 1–3 | GAT, ATT, TTA | GAT (position 1) |
| 2–4 | ATT, TTA, TAC | ATT (position 2) |
| 3–5 | TTA, TAC, ACA | TTA (position 3) |
| 4–6 | TAC, ACA, CAG | ACA (position 5) |
| 5–7 | ACA, CAG, AGT | ACA (already recorded) |

Output: positions 1, 2, 3 and 5, so 4 of the 7 k-mers are selected. On a sequence
this short the density is far above 2/(w + 1) = 0.5; the formula holds for long
sequences.

### What the scheme guarantees

- **Every window has a selected k-mer.** Two consecutive selected positions are at most
  w apart. On our genomes the largest gap was exactly w for every w we tested.
- **Shared stretches share a seed.** Any two sequences that share at least w + k − 1
  bases share at least one selected k-mer, because they share a whole window.
- **Density.** On random sequence with a random ordering, about 2/(w + 1) of the k-mers
  are selected.

## Why a hash and not lexicographic order

The first Java version ordered k-mers lexicographically (A < C < G < T). The 2/(w + 1)
density assumes that the ordering is random, and real DNA is not random.
Lexicographically small k-mers such as AAAAAAAAAAAAAAA are common in repeats and
low-complexity regions. So the same few k-mers win many windows: selected positions
bunch up there, gaps open elsewhere, and density can drift from 2/(w + 1). Marçais et
al. (2017) describe this problem and recommend a random ordering instead.

A hash fixes this because it gives similar k-mers unrelated values, so no pattern in
the DNA decides which k-mers win. We use `zlib.crc32` because it is:

- **Deterministic.** The same k-mer always gets the same value, on every run and every
  machine. A read and the reference must agree on which k-mer is smallest, or they
  would select different k-mers from the same sequence. Python's built-in `hash()` is
  randomized each time the interpreter starts, so it cannot be used.
- **Built in.** It is in the standard library, so there is nothing to install.

Two limits: CRC32 was designed to detect errors, not to behave like a random function,
and it gives only 32 bits. Even so, the measured density on random sequence matches
2/(w + 1) (see [Results](#results)).

**Keep the hash the same in every file.** The same one-line function also appears in
`syncmers/closed_syncmer.py` (`smer_hash`) and `freq_minimizers/freq_minimizer.py`
(`kmer_hash`, as the tie-breaker). Changing it in one file but not the others makes
the schemes use different orderings. Any change also changes which positions are
selected, so results from before and after it can't be compared.

## Using it

### Command line

```bash
python3 minimizers/minimizer.py genomes/bacteria/ecoli.fna 15 10
```

Arguments: FASTA file, k, w. Prints one line per selected k-mer, `position<TAB>k-mer`,
with 1-based positions. All records in the FASTA are joined into one sequence.

### From Python (run from the repo root)

```python
from minimizers.minimizer import extract_minimizers, read_fasta

seq = read_fasta("genomes/bacteria/ecoli.fna")
picks = extract_minimizers(seq, k=15, w=10)   # [(position, kmer), ...], 1-based
positions = [p for p, _ in picks]
```

`extract_minimizers` raises `ValueError` if the sequence is shorter than k, or if k or
w is not positive.

### In the test harness

`test_harness/benchmark.py` calls `extract_minimizers` with k = 15 and
w = 4, 6, 8, 10 and 12, the target densities that all four schemes are matched to.

### Tests

This folder has no test file of its own. `freq_minimizers/test_freq_minimizer.py`
compares the frequency-based minimizer against a brute-force version that takes the
minimum of every window directly. It also checks that, with every count equal, the
frequency-based minimizer gives exactly the output of `extract_minimizers`. Together
these checks cover the deque, the window boundaries and leftmost tie-breaking:

```bash
python3 freq_minimizers/test_freq_minimizer.py
```

## Results

**Density on random sequence** (1 Mb of uniform random sequence, k = 15):

| w | Measured density | 2/(w + 1) |
|---|---|---|
| 4 | 0.4000 | 0.4000 |
| 10 | 0.1818 | 0.1818 |
| 20 | 0.0954 | 0.0952 |

**Density and gaps on the project's genomes** (from `results/benchmark/<genome>/schemes.tsv`):

| Genome | w | Density | Mean gap (bp) | SD of gap (bp) | Largest gap (bp) |
|---|---|---|---|---|---|
| *E. coli* | 4 | 0.3999 | 2.50 | 1.12 | 4 |
| *E. coli* | 10 | 0.1816 | 5.51 | 2.87 | 10 |
| *Streptomyces* | 10 | 0.1819 | 5.50 | 2.87 | 10 |
| chr21 | 10 | 0.1823 | 5.49 | 2.87 | 10 |

The hash ordering keeps density on 2/(w + 1) even on repeat-rich *Streptomyces* and
chr21. Gaps are close to uniform between 1 and w.

**Cost.** Selecting minimizers on the whole *E. coli* genome (4.6 Mb, k = 15, w = 10)
takes about 2 s and 0.3 GB of memory in single-threaded Python, and selects 843,041
k-mers.

### In the shared benchmark

`test_harness/benchmark.py` compares all four schemes on simulated 300 bp reads (see
the main README). With k = 15 and w = 10, here are the results for random minimizers,
from `results/benchmark/<genome>/burden.tsv`. *Burden* is the share of the genome's
bases that were mutated. *Conservation* is the share of the reference's seeds in a
read's span that the read also selects. *Ceiling* is the share of those seeds that
contain no mutation, which is the most any scheme can conserve.

| Genomes | Burden | Conservation | Ceiling | Correct | Wrong |
|---|---|---|---|---|---|
| 10 bacteria (mean) | 0% | 0.984 | 1.000 | 99.10% | 0.00% |
| 10 bacteria (mean) | 1% | 0.845 | 0.872 | 99.10% | 0.00% |
| 10 bacteria (mean) | 5% | 0.456 | 0.497 | 99.00% | 0.01% |
| 10 bacteria (mean) | 10% | 0.205 | 0.237 | 98.57% | 0.07% |
| chr21 | 0% | 0.984 | 1.000 | 95.32% | 0.00% |
| chr21 | 1% | 0.847 | 0.874 | 95.32% | 0.05% |
| chr21 | 5% | 0.454 | 0.496 | 92.98% | 0.68% |
| chr21 | 10% | 0.204 | 0.236 | 90.02% | 2.03% |

Almost all reads that are not correct are ambiguous: they lie in repeats, so two
places tie. Minimizers fall a few points short of the ceiling, even on exact reads.
A k-mer's selection depends on its window, so a mutation can unselect k-mers it never
touched. Near the ends of a read, the read's windows also see less sequence than the
reference's do. Closed syncmers, which don't use windows, reach the ceiling exactly
(see [`syncmers/syncmers.md`](../syncmers/syncmers.md#in-the-shared-benchmark)). For the
comparison of all four schemes, see the final report.
