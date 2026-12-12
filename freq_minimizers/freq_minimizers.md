# Frequency-based minimizers

A frequency-based minimizer is a normal (w, k)-minimizer whose ordering comes from
k-mer counts in a reference genome, rarest first, instead of from a random hash.
This folder implements it, tests it, and compares it with random minimizers on the
project's genomes.

| File | What it is |
|---|---|
| `freq_minimizer.py` | the scheme: k-mer counting, ordering, sliding-window selection, command line |
| `test_freq_minimizer.py` | checks (hand-worked examples, brute force, agreement with `minimizers/minimizer.py`) |
| `fm_stats.py` | genome-level comparison with random minimizers, writes `results/freq_minimizers/` |
| `../scripts/freq_minimizers/fm_stats.sh` | runs the tests, then `fm_stats.py` on every genome |

## Why this scheme is in the project

Minimizers and closed syncmers pick positions with a fixed, arbitrary ordering (a
hash). BPE learns from the genome: it merges the most frequent pairs. That makes BPE
differ from the other two schemes in two ways at once, so on its own you can't tell
which difference causes its results. The frequency-based minimizer fills the gap:

| | Arbitrary order (hash) | Order learned from genome frequency |
|---|---|---|
| **Fixed-length k-mers, chosen per window** | random minimizer, closed syncmer | **frequency-based minimizer** |
| **Variable-length tokens** | | BPE |

Each pair of schemes then isolates one question:

- **Random minimizer vs closed syncmer:** does a context-free choice (syncmers look only
  at the k-mer itself) keep seeds stable under mutation better than a window-based one?
- **Random minimizer vs frequency-based minimizer:** what does learning from frequency
  buy you, when the selection method is the same?
- **Frequency-based minimizer vs BPE:** both learn from frequency. Is it better to keep
  fixed k-mers or to cut the sequence into variable-length tokens?

Both frequency-based schemes end up putting more of their picks in rare sequence,
by different routes:
- **BPE** merges common sequence into long tokens, which leaves few token boundaries
  there, while rare sequence stays as many short tokens.
- **The frequency-based minimizer** prefers rare k-mers directly.

## The algorithm

Notation: `seq` is the sequence, `k` the k-mer length, `w` the number of consecutive
k-mers in a window. Positions are **1-based**: position p is the k-mer
`seq[p-1 : p-1+k]`.

### Step 1. Training: count k-mers in the reference

Slide over the reference genome once and count every k-mer:

```
counts = {}
for each position i in the reference:
    counts[reference[i : i+k]] += 1
```

That's the whole training step. Compared with BPE:

| | BPE | Frequency-based minimizer |
|---|---|---|
| What is counted | adjacent token pairs | k-mers of fixed length k |
| How many passes | one per merge (up to 16,380), counts change after every merge | one |
| What is kept | an ordered list of merges | a table k-mer → count |
| Time on *E. coli* | ~15 s | ~3 s |

K-mers containing N are skipped. K-mers aren't made canonical: a k-mer and its reverse
complement are counted separately. That matches the other schemes, and the harness reads
all come from the forward strand.

### Step 2. The ordering

Every k-mer gets a key, and smaller keys win:

```
key(kmer) = (count(kmer), crc32(kmer))
```

The count comes first, so rarer k-mers win. Ties are broken by the same `crc32` hash
that `minimizers/minimizer.py` uses. Two consequences:

- **It falls back to the random minimizer.** If all counts are equal, the ordering is
  exactly the random minimizer's, and the tests check that the outputs are identical.
  The frequency-based minimizer is the random minimizer with a "prefer rare k-mers"
  rule added on top.
- **K-mers that aren't in the table count as 1.** A read can contain k-mers that never
  appear in the reference, either because of a mutation or because the counts came
  from another species. With count 0 they'd beat every real k-mer nearby. A mutation
  creates up to k such k-mers, and they'd take the selection away from correct,
  matchable k-mers in up to w windows around it. Count 1 makes them compete by hash
  with the reference's unique k-mers, the same as in a random minimizer. This is the
  `UNSEEN_COUNT` constant.

In code the key is the single integer `count * 2^32 + crc32`, which sorts the same way
as the pair.

### Step 3. Selection: sliding-window minimum

For every window of w consecutive k-mers, select the k-mer with the smallest key. On
ties, take the leftmost. A k-mer that wins several windows in a row is reported once.

Checking each window in full would take O(n·w) time. The code uses a **monotonic deque**
instead, the same technique as Mischa's minimizer:

```
deque = []            # indices of k-mers whose keys increase from front to back
for i in 0 .. n_kmers-1:
    drop the front if it has left the window   (index <= i - w)
    pop from the back while key[back] > key[i] # they can never be a minimum again
    push i on the back
    if i >= w-1: front of deque = minimum of window [i-w+1, i]
```

Each index is pushed and popped at most once, so this is O(n) overall. K-mers containing
N are never pushed, so they're never selected.

### Worked example

Take the toy "genome" `TCTACACTGTCTTTCT`, with k = 3 and w = 4. It has 14 k-mers.
`TCT` occurs 3 times; every other k-mer occurs once. The hash rank is the k-mer's
position among the 12 distinct k-mers sorted by crc32 (1 = smallest).

| pos | k-mer | count | hash rank |
|---:|---|---:|---:|
| 1 | TCT | **3** | 1 |
| 2 | CTA | 1 | 6 |
| 3 | TAC | 1 | 9 |
| 4 | ACA | 1 | 7 |
| 5 | CAC | 1 | 8 |
| 6 | ACT | 1 | 3 |
| 7 | CTG | 1 | 12 |
| 8 | TGT | 1 | 5 |
| 9 | GTC | 1 | 11 |
| 10 | TCT | **3** | 1 |
| 11 | CTT | 1 | 4 |
| 12 | TTT | 1 | 2 |
| 13 | TTC | 1 | 10 |
| 14 | TCT | **3** | 1 |

There are 11 windows, each of 4 k-mers:

| window (positions) | random minimizer picks | frequency-based picks |
|---|---|---|
| 1–4 | 1 TCT | 2 CTA |
| 2–5 | 2 CTA | 2 CTA |
| 3–6 | 6 ACT | 6 ACT |
| 4–7 | 6 ACT | 6 ACT |
| 5–8 | 6 ACT | 6 ACT |
| 6–9 | 6 ACT | 6 ACT |
| 7–10 | 10 TCT | 8 TGT |
| 8–11 | 10 TCT | 11 CTT |
| 9–12 | 10 TCT | 12 TTT |
| 10–13 | 10 TCT | 12 TTT |
| 11–14 | 14 TCT | 12 TTT |

After removing repeats:

- **Random:** 1 TCT, 2 CTA, 6 ACT, 10 TCT, 14 TCT. That's 5 seeds, and 3 of them are
  the repeated k-mer `TCT`. A read seeded with `TCT` matches 3 places in the genome,
  so it can't be placed.
- **Frequency-based:** 2 CTA, 6 ACT, 8 TGT, 11 CTT, 12 TTT. That's also 5 seeds, and
  every one of them occurs once, so each points to exactly one place.

`TCT` has the smallest hash, so the random ordering picks it whenever it's in the
window. The frequency ordering ranks it last, because count 3 is worse than every
count 1.

You can reproduce this with:

```bash
printf ">toy\nTCTACACTGTCTTTCT\n" > /tmp/toy.fa
```

```bash
python3 freq_minimizers/freq_minimizer.py /tmp/toy.fa 3 4
```

```bash
python3 minimizers/minimizer.py /tmp/toy.fa 3 4
```

### The guarantee is unchanged

Every window of w k-mers still contains a selected k-mer, as for any minimizer. So a
read of length ≥ w + k − 1 that matches the reference exactly shares at least one
selected k-mer with it. The tests check this on random sequences. Only *which* k-mer is
chosen in each window changes.

## Using it

### From Python (run from the repo root)

```python
from freq_minimizers.freq_minimizer import read_fasta, count_kmers, extract_freq_minimizers

genome = read_fasta("genomes/bacteria/ecoli.fna")
counts = count_kmers(genome, 15)                         # training, ~3 s

seeds = extract_freq_minimizers(genome, 15, 10, counts)  # [(1-based position, kmer), ...]
read_seeds = extract_freq_minimizers(read_seq, 15, 10, counts)

# cross-species: E. coli counts applied to Salmonella
cross = extract_freq_minimizers(read_fasta("genomes/bacteria/salmonella.fna"), 15, 10, counts)
```

For reads, count the reference **once** and pass the same `counts` to every read. Without
`counts`, the function counts the sequence you pass in, which for a 300 bp read means
almost every k-mer gets count 1, the same as the random minimizer.

| Function | Returns |
|---|---|
| `read_fasta(path)` | the sequence, with records joined and uppercased (same as Mischa's) |
| `count_kmers(seq, k)` | `Counter {kmer: count}`, the training step |
| `extract_freq_minimizers(seq, k, w, counts=None)` | `[(1-based position, kmer), ...]` |
| `density(seq, k, w, counts=None)` | selected k-mers / k-mers |
| `kmer_keys(seq, k, counts)` | the order key of every k-mer (None for k-mers with N) |
| `select_minimum_indices(keys, w)` | 0-based indices of the window minima (internal) |
| `kmer_hash(kmer)` | the crc32 tie-breaker |

### Command line

```bash
python3 freq_minimizers/freq_minimizer.py genomes/bacteria/ecoli.fna 15 10
```

This prints `position<TAB>kmer` (1-based), the same format as `minimizers/minimizer.py`.
An optional fourth argument gives another FASTA to count k-mers in, for the
cross-species version.

### Tests

```bash
python3 freq_minimizers/test_freq_minimizer.py
```

It should print `All 10580 checks passed.` The tests cover the worked examples, agreement
with `minimizers/minimizer.py` when all counts are equal, agreement with a brute-force
version on random sequences (with and without N), and the every-window guarantee.

### Genome-level results

```bash
scripts/freq_minimizers/fm_stats.sh
```

It takes about 8 minutes, most of it chr21, and needs about 6 GB of memory for chr21. Results go to
`results/freq_minimizers/`. Settings: `K=15 WS=5,8,10,12,20` (environment variables).

## Results

**Why compare repeat seeds.** The project asks whether a scheme's properties predict how
well it seeds read mapping. The frequency-based minimizer was added to separate BPE's
two differences from minimizers (see [Why this scheme is in the project](#why-this-scheme-is-in-the-project)).
Its one change from the random minimizer is to prefer rare k-mers, so the first thing
to check is whether that change works: does it select fewer k-mers that occur more than
once in the genome? A repeated seed matches several places in the reference, which
makes a read harder to place. This section measures that on whole genomes, before any
reads are mapped. The next section ([In the shared benchmark](#in-the-shared-benchmark))
then checks whether it helps read mapping.

Results are in `results/freq_minimizers/`, with k = 15 and w = 5, 8, 10, 12 and 20,
over whole genomes:
- `kmer_counts.tsv` gives, for each genome, the fraction of k-mer positions whose k-mer
  occurs once, 2–9 times, or 10 or more times.
- `density.tsv` has one row per genome, w and scheme:
  - `density`: selected k-mers divided by all k-mers.
  - `repeat_frac`: the fraction of selected k-mers that occur 2 or more times in the
    genome, so they are seeds that match more than one place.
  - `mean_count`: the mean genome count of the selected k-mers.

At w = 10 (from `density.tsv`; the random minimizer's expected density is 2/11 = 0.1818):

| genome | k-mer positions that are repeats | repeat seeds, random | repeat seeds, frequency | density, random | density, frequency |
|---|---:|---:|---:|---:|---:|
| bacillus | 3.1% | 3.1% | 1.6% | 0.1819 | 0.1825 (+0.3%) |
| clostridium | 10.6% | 10.5% | 3.5% | 0.1817 | 0.1851 (+1.9%) |
| deinococcus | 9.7% | 9.7% | 3.2% | 0.1815 | 0.1849 (+1.9%) |
| ecoli | 4.3% | 4.3% | 2.9% | 0.1816 | 0.1830 (+0.8%) |
| helicobacter | 5.2% | 5.2% | 2.7% | 0.1819 | 0.1834 (+0.8%) |
| mycoplasma | 4.2% | 4.1% | 3.7% | 0.1818 | 0.1848 (+1.6%) |
| pseudomonas | 14.2% | 14.2% | 2.1% | 0.1819 | 0.1864 (+2.5%) |
| salmonella | 3.7% | 3.7% | 1.8% | 0.1818 | 0.1827 (+0.5%) |
| streptomyces | 21.5% | 21.6% | 3.4% | 0.1819 | 0.1894 (+4.2%) |
| vibrio | 4.8% | 4.8% | 4.3% | 0.1818 | 0.1841 (+1.3%) |
| chr21 | 34.1% | 34.3% | 31.1% | 0.1823 | 0.2192 (+20.3%) |

Across the other values of w (all in `density.tsv`):

- **The random minimizer is flat.** Its repeat fraction is the same at every w.
- **Repeat-rich bacteria improve as w grows.**
  - *Streptomyces* goes from 7.6% repeat seeds at w = 5 to 1.8% at w = 20.
  - *Pseudomonas* goes from 4.5% to 1.4%.
  - A bigger window gives more chances to find a unique k-mer to pick.
- **chr21 stays at about 31% at every w.** Its repeats are longer than even the w = 20
  window, which spans 34 bases. Its extra density grows with w, from +11% at w = 5 to
  +29% at w = 20.
- ***Vibrio* is the exception.** Its repeat fraction drops slightly, but the mean count of
  the selected k-mers goes up (1.36 → 1.45 at w = 10). It has the most k-mers that
  occur 10+ times of any bacterium. Inside those highly repeated regions the frequency
  ordering changes its pick more often, so it makes more picks there, and each of those
  picks has a high count.

**What this shows**

1. **The random minimizer is blind to repeats.** Its share of repeat seeds is the same as
   the genome's share of repeated k-mer positions (columns 2 and 3). The hash doesn't know
   which k-mers are repeats, so it picks them at the rate they occur.
2. **In bacteria, the frequency ordering removes most repeat seeds.**
   - *Streptomyces* drops from 21.6% to 3.4%, *Pseudomonas* from 14.2% to 2.1%, and
     *Clostridium* and *Deinococcus* to about a third of the random minimizer's share.
   - Most of their repeated 15-mers are probably short repeats scattered between unique
     sequence (we haven't checked what they are). A window of w = 10 k-mers spans
     only 24 bases, but that's usually enough to find a unique k-mer to pick instead.
3. **It can't escape repeats longer than the window.**
   - Inside a repeat longer than w + k − 1 = 24 bases, every k-mer in the window is a
     repeat, and the least frequent one still matches several places.
   - That's probably why *E. coli*, *Mycoplasma* and *Vibrio* improve less: more of their
     repeated k-mers sit in long repeats, such as *E. coli*'s seven ~5 kb rRNA operons.
   - It's also why chr21 barely improves, from 34.3% to 31.1%. Human repeats such as Alu
     (~300 bp) and L1 (up to ~6 kb) are much longer than 24 bases. The mean count of
     the selected k-mers does drop, from 100 to 66, so the picks are still less
     ambiguous.
4. **The price is density.**
   - In bacteria the frequency ordering selects 0.3–4% more k-mers.
   - On chr21 it selects 20% more.
   - The more variable the counts, the more often the minimum changes from one window
     to the next, so more distinct k-mers get selected.
   - When comparing schemes at equal density, the frequency-based minimizer needs a
     slightly larger w than the random one. On chr21 that's about w = 12 for the density
     the random minimizer has at w = 10.

**Matching densities with the other schemes.** The random minimizer's density is about
2/(w+1). BPE's density on *E. coli* is 0.231 at 1,024 tokens, 0.196 at 4,096 and 0.169 at
16,384 (`results/bpe/density.tsv`). Those are close to w = 8, 10 and 12, which is why
those values of w are in the table.

These are whole-genome statistics. The next section shows how the seeds behave on
simulated reads.

### In the shared benchmark

`test_harness/benchmark.py` compares all four schemes on simulated 300 bp reads (see
the main README). It counts k-mers once in each unmutated reference
(`FreqMinimizer.fit`) and uses those counts for the reference and for every read.
With k = 15 and w = 10, here are the results from
`results/benchmark/<genome>/burden.tsv`, next to the random minimizer. *Burden* is the
share of the genome's bases that were mutated. *Conservation* is the share of the
reference's seeds in a read's span that the read also selects. *Ceiling* is the share
of those seeds that contain no mutation.

| Genomes | Burden | Conservation (frequency / random) | Ceiling | Correct (frequency / random) | Wrong (frequency / random) |
|---|---|---|---|---|---|
| 10 bacteria (mean) | 0% | 0.984 / 0.984 | 1.000 | 99.11% / 99.10% | 0.00% / 0.00% |
| 10 bacteria (mean) | 1% | 0.843 / 0.845 | 0.872 | 99.11% / 99.10% | 0.01% / 0.00% |
| 10 bacteria (mean) | 5% | 0.451 / 0.456 | 0.497 | 99.00% / 99.00% | 0.02% / 0.01% |
| 10 bacteria (mean) | 10% | 0.201 / 0.205 | 0.237 | 98.57% / 98.57% | 0.09% / 0.07% |
| chr21 | 0% | 0.982 / 0.984 | 1.000 | 95.37% / 95.32% | 0.00% / 0.00% |
| chr21 | 1% | 0.835 / 0.847 | 0.874 | 95.37% / 95.32% | 0.00% / 0.05% |
| chr21 | 5% | 0.425 / 0.454 | 0.496 | 92.93% / 92.98% | 0.94% / 0.68% |
| chr21 | 10% | 0.180 / 0.204 | 0.236 | 89.29% / 90.02% | 2.91% / 2.03% |

What this shows:

- **Fewer repeat seeds did not improve mapping.** In bacteria, correct and ambiguous
  reads are within 0.03 percentage points of the random minimizer's at every burden.
  The reads left ambiguous probably lie in repeats longer than any window, where no
  ordering finds a unique k-mer. The mapper also already skips seeds with more than
  1,000 hits in the reference.
- **Conservation is a little lower, most of all on chr21.** A mutation creates k-mers
  that aren't in the reference. They get count 1 (`UNSEEN_COUNT`), so in a repeat they
  outrank the repeated k-mer the reference selected, and the read's pick moves away
  from it. On chr21 at 10% burden this costs 0.024 against the random minimizer.
- **chr21 is not density-matched.** The frequency ordering raises density on chr21
  to 0.219 at w = 10, against a target of 0.182. The benchmark flags chr21 as
  unmatched at w = 6 to 12, so its chr21 rows are not a fair comparison. In bacteria,
  every w is within the 10% tolerance.

## Cost and limits

- **Memory:** the count table has one entry per distinct k-mer.
  - *E. coli* has 4.5 M distinct 15-mers and needs 0.8 GB.
  - chr21 has 29.7 M and needs about 6 GB.
  - A whole human genome wouldn't fit this way. Real tools store k-mers as 2-bit
    integers or only keep the frequent ones.
- **Speed:** counting and selecting on *E. coli* take 3 s and 4 s. On chr21 they take
  28 s and 40 s. Once the table exists, a 300 bp read takes well under a millisecond.
- **Density:** the guarantee of one pick per window holds, but density can be slightly
  higher than the random minimizer's 2/(w+1). Grouping k-mers by count makes
  neighbouring windows agree less often. See the results above.
- **Repeats still win sometimes.** If every k-mer in a window is a repeat, which can
  happen inside a long repeat, the least frequent one is picked, and it may still
  occur many times.
