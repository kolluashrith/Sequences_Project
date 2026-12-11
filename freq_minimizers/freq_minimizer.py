"""Frequency-based (w, k)-minimizers for DNA.

Description
    A (w, k)-minimizer scheme slides a window of w consecutive k-mers along a
    sequence and selects the "smallest" k-mer in every window. Only the ordering
    used to decide "smallest" changes between minimizer schemes:

      * random minimizer (minimizers/minimizer.py): order by a hash of the
        k-mer (zlib.crc32), which behaves like a random order.
      * frequency-based minimizer (this file): order by how often the k-mer
        occurs in a reference genome, rarest first. Ties (for example all the
        k-mers that occur once) are broken by the same crc32 hash, so among
        equally frequent k-mers this scheme behaves like the random one.

    Rare k-mers are preferred because they make better seeds: a k-mer that
    occurs once in the genome points to one place, while a k-mer that occurs
    500 times (a repeat) matches 500 places.

    The counts are the "training": one pass over the reference that counts every
    k-mer. They can come from the sequence itself (the default), or from another
    genome for a cross-species test (like the BPE cross-species experiment).

Conventions (the same as minimizers/minimizer.py, so the outputs can be compared)
    * Positions are 1-based: position p means seq[p-1 : p-1+k].
    * read_fasta() joins all records of a file into one sequence with no
      separator and uppercases it (same as Mischa's read_fasta).
    * Ties in the order go to the leftmost k-mer of the window.
    * A k-mer that is selected by several consecutive windows is reported once.
    * K-mers are not canonical (a k-mer and its reverse complement are counted
      separately), the same as the other schemes.

    Differences from minimizers/minimizer.py:
    * K-mers containing a character other than A, C, G, T (e.g. N) are never
      counted or selected. A window made only of such k-mers selects nothing.
      This matters only for chr21, whose N runs would otherwise give "NNN..."
      minimizers. The harness reads contain no N.
    * A k-mer that does not occur in the counts (for example a k-mer containing
      a mutation, or one from another species) is given count 1, the same as a
      k-mer that occurs once. See UNSEEN_COUNT below for why.

    With counts that are all equal (e.g. counts={}), this module selects exactly
    the same positions as minimizers/minimizer.py (on sequences without N).

Usage (run from the repo root)
    from freq_minimizers.freq_minimizer import (
        read_fasta, count_kmers, extract_freq_minimizers)

    genome = read_fasta("genomes/bacteria/ecoli.fna")
    counts = count_kmers(genome, 15)            # "training": ~3 s for E. coli

    # minimizers of the genome itself
    seeds = extract_freq_minimizers(genome, 15, 10, counts)
    # -> [(position, kmer), ...] with 1-based positions

    # minimizers of a read, ordered by the reference's counts
    read_seeds = extract_freq_minimizers(read_seq, 15, 10, counts)

    # cross-species: E. coli counts applied to Salmonella
    other = read_fasta("genomes/bacteria/salmonella.fna")
    cross = extract_freq_minimizers(other, 15, 10, counts)

    # if counts is omitted, the k-mers of the sequence itself are counted
    seeds = extract_freq_minimizers(genome, 15, 10)

Functions you can use
    read_fasta(path)                         -> str
    count_kmers(seq, k)                      -> Counter {kmer: count}
    kmer_hash(kmer)                          -> int, crc32 tie-breaker
    kmer_keys(seq, k, counts)                -> list of order keys, one per k-mer
                                                (None for k-mers with N)
    select_minimum_indices(keys, w)          -> 0-based indices of the selected k-mers
    extract_freq_minimizers(seq, k, w, counts=None)
                                             -> [(1-based position, kmer), ...]
    density(seq, k, w, counts=None)          -> selected k-mers / k-mers

Command line
    python3 freq_minimizers/freq_minimizer.py <fasta> <k> <w> [counts_fasta]

    Prints "position<TAB>kmer" for each selected k-mer (1-based positions), the
    same format as minimizers/minimizer.py. With counts_fasta, the k-mers are
    counted in that file instead of in <fasta> (cross-species).

    Example:
        python3 freq_minimizers/freq_minimizer.py genomes/bacteria/ecoli.fna 15 10

Cost (measured, k=15, w=10)
    Counting needs one dictionary entry per distinct k-mer.
      E. coli (4.6 Mb, 4.5 M distinct k-mers): count 3 s, select 4 s, 0.8 GB peak
      chr21  (46.7 Mb, 29.7 M distinct k-mers): count 28 s, select 40 s, about 6 GB peak
    A 300 bp read takes well under a millisecond once the counts exist.
"""

import sys
import zlib
from collections import Counter, deque

# Count given to k-mers that do not occur in the counts. Using 1 (the same as a
# k-mer that occurs once) rather than 0 matters for reads with mutations: a
# mutation creates up to k new k-mers that do not occur in the reference. With
# count 0 they would beat every real k-mer around them and "steal" the
# selection from correct, matchable k-mers in up to w windows. With count 1 they
# compete fairly (by hash) with the reference's unique k-mers, as they would in
# a random minimizer.
UNSEEN_COUNT = 1

_ACGT = frozenset("ACGT")


def read_fasta(path):
    """Reads a DNA sequence from a FASTA file (records joined, uppercased)."""
    seq = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line and not line.startswith(">"):
                seq.append(line.upper())
    return "".join(seq)


def kmer_hash(kmer):
    """Pseudo-random tie-breaker; the same function as in minimizers/minimizer.py."""
    return zlib.crc32(kmer.encode())


def _is_acgt(kmer):
    return _ACGT.issuperset(kmer)


def count_kmers(seq, k):
    """Counts every k-mer of seq made only of A, C, G and T.

    This is the training step: one pass over the reference genome.
    Returns a Counter {kmer: number of occurrences}.
    """
    if k <= 0:
        raise ValueError("k must be positive")
    counts = Counter(seq[i:i + k] for i in range(len(seq) - k + 1))
    for kmer in [km for km in counts if not _is_acgt(km)]:
        del counts[kmer]
    return counts


def kmer_keys(seq, k, counts):
    """Returns the order key of every k-mer of seq (index i = k-mer at seq[i:i+k]).

    key = count * 2**32 + crc32(kmer), so k-mers are compared first by count
    (rarest first) and then by hash. K-mers containing non-ACGT characters get
    None and are never selected.
    """
    keys = []
    get = counts.get
    for i in range(len(seq) - k + 1):
        kmer = seq[i:i + k]
        c = get(kmer)
        if c is None:
            if not _is_acgt(kmer):
                keys.append(None)
                continue
            c = UNSEEN_COUNT
        keys.append((c << 32) | zlib.crc32(kmer.encode()))
    return keys


def select_minimum_indices(keys, w):
    """Sliding-window minimum: for every window of w consecutive keys, the index of
    the smallest key (leftmost on ties). Consecutive duplicates are reported once.
    None keys are never selected. Runs in O(len(keys)) with a monotonic deque.
    """
    if w <= 0:
        raise ValueError("w must be positive")
    window = deque()          # indices with increasing keys, front = window minimum
    selected = []
    last = -1
    for i, key in enumerate(keys):
        while window and window[0] <= i - w:
            window.popleft()
        if key is not None:
            while window and keys[window[-1]] > key:
                window.pop()
            window.append(i)
        if i >= w - 1 and window and window[0] != last:
            last = window[0]
            selected.append(last)
    return selected


def extract_freq_minimizers(seq, k, w, counts=None):
    """Returns (1-based position, kmer) for each frequency-based (w, k)-minimizer.

    counts: {kmer: count} from count_kmers() on the reference genome. If None,
    the k-mers of seq itself are counted.
    """
    if k <= 0 or w <= 0:
        raise ValueError("k and w must be positive")
    if counts is None:
        counts = count_kmers(seq, k)
    keys = kmer_keys(seq, k, counts)
    return [(i + 1, seq[i:i + k]) for i in select_minimum_indices(keys, w)]


def density(seq, k, w, counts=None):
    """Fraction of the sequence's ACGT k-mers that are selected."""
    if counts is None:
        counts = count_kmers(seq, k)
    keys = kmer_keys(seq, k, counts)
    valid = sum(key is not None for key in keys)
    return len(select_minimum_indices(keys, w)) / valid if valid else 0.0


def main(argv):
    if len(argv) not in (4, 5):
        sys.exit("Usage: python3 freq_minimizers/freq_minimizer.py "
                 "<fasta> <k> <w> [counts_fasta]")
    seq = read_fasta(argv[1])
    k, w = int(argv[2]), int(argv[3])
    reference = read_fasta(argv[4]) if len(argv) == 5 else seq
    counts = count_kmers(reference, k)
    out = sys.stdout
    for pos, kmer in extract_freq_minimizers(seq, k, w, counts):
        out.write(f"{pos}\t{kmer}\n")


if __name__ == "__main__":
    main(sys.argv)