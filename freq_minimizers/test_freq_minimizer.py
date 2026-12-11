"""Tests for freq_minimizers/freq_minimizer.py.

Usage (from the repo root)
    python3 freq_minimizers/test_freq_minimizer.py      prints "All N checks passed."
    python3 -m pytest freq_minimizers/test_freq_minimizer.py

What is checked
    * Worked examples where the answer can be worked out by hand: a repeated k-mer
      loses to a rare one; ties go to the hash, then to the leftmost k-mer.
    * Equal counts give exactly the same output as minimizers/minimizer.py.
    * The fast sliding-window code agrees with a brute-force version (every window
      scanned in full) on random sequences, with and without N, and with counts
      taken from another sequence.
    * Unseen k-mers are treated like k-mers that occur once.
    * Every window of w k-mers contains a selected k-mer (the minimizer guarantee).
"""

import os
import random
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))

from freq_minimizers import freq_minimizer as fm          # noqa: E402
from minimizers.minimizer import extract_minimizers       # noqa: E402

_checks = 0
_failures = []


def check(condition, message):
    global _checks
    _checks += 1
    if not condition:
        if "pytest" in sys.modules:
            raise AssertionError(message)
        _failures.append(message)


def random_dna(rng, n, n_rate=0.0):
    return "".join("N" if rng.random() < n_rate else rng.choice("ACGT")
                   for _ in range(n))


def brute_force(seq, k, w, counts):
    """Scans every window in full; same rules as the fast version."""
    def key(kmer):
        if not set(kmer) <= set("ACGT"):
            return None
        return (counts.get(kmer, fm.UNSEEN_COUNT), fm.kmer_hash(kmer))

    keys = [key(seq[i:i + k]) for i in range(len(seq) - k + 1)]
    selected, last = [], -1
    for start in range(len(keys) - w + 1):
        best = None
        for i in range(start, start + w):
            if keys[i] is not None and (best is None or keys[i] < keys[best]):
                best = i
        if best is not None and best != last:
            selected.append(best)
            last = best
    return [(i + 1, seq[i:i + k]) for i in selected]


def test_repeat_loses_to_rare():
    # k=3, w=3. "ACG" occurs 3 times in the genome, every other k-mer once.
    genome = "ACGACGTTACG"
    counts = fm.count_kmers(genome, 3)
    check(counts["ACG"] == 3, "ACG should occur 3 times")
    picks = fm.extract_freq_minimizers(genome, 3, 3, counts)
    check(all(kmer != "ACG" for _, kmer in picks),
          f"the repeated k-mer ACG should never win a window: {picks}")


def test_count_beats_hash():
    # Two k-mers with a known hash order: make the hash-smaller one frequent and
    # check that the other one wins.
    a, b = "AAAAA", "CCCCC"
    small, big = (a, b) if fm.kmer_hash(a) < fm.kmer_hash(b) else (b, a)
    seq = small + big          # k=5, w = all 6 k-mers -> exactly one minimizer
    counts = {kmer: 100 for kmer in (seq[i:i + 5] for i in range(6))}
    counts[small] = 50
    counts[big] = 2
    picks = fm.extract_freq_minimizers(seq, 5, 6, counts)
    check(picks == [(6, big)], f"rarer k-mer should win over smaller hash: {picks}")
    counts[big] = 50
    picks = fm.extract_freq_minimizers(seq, 5, 6, counts)
    check(picks == [(1, small)], f"equal counts should fall back to hash: {picks}")


def test_leftmost_tie():
    # ACGT occurs at positions 1 and 5 of one window of 5 k-mers. Give every other
    # k-mer a high count so ACGT is the minimum: the leftmost copy must be chosen.
    seq = "ACGTACGT"
    counts = {"CGTA": 9, "GTAC": 9, "TACG": 9, "ACGT": 2}
    picks = fm.extract_freq_minimizers(seq, 4, 5, counts)
    check(picks == [(1, "ACGT")], f"leftmost of equal k-mers should be chosen: {picks}")


def test_equal_counts_match_random_minimizer():
    rng = random.Random(1)
    for _ in range(200):
        n = rng.randint(1, 120)
        k = rng.randint(1, 8)
        w = rng.randint(1, 10)
        seq = random_dna(rng, n)
        if n - k + 1 <= 0:
            continue
        expected = extract_minimizers(seq, k, w)
        got = fm.extract_freq_minimizers(seq, k, w, {})
        check(got == expected,
              f"equal counts should match minimizer.py: {seq} k={k} w={w}")


def test_against_brute_force():
    rng = random.Random(2)
    for trial in range(500):
        n = rng.randint(0, 150)
        k = rng.randint(1, 7)
        w = rng.randint(1, 12)
        # small alphabet effect: short k on long seqs gives many repeats
        seq = random_dna(rng, n, n_rate=0.05 if trial % 3 == 0 else 0.0)
        source = seq if trial % 2 == 0 else random_dna(rng, rng.randint(0, 150))
        counts = fm.count_kmers(source, k)
        got = fm.extract_freq_minimizers(seq, k, w, counts)
        check(got == brute_force(seq, k, w, counts),
              f"fast != brute force: {seq} k={k} w={w}")


def test_every_window_covered():
    rng = random.Random(3)
    for _ in range(100):
        seq = random_dna(rng, rng.randint(20, 200))
        k, w = rng.randint(2, 6), rng.randint(1, 10)
        picks = {p - 1 for p, _ in fm.extract_freq_minimizers(seq, k, w)}
        n = len(seq) - k + 1
        for start in range(n - w + 1):
            check(any(i in picks for i in range(start, start + w)),
                  f"window at {start} has no selected k-mer: {seq} k={k} w={w}")


def test_unseen_counts_as_one():
    seq = "ACGTTGCA"
    counts = {"ACG": 1}
    keys = fm.kmer_keys(seq, 3, counts)
    check(keys[0] == (1 << 32) | fm.kmer_hash("ACG"), "seen k-mer key")
    check(keys[1] == (fm.UNSEEN_COUNT << 32) | fm.kmer_hash("CGT"),
          "unseen k-mer should get UNSEEN_COUNT")


def test_n_handling():
    check(fm.count_kmers("ACNGT", 2) == {"AC": 1, "GT": 1}, "k-mers with N not counted")
    check(fm.extract_freq_minimizers("NNNNNN", 3, 2) == [], "all-N selects nothing")
    picks = fm.extract_freq_minimizers("ACGNNNNNNTGA", 3, 2)
    check({kmer for _, kmer in picks} == {"ACG", "TGA"},
          f"only ACGT k-mers selected: {picks}")


def test_density():
    rng = random.Random(4)
    seq = random_dna(rng, 20000)
    for w in (5, 10, 20):
        d = fm.density(seq, 15, w)
        expected = 2 / (w + 1)
        check(abs(d - expected) < 0.15 * expected,
              f"density {d:.4f} far from 2/(w+1)={expected:.4f} for w={w}")


def test_errors():
    for k, w in ((0, 5), (5, 0)):
        try:
            fm.extract_freq_minimizers("ACGTACGT", k, w)
            check(False, f"k={k} w={w} should raise")
        except ValueError:
            check(True, "")


TESTS = [test_repeat_loses_to_rare, test_count_beats_hash, test_leftmost_tie,
         test_equal_counts_match_random_minimizer, test_against_brute_force,
         test_every_window_covered, test_unseen_counts_as_one, test_n_handling,
         test_density, test_errors]

if __name__ == "__main__":
    for test in TESTS:
        test()
    if _failures:
        for message in _failures[:20]:
            print("FAIL:", message)
        sys.exit(f"{len(_failures)} of {_checks} checks failed.")
    print(f"All {_checks} checks passed.")
