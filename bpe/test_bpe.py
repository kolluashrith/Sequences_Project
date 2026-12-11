"""Checks for bpe/bpe_tokenizer.py.

The main check compares the tokenizer with a slow, obviously correct version
(recount every pair from scratch before each merge, then rescan the whole sequence)
on hundreds of random sequences. Other checks cover a hand-worked example,
overlapping pairs, N handling, reconstruction, smaller vocabularies, the one-pass
sweep, and saving/loading.

Usage, from the repo root (no extra packages needed):
  python3 bpe/test_bpe.py

It prints "All N checks passed." or lists each failure and exits with status 1.
The file also works with pytest (python3 -m pytest bpe/test_bpe.py), if installed.
"""

import os
import random
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from bpe.bpe_tokenizer import BPETokenizer  # noqa: E402

_failures = []
_checks = [0]


def check(ok, message):
    _checks[0] += 1
    if not ok:
        if "pytest" in sys.modules:
            raise AssertionError(message)  # let pytest report it as a failed test
        _failures.append(message)
        print("FAIL:", message)


# ------------------------------------------------------- brute-force reference

def _segments(seq):
    """Splits at non-ACGT characters; each element is [position, token id]."""
    segs, cur = [], []
    for i, c in enumerate(seq.upper()):
        idx = "ACGT".find(c)
        if idx < 0:
            if cur:
                segs.append(cur)
            cur = []
        else:
            cur.append((i, idx))
    if cur:
        segs.append(cur)
    return segs


def _naive_apply(segs, a, b, new):
    for s, seg in enumerate(segs):
        out, i = [], 0
        while i < len(seg):
            if i + 1 < len(seg) and seg[i][1] == a and seg[i + 1][1] == b:
                out.append((seg[i][0], new))
                i += 2
            else:
                out.append(seg[i])
                i += 1
        segs[s] = out


def naive_train(seq, vocab_size):
    segs = _segments(seq)
    merges, new = [], 4
    while new < vocab_size:
        counts = {}
        for seg in segs:
            for x, y in zip(seg, seg[1:]):
                counts[(x[1], y[1])] = counts.get((x[1], y[1]), 0) + 1
        if not counts:
            break
        # most frequent; ties -> smallest (left, right)
        (a, b), c = min(counts.items(), key=lambda kv: (-kv[1], kv[0]))
        if c < 2:
            break
        merges.append((a, b))
        _naive_apply(segs, a, b, new)
        new += 1
    return merges


def naive_encode(merges, seq):
    """[(position, token id)] in order."""
    segs = _segments(seq)
    for r, (a, b) in enumerate(merges):
        _naive_apply(segs, a, b, 4 + r)
    return [t for seg in segs for t in seg]


# ------------------------------------------------------------------ helpers

def joined(tokens):
    return " ".join(t.seq for t in tokens)


def random_dna(rng, length):
    """Random DNA with planted repeats and occasional N, so merges actually happen."""
    alphabet = rng.choice(["ACGT", "ACGT", "AC", "A"])
    out = []
    while len(out) < length:
        r = rng.randrange(10)
        if r < 2 and len(out) > 4:
            start = rng.randrange(len(out) - 3)
            n = 2 + rng.randrange(min(8, len(out) - start - 1))
            out.extend(out[start:start + n])  # copy an earlier stretch (a repeat)
        elif r == 2 and rng.randrange(5) == 0:
            out.append("N")
        else:
            out.append(rng.choice(alphabet))
    return "".join(out[:length])


# -------------------------------------------------------------------- tests

def test_worked_example():
    """AACGAACGAACT:
    1. AA and AC tie at 3; AA = (0,0) has the smaller ids -> merge A+A.
    2. AA+C occurs 3 times -> merge to AAC (id 5).
    3. AAC+G and G+AAC tie at 2; (G=2, AAC=5) is smaller than (5, 2) -> merge G+AAC."""
    tok = BPETokenizer.train("AACGAACGAACT", 7)
    check(tok.vocab_size == 7, f"worked example: vocab size {tok.vocab_size}")
    check([tok.token_string(i) for i in (4, 5, 6)] == ["AA", "AAC", "GAAC"],
          f"worked example: merges {[tok.token_string(i) for i in range(4, tok.vocab_size)]}")
    check(joined(tok.encode("AACGAACGAACT")) == "AAC GAAC GAAC T",
          "worked example: training sequence -> " + joined(tok.encode("AACGAACGAACT")))
    enc = tok.encode("AACGTAAC")
    check(joined(enc) == "AAC G T AAC", "worked example: new sequence -> " + joined(enc))
    check([t.position for t in enc] == [1, 4, 5, 6], "worked example: boundaries should be 1, 4, 5, 6")
    check(tok.select("AACGTAAC") == [1, 4, 5, 6], "worked example: select (1-based)")


def test_overlaps():
    """AAAAA with A+A must give AA AA A (left to right)."""
    tok = BPETokenizer.train("AAAAA", 5)
    check(tok.token_string(4) == "AA", "overlap: first merge is " + tok.token_string(4))
    check(joined(tok.encode("AAAAA")) == "AA AA A", "overlap: AAAAA -> " + joined(tok.encode("AAAAA")))


def test_n_and_case():
    """N breaks tokens, positions stay in input coordinates, lowercase is accepted."""
    tok = BPETokenizer.train("ACACACAC", 6)
    enc = tok.encode("acacNNacac")   # 1-based: bases 1-4, N at 5-6, bases 7-10
    for t in enc:
        check(not 5 <= t.position <= 6, f"N handling: token starts at an N position {t.position}")
        check(t.position >= 7 or t.position + t.length - 1 <= 4, "N handling: token spans the N run")
    check(sum(t.length for t in enc) == 8, "N handling: tokens should cover the 8 bases")
    check(tok.encode("") == [] and tok.encode("NNN") == [], "empty and all-N input give no tokens")


def test_against_brute_force():
    rng = random.Random(12345)
    for trial in range(500):
        train_seq = random_dna(rng, 1 + rng.randrange(300))
        other_seq = random_dna(rng, 1 + rng.randrange(300))
        vocab = 4 + rng.randrange(40)
        fast = BPETokenizer.train(train_seq, vocab)
        naive = naive_train(train_seq, vocab)
        check(fast.merges == naive,
              f"random trial {trial}: merges differ (train={train_seq}, vocab={vocab})")
        for seq in (train_seq, other_seq):
            got = [(t.position - 1, t.id) for t in fast.encode(seq)]  # naive is 0-based
            check(got == naive_encode(naive, seq),
                  f"random trial {trial}: encoding differs (seq={seq})")


def test_reconstruction():
    """Tokens are contiguous and spell out the input exactly (ignoring non-ACGT)."""
    rng = random.Random(99)
    for trial in range(200):
        seq = random_dna(rng, 1 + rng.randrange(500))
        tok = BPETokenizer.train(random_dna(rng, 300), 4 + rng.randrange(60))
        tokens = tok.encode(seq)
        check(all(seq[t.position - 1:t.position - 1 + t.length] == t.seq for t in tokens),
              f"reconstruction trial {trial}: a token does not match the sequence")
        check("".join(t.seq for t in tokens) == "".join(c for c in seq if c in "ACGT"),
              f"reconstruction trial {trial}: tokens do not spell out the input")


def test_truncation():
    """Training to a smaller vocabulary gives a prefix of the larger run's merges."""
    rng = random.Random(7)
    for trial in range(50):
        seq = random_dna(rng, 400)
        big = BPETokenizer.train(seq, 60)
        small = 4 + rng.randrange(56)
        check(big.truncated(small).merges == BPETokenizer.train(seq, small).merges,
              f"truncation trial {trial}: truncated({small}) != train({small})")


def test_sweep():
    """The one-pass sweep matches encoding separately at each vocabulary size."""
    rng = random.Random(11)
    for trial in range(100):
        tok = BPETokenizer.train(random_dna(rng, 400), 4 + rng.randrange(60))
        seq = random_dna(rng, 1 + rng.randrange(400))
        sizes = [4, 5, 8, 16, 32, 64, 80]
        stats = tok.sweep(seq, sizes)
        for v in sizes:
            if v > tok.vocab_size:
                check(v not in stats, f"sweep trial {trial}: size {v} beyond vocabulary should be absent")
                continue
            tokens = tok.truncated(v).encode(seq)
            want = (len(tokens), max((t.length for t in tokens), default=0))
            check(stats.get(v) == want,
                  f"sweep trial {trial}: size {v} gives {stats.get(v)}, encode gives {want}")


def test_seeds():
    tok = BPETokenizer.train("ACGTACGTACGTTTTT", 10)
    seq = "ACGTACGTTTTTA"
    check(tok.seeds(seq, 3) == [t for t in tok.encode(seq) if t.length >= 3], "seeds filter by length")


def test_save_load():
    rng = random.Random(3)
    seq = random_dna(rng, 1000)
    tok = BPETokenizer.train(seq, 50)
    with tempfile.TemporaryDirectory() as d:
        path = os.path.join(d, "merges.tsv")
        tok.save(path)
        loaded = BPETokenizer.load(path)
    check(loaded.merges == tok.merges, "save/load: merges differ")
    check(joined(loaded.encode(seq)) == joined(tok.encode(seq)), "save/load: encodings differ")


def main():
    for name, fn in list(globals().items()):
        if name.startswith("test_") and callable(fn):
            fn()
    if _failures:
        print(f"{len(_failures)} of {_checks[0]} checks FAILED.")
        sys.exit(1)
    print(f"All {_checks[0]} checks passed.")


if __name__ == "__main__":
    main()
