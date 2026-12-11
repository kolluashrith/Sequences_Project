import sys
import zlib
from collections import deque


def read_fasta(path):
    """Reads a DNA sequence from a FASTA file"""
    seq = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line and not line.startswith(">"):
                seq.append(line.upper())
    return "".join(seq)


def kmer_hash(kmer):
    """Fixed pseudo-random value for a k-mer which is used to approximate a random ordering"""
    return zlib.crc32(kmer.encode())


def extract_minimizers(seq, k, w):
    """Returns (position, kmer) for each (w, k)-minimizer, with 1-based positions.
    The minimum of each window of w consecutive k-mers is taken by hash. Ties go to
    the leftmost k-mer.
    """
    num_kmers = len(seq) - k + 1
    if num_kmers <= 0 or w <= 0 or k <= 0:
        raise ValueError("Invalid sequence length, k, or w")

    # 1. Hash all overlapping k-mers
    hashes = [kmer_hash(seq[i:i + k]) for i in range(num_kmers)]

    # 2. Slide a window of w k-mers using a monotonic deque of k-mer indices
    window = deque()
    last_selected = -1
    result = []

    for i in range(num_kmers):
        # Evict indices that have fallen off the left edge of the window
        while window and window[0] < i - w + 1:
            window.popleft()

        # Remove indices from the back with a larger hash than the current k-mer
        while window and hashes[window[-1]] > hashes[i]:
            window.pop()

        window.append(i)

        # Once we have seen at least w k-mers, record the window's minimum
        if i >= w - 1:
            min_idx = window[0]
            if min_idx != last_selected:
                result.append((min_idx + 1, seq[min_idx:min_idx + k]))
                last_selected = min_idx

    return result


if __name__ == "__main__":
    if len(sys.argv) < 4:
        sys.exit("Usage: python3 minimizer.py <fasta_file> <k> <w>")
    sequence = read_fasta(sys.argv[1])
    for pos, kmer in extract_minimizers(sequence, int(sys.argv[2]), int(sys.argv[3])):
        print(f"{pos}\t{kmer}")
