import sys
import zlib


def read_fasta(path):
    """Reads a DNA sequence from a FASTA file"""
    seq = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line and not line.startswith(">"):
                seq.append(line.upper())
    return "".join(seq)


def smer_hash(smer):
    """Fixed pseudo-random value for an s-mer which is used to approximate a random ordering"""
    return zlib.crc32(smer.encode())


def closed_syncmers(seq, k, s):
    """Returns (position, kmer) for each closed syncmer, with 1-based positions
    A k-mer is a closed syncmer if its smallest s-mer (by hash) is at its start or end
    """
    result = []
    for i in range(len(seq) - k + 1):
        kmer = seq[i:i + k]
        hashes = [smer_hash(kmer[j:j + s]) for j in range(k - s + 1)]
        smallest = min(hashes)
        if hashes[0] == smallest or hashes[-1] == smallest:
            result.append((i + 1, kmer))
    return result


if __name__ == "__main__":
    if len(sys.argv) < 4:
        sys.exit("Usage: python3 closed_syncmer.py <fasta_file> <k> <s>")
    sequence = read_fasta(sys.argv[1])
    for pos, kmer in closed_syncmers(sequence, int(sys.argv[2]), int(sys.argv[3])):
        print(f"{pos}\t{kmer}")
