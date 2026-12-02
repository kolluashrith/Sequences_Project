import java.io.BufferedReader;
import java.io.FileReader;
import java.io.IOException;
import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.Deque;
import java.util.List;

public class MinimizerSampler {

    public static class Minimizer {
        public final int position;
        public final String kmer;

        public Minimizer(int position, String kmer) {
            this.position = position;
            this.kmer = kmer;
        }
    }

    /**
     * Reads a DNA sequence from a FASTA file, skipping '>' lines
     */
    public static String readFasta(String filePath) throws IOException {
        StringBuilder seq = new StringBuilder();
        try (BufferedReader br = new BufferedReader(new FileReader(filePath))) {
            String line;
            while ((line = br.readLine()) != null) {
                line = line.trim();
                if (!line.isEmpty() && !line.startsWith(">")) {
                    seq.append(line.toUpperCase());
                }
            }
        }
        return seq.toString();
    }

    /**
     * Extracts (w, k)-minimizers using pure lexicographical ordering in O(N) time
     */
    public static List<Minimizer> extractMinimizers(String sequence, int k, int w) {
        int n = sequence.length();
        int numKmers = n - k + 1;
        List<Minimizer> results = new ArrayList<>();

        if (numKmers <= 0 || w <= 0 || k <= 0) {
            throw new IllegalArgumentException("Invalid sequence length, k, or w.");
        }

        // 1. Extract all overlapping k-mers
        String[] kmers = new String[numKmers];
        for (int i = 0; i < numKmers; i++) {
            kmers[i] = sequence.substring(i, i + k);
        }

        // 2. Slide window of size w using a monotonic deque of k-mer indices
        Deque<Integer> deque = new ArrayDeque<>();
        int lastSelectedIdx = -1;

        for (int i = 0; i < numKmers; i++) {
            // Evict indices that have fallen off the left edge of the window
            while (!deque.isEmpty() && deque.peekFirst() < i - w + 1) {
                deque.pollFirst();
            }

            // Remove indices from the back that are lexicographically larger than kmers[i]
            // (Strict > 0 preserves leftmost index in case of ties)
            while (!deque.isEmpty() && kmers[deque.peekLast()].compareTo(kmers[i]) > 0) {
                deque.pollLast();
            }

            // Add current index to the back of the deque
            deque.offerLast(i);

            // Once we have seen at least w k-mers, record the window's minimum
            if (i >= w - 1) {
                int minIdx = deque.peekFirst();
                if (minIdx != lastSelectedIdx) {
                    results.add(new Minimizer(minIdx, kmers[minIdx]));
                    lastSelectedIdx = minIdx;
                }
            }
        }

        return results;
    }

    public static void main(String[] args) {
        if (args.length < 3) {
            System.err.println("Usage: java MinimizerSampler <fasta_file> <k> <w>");
            System.exit(1);
        }

        String fastaPath = args[0];
        int k = Integer.parseInt(args[1]);
        int w = Integer.parseInt(args[2]);

        try {
            String sequence = readFasta(fastaPath);
            List<Minimizer> minimizers = extractMinimizers(sequence, k, w);

            // Print each selected minimizer's starting index and sequence
            for (Minimizer m : minimizers) {
                System.out.println(m.position + "\t" + m.kmer);
            }

        } catch (IOException e) {
            System.err.println("Error reading FASTA file: " + e.getMessage());
        }
    }
}