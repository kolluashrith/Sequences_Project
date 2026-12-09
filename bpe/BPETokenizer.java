package bpe;

import java.io.BufferedOutputStream;
import java.io.BufferedReader;
import java.io.BufferedWriter;
import java.io.FileReader;
import java.io.FileWriter;
import java.io.IOException;
import java.io.PrintWriter;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.PriorityQueue;
import java.util.Set;

/**
 * Greedy BPE tokenizer for DNA.
 *
 * Train: start with A, C, G, T; repeatedly merge the most frequent adjacent pair
 *   (left to right, non-overlapping) until the vocab hits the target size or no
 *   pair occurs twice. Ties -> smaller (left id, right id), so it's deterministic.
 * 
 * Encode: apply merges in learned order; each token start = a selected position.
 * 
 * Non-ACGT chars (e.g. N) are hard breaks: never in a token, no token spans them.
 * 
 * Positions are 0-based, in original sequence coordinates.
 * 
 * Greedy => a smaller vocab V' uses the first V'-4 merges of V (see {@link #truncated(int)}).
 * 
 * Implmentation: linked list over positions, incremental pair counts, per-pair position
 *   lists, lazy max-heap. Each merge only touches where that pair occurs.
 */

public class BPETokenizer {
    public static final int NUM_BASES = 4;
    private static final String BASES = "ACGT";

    /** One token in an encoded sequence. */
    public static class Token {
        public final int position; // start, 0-based, original coordinates
        public final int length;
        public final String seq;
        public final int id;

        public Token(int position, int length, String seq, int id) {
            this.position = position;
            this.length = length;
            this.seq = seq;
            this.id = id;
        }
    }

    private final List<int[]> merges = new ArrayList<>(); // merge r creates id NUM_BASES + r
    private final List<String> vocab = new ArrayList<>();  // id -> token string

    public BPETokenizer() {
        for (int i = 0; i < NUM_BASES; i++) {
            vocab.add(String.valueOf(BASES.charAt(i)));
        }
    }

    public int vocabSize() {
        return vocab.size();
    }

    public int numMerges() {
        return merges.size();
    }

    public String tokenString(int id) {
        return vocab.get(id);
    }

    /** Returns a copy of the merges in learned order; each entry is {leftId, rightId}. */
    public List<int[]> getMerges() {
        List<int[]> copy = new ArrayList<>();
        for (int[] m : merges) {
            copy.add(m.clone());
        }
        return copy;
    }

    private int addMerge(int left, int right) {
        if (left < 0 || right < 0 || left >= vocab.size() || right >= vocab.size()) {
            throw new IllegalArgumentException("Merge refers to unknown token id: " + left + ", " + right);
        }
        merges.add(new int[] {left, right});
        vocab.add(vocab.get(left) + vocab.get(right));
        return vocab.size() - 1;
    }

    /** A tokenizer that uses only the first (vocabSize - 4) merges of this one. */
    public BPETokenizer truncated(int vocabSize) {
        if (vocabSize < NUM_BASES) {
            throw new IllegalArgumentException("Vocabulary size must be at least " + NUM_BASES);
        }
        BPETokenizer t = new BPETokenizer();
        int n = Math.min(vocabSize - NUM_BASES, merges.size());
        for (int r = 0; r < n; r++) {
            t.addMerge(merges.get(r)[0], merges.get(r)[1]);
        }
        return t;
    }

    // ------------------------------------------------------------------
    // Training and encoding
    // ------------------------------------------------------------------

    /**
     * Learns merges from {@code sequence} until the vocabulary has {@code targetVocabSize}
     * tokens (4 bases + merges), or until no adjacent pair occurs at least twice.
     */
    public static BPETokenizer train(String sequence, int targetVocabSize) {
        if (targetVocabSize < NUM_BASES) {
            throw new IllegalArgumentException("Vocabulary size must be at least " + NUM_BASES);
        }
        BPETokenizer tok = new BPETokenizer();
        SymbolList s = new SymbolList(sequence);
        PairIndex index = new PairIndex(true);
        index.indexAll(s);

        PriorityQueue<Candidate> heap = new PriorityQueue<>();
        for (Map.Entry<Long, int[]> e : index.counts.entrySet()) {
            if (e.getValue()[0] > 0) {
                heap.add(new Candidate(e.getValue()[0], e.getKey()));
            }
        }

        while (tok.vocabSize() < targetVocabSize) {
            Candidate best = null;
            while (!heap.isEmpty()) {
                Candidate c = heap.poll();
                if (index.count(c.key) == c.count) { // otherwise the entry is stale
                    best = c;
                    break;
                }
            }
            if (best == null || best.count < 2) {
                break;
            }
            int left = left(best.key);
            int right = right(best.key);
            int newId = tok.addMerge(left, right);

            index.touched.clear();
            applyMerge(s, left, right, newId, index);
            for (long key : index.touched) {
                int c = index.count(key);
                if (c > 0) {
                    heap.add(new Candidate(c, key));
                }
            }
        }
        return tok;
    }

    /** Tokenizes {@code sequence} by applying the learned merges in order. */
    public List<Token> encode(String sequence) {
        SymbolList s = new SymbolList(sequence);
        PairIndex index = new PairIndex(false);
        index.indexAll(s);
        for (int r = 0; r < merges.size(); r++) {
            int[] m = merges.get(r);
            applyMerge(s, m[0], m[1], NUM_BASES + r, index);
        }
        List<Token> tokens = new ArrayList<>();
        for (int i = 0; i < s.sym.length; i++) {
            int id = s.sym[i];
            if (id >= 0) {
                String str = vocab.get(id);
                tokens.add(new Token(i, str.length(), str, id));
            }
        }
        return tokens;
    }

    /** Tokens of at least {@code minLength} bases, e.g. to use as seeds for read mapping. */
    public static List<Token> filterByLength(List<Token> tokens, int minLength) {
        List<Token> out = new ArrayList<>();
        for (Token t : tokens) {
            if (t.length >= minLength) {
                out.add(t);
            }
        }
        return out;
    }

    /**
     * Token count and longest token length for several vocabulary sizes, in one pass.
     * The tokenization for vocabulary size v is the state after the first v - 4 merges,
     * so applying the merges once and recording the state at each size gives the same
     * result as {@code truncated(v).encode(sequence)} for every v, much faster.
     *
     * @param sizes vocabulary sizes, in increasing order
     * @return one {tokenCount, maxTokenLength} per size, or null for a size larger
     *         than this tokenizer's vocabulary
     */
    public long[][] sweep(String sequence, int[] sizes) {
        SymbolList s = new SymbolList(sequence);
        PairIndex index = new PairIndex(false);
        index.indexAll(s);
        long tokens = 0;
        int maxLen = 0;
        for (int id : s.sym) {
            if (id >= 0) {
                tokens++;
                maxLen = 1;
            }
        }
        long[][] out = new long[sizes.length][];
        int next = 0;
        for (int r = 0; next < sizes.length; r++) {
            // here the first r merges have been applied: vocabulary size NUM_BASES + r
            while (next < sizes.length && sizes[next] <= NUM_BASES + r) {
                out[next++] = new long[] {tokens, maxLen};
            }
            if (r == merges.size()) {
                break;
            }
            int[] m = merges.get(r);
            int merged = applyMerge(s, m[0], m[1], NUM_BASES + r, index);
            if (merged > 0) {
                tokens -= merged;
                maxLen = Math.max(maxLen, vocab.get(NUM_BASES + r).length());
            }
        }
        return out;
    }

    /**
     * Merges every current occurrence of (left, right), scanning left to right, so that
     * overlapping occurrences (e.g. AAA for A+A) are merged the same way a plain
     * left-to-right scan would merge them.
     */
    private static int applyMerge(SymbolList s, int left, int right, int newId, PairIndex index) {
        IntList positions = index.occurrences.remove(key(left, right));
        if (positions == null) {
            return 0;
        }
        int merged = 0;
        positions.sort();
        int[] sym = s.sym;
        int[] prev = s.prev;
        int[] next = s.next;
        for (int k = 0; k < positions.size; k++) {
            int i = positions.data[k];
            if (sym[i] != left) {
                continue; // stale: position was merged into something else
            }
            int j = next[i];
            if (j == -1 || sym[j] != right) {
                continue;
            }
            int p = prev[i];
            int n = next[j];

            if (p != -1) {
                index.change(key(sym[p], left), -1);
            }
            index.change(key(left, right), -1);
            if (n != -1) {
                index.change(key(right, sym[n]), -1);
            }

            sym[i] = newId;
            sym[j] = -1;
            next[i] = n;
            if (n != -1) {
                prev[n] = i;
            }

            if (p != -1) {
                index.add(key(sym[p], newId), p);
            }
            if (n != -1) {
                index.add(key(newId, sym[n]), i);
            }
            merged++;
        }
        return merged;
    }

    // ------------------------------------------------------------------
    // Internal data structures
    // ------------------------------------------------------------------

    private static long key(int left, int right) {
        return ((long) left << 32) | (right & 0xffffffffL);
    }

    private static int left(long key) {
        return (int) (key >>> 32);
    }

    private static int right(long key) {
        return (int) key;
    }

    private static int baseId(char c) {
        switch (c) {
            case 'A': case 'a': return 0;
            case 'C': case 'c': return 1;
            case 'G': case 'g': return 2;
            case 'T': case 't': return 3;
            default: return -1;
        }
    }

    /** Current tokens as a linked list over original positions; sym[i] = -1 means no token starts at i. */
    private static final class SymbolList {
        final int[] sym;
        final int[] prev;
        final int[] next;

        SymbolList(String seq) {
            int n = seq.length();
            sym = new int[n];
            prev = new int[n];
            next = new int[n];
            for (int i = 0; i < n; i++) {
                sym[i] = baseId(seq.charAt(i));
            }
            for (int i = 0; i < n; i++) {
                boolean linked = i + 1 < n && sym[i] >= 0 && sym[i + 1] >= 0;
                next[i] = linked ? i + 1 : -1;
                prev[i] = (i > 0 && sym[i] >= 0 && sym[i - 1] >= 0) ? i - 1 : -1;
            }
        }
    }

    /** Candidate positions for each pair and, during training, exact pair counts. */
    private static final class PairIndex {
        final Map<Long, IntList> occurrences = new HashMap<>();
        final Map<Long, int[]> counts;
        final Set<Long> touched = new HashSet<>();

        PairIndex(boolean trackCounts) {
            counts = trackCounts ? new HashMap<>() : null;
        }

        void indexAll(SymbolList s) {
            for (int i = 0; i < s.sym.length; i++) {
                if (s.sym[i] >= 0 && s.next[i] != -1) {
                    add(key(s.sym[i], s.sym[s.next[i]]), i);
                }
            }
        }

        void add(long key, int position) {
            occurrences.computeIfAbsent(key, k -> new IntList()).add(position);
            change(key, +1);
        }

        void change(long key, int delta) {
            if (counts == null) {
                return;
            }
            counts.computeIfAbsent(key, k -> new int[1])[0] += delta;
            touched.add(key);
        }

        int count(long key) {
            int[] c = counts.get(key);
            return c == null ? 0 : c[0];
        }
    }

    /** Heap entry: highest count first, ties broken by smaller (left, right). */
    private static final class Candidate implements Comparable<Candidate> {
        final int count;
        final long key;

        Candidate(int count, long key) {
            this.count = count;
            this.key = key;
        }

        @Override
        public int compareTo(Candidate o) {
            if (count != o.count) {
                return Integer.compare(o.count, count);
            }
            int c = Integer.compare(left(key), left(o.key));
            return c != 0 ? c : Integer.compare(right(key), right(o.key));
        }
    }

    /** Growable int array, to avoid boxing millions of positions. */
    private static final class IntList {
        int[] data = new int[4];
        int size;

        void add(int v) {
            if (size == data.length) {
                data = Arrays.copyOf(data, size * 2);
            }
            data[size++] = v;
        }

        void sort() {
            Arrays.sort(data, 0, size);
        }
    }

    // ------------------------------------------------------------------
    // Saving and loading merges
    // ------------------------------------------------------------------

    /**
     * Writes one merge per line, in learned order:
     * leftId, rightId, left token, right token, merged token (tab-separated).
     * Only the ids are used when loading; the strings are for reading by eye.
     */
    public void save(String path) throws IOException {
        try (PrintWriter out = new PrintWriter(new BufferedWriter(new FileWriter(path)))) {
            out.println("# DNA BPE merges; vocab_size=" + vocabSize() + "; base ids: A=0 C=1 G=2 T=3");
            out.println("#left_id\tright_id\tleft\tright\tmerged");
            for (int r = 0; r < merges.size(); r++) {
                int[] m = merges.get(r);
                out.println(m[0] + "\t" + m[1] + "\t" + vocab.get(m[0]) + "\t" + vocab.get(m[1])
                        + "\t" + vocab.get(NUM_BASES + r));
            }
        }
    }

    public static BPETokenizer load(String path) throws IOException {
        BPETokenizer t = new BPETokenizer();
        try (BufferedReader br = new BufferedReader(new FileReader(path))) {
            String line;
            while ((line = br.readLine()) != null) {
                line = line.trim();
                if (line.isEmpty() || line.startsWith("#")) {
                    continue;
                }
                String[] f = line.split("\t");
                t.addMerge(Integer.parseInt(f[0]), Integer.parseInt(f[1]));
            }
        }
        return t;
    }

    // ------------------------------------------------------------------
    // Command-line interface
    // ------------------------------------------------------------------

    /** Reads every record of a FASTA file into one uppercase string, skipping '>' lines. */
    public static String readFasta(String filePath) throws IOException {
        StringBuilder seq = new StringBuilder();
        try (BufferedReader br = new BufferedReader(new FileReader(filePath))) {
            String line;
            boolean first = true;
            while ((line = br.readLine()) != null) {
                line = line.trim();
                if (line.startsWith(">")) {
                    // separate records with N so no token spans two contigs
                    if (!first) {
                        seq.append('N');
                    }
                    first = false;
                } else if (!line.isEmpty()) {
                    seq.append(line.toUpperCase());
                }
            }
        }
        return seq.toString();
    }

    private static long countBases(String seq) {
        long n = 0;
        for (int i = 0; i < seq.length(); i++) {
            if (baseId(seq.charAt(i)) >= 0) {
                n++;
            }
        }
        return n;
    }

    private static void usage() {
        System.err.println("Usage:");
        System.err.println("  java -cp build bpe.BPETokenizer train  <train.fasta> <vocabSize> <merges.tsv> [maxTrainBases]");
        System.err.println("  java -cp build bpe.BPETokenizer encode <merges.tsv> <input.fasta> [vocabSize]");
        System.err.println("  java -cp build bpe.BPETokenizer sweep  <merges.tsv> <input.fasta> <v1,v2,...>");
        System.exit(1);
    }

    public static void main(String[] args) throws IOException {
        if (args.length < 1) {
            usage();
        }
        switch (args[0]) {
            case "train": {
                if (args.length < 4) usage();
                String seq = readFasta(args[1]);
                int vocabSize = Integer.parseInt(args[2]);
                if (args.length >= 5) {
                    int max = Integer.parseInt(args[4]);
                    if (seq.length() > max) {
                        seq = seq.substring(0, max);
                    }
                }
                long t0 = System.nanoTime();
                BPETokenizer tok = train(seq, vocabSize);
                double secs = (System.nanoTime() - t0) / 1e9;
                tok.save(args[3]);
                System.err.printf("Trained on %d bases: %d merges, vocab size %d, %.1f s -> %s%n",
                        countBases(seq), tok.numMerges(), tok.vocabSize(), secs, args[3]);
                if (tok.vocabSize() < vocabSize) {
                    System.err.println("Stopped early: no remaining pair occurs at least twice.");
                }
                break;
            }
            case "encode": {
                if (args.length < 3) usage();
                BPETokenizer tok = load(args[1]);
                if (args.length >= 4) {
                    tok = tok.truncated(Integer.parseInt(args[3]));
                }
                List<Token> tokens = tok.encode(readFasta(args[2]));
                // Same layout as the minimizer output (position, then sequence), plus length.
                PrintWriter out = new PrintWriter(new BufferedOutputStream(System.out, 1 << 16));
                out.println("position\tlength\ttoken");
                for (Token t : tokens) {
                    out.println(t.position + "\t" + t.length + "\t" + t.seq);
                }
                out.flush();
                break;
            }
            case "sweep": {
                if (args.length < 4) usage();
                BPETokenizer full = load(args[1]);
                String seq = readFasta(args[2]);
                long bases = countBases(seq);
                List<Integer> sizes = new ArrayList<>();
                for (String v : args[3].split(",")) {
                    sizes.add(Integer.parseInt(v.trim()));
                }
                Collections.sort(sizes);
                int[] sizeArr = new int[sizes.size()];
                for (int i = 0; i < sizeArr.length; i++) {
                    sizeArr[i] = sizes.get(i);
                }
                long[][] stats = full.sweep(seq, sizeArr);
                System.out.println("vocab_size\ttokens\tbases\tdensity\tmean_token_len\tmax_token_len");
                for (int i = 0; i < sizeArr.length; i++) {
                    if (stats[i] == null) {
                        System.err.println("Skipping vocab size " + sizeArr[i] + ": merges file only has "
                                + full.vocabSize());
                        continue;
                    }
                    long tokens = stats[i][0];
                    System.out.printf("%d\t%d\t%d\t%.6f\t%.3f\t%d%n", sizeArr[i], tokens, bases,
                            (double) tokens / bases, (double) bases / tokens, stats[i][1]);
                }
                break;
            }
            default:
                usage();
        }
    }
}

