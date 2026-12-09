package bpe;

import java.io.File;
import java.io.IOException;
import java.util.ArrayList;
import java.util.List;
import java.util.Random;

/**
 * Checks for BPETokenizer. No test framework needed:
 *
 *   javac -d build bpe/*.java && java -cp build bpe.BPETest   (from the repo root)
 *
 * The main check compares the fast tokenizer with a slow, obviously-correct version
 * (recount every pair from scratch before each merge, then rescan the whole sequence)
 * on hundreds of random sequences.
 */
public class BPETest {

    private static int failures = 0;
    private static int checks = 0;

    private static void check(boolean ok, String message) {
        checks++;
        if (!ok) {
            failures++;
            System.out.println("FAIL: " + message);
        }
    }

    // ------------------------------------------------------------------
    // Brute-force reference implementation
    // ------------------------------------------------------------------

    private static int baseId(char c) {
        return "ACGT".indexOf(Character.toUpperCase(c));
    }

    /** Splits the sequence at non-ACGT characters; each element is {position, tokenId}. */
    private static List<List<int[]>> segments(String seq) {
        List<List<int[]>> segs = new ArrayList<>();
        List<int[]> cur = new ArrayList<>();
        for (int i = 0; i < seq.length(); i++) {
            int id = baseId(seq.charAt(i));
            if (id < 0) {
                if (!cur.isEmpty()) segs.add(cur);
                cur = new ArrayList<>();
            } else {
                cur.add(new int[] {i, id});
            }
        }
        if (!cur.isEmpty()) segs.add(cur);
        return segs;
    }

    /** Merges every non-overlapping occurrence of (a, b), scanning left to right. */
    private static void naiveApply(List<List<int[]>> segs, int a, int b, int newId) {
        for (int s = 0; s < segs.size(); s++) {
            List<int[]> seg = segs.get(s);
            List<int[]> out = new ArrayList<>();
            int i = 0;
            while (i < seg.size()) {
                if (i + 1 < seg.size() && seg.get(i)[1] == a && seg.get(i + 1)[1] == b) {
                    out.add(new int[] {seg.get(i)[0], newId});
                    i += 2;
                } else {
                    out.add(seg.get(i));
                    i++;
                }
            }
            segs.set(s, out);
        }
    }

    static List<int[]> naiveTrain(String seq, int targetVocab) {
        List<List<int[]>> segs = segments(seq);
        List<int[]> merges = new ArrayList<>();
        int nextId = 4;
        while (nextId < targetVocab) {
            // count all adjacent pairs from scratch
            java.util.Map<Long, Integer> counts = new java.util.HashMap<>();
            for (List<int[]> seg : segs) {
                for (int i = 0; i + 1 < seg.size(); i++) {
                    long k = ((long) seg.get(i)[1] << 32) | seg.get(i + 1)[1];
                    counts.merge(k, 1, Integer::sum);
                }
            }
            int bestA = -1, bestB = -1, bestCount = 0;
            for (java.util.Map.Entry<Long, Integer> e : counts.entrySet()) {
                int a = (int) (e.getKey() >>> 32), b = (int) (long) e.getKey();
                int c = e.getValue();
                if (c > bestCount || (c == bestCount && (a < bestA || (a == bestA && b < bestB)))) {
                    bestA = a; bestB = b; bestCount = c;
                }
            }
            if (bestCount < 2) break;
            merges.add(new int[] {bestA, bestB});
            naiveApply(segs, bestA, bestB, nextId);
            nextId++;
        }
        return merges;
    }

    /** Returns {position, tokenId} for each token, in order. */
    static List<int[]> naiveEncode(List<int[]> merges, String seq) {
        List<List<int[]>> segs = segments(seq);
        for (int r = 0; r < merges.size(); r++) {
            naiveApply(segs, merges.get(r)[0], merges.get(r)[1], 4 + r);
        }
        List<int[]> out = new ArrayList<>();
        for (List<int[]> seg : segs) out.addAll(seg);
        return out;
    }

    // ------------------------------------------------------------------
    // Helpers
    // ------------------------------------------------------------------

    private static boolean sameMerges(List<int[]> x, List<int[]> y) {
        if (x.size() != y.size()) return false;
        for (int i = 0; i < x.size(); i++) {
            if (x.get(i)[0] != y.get(i)[0] || x.get(i)[1] != y.get(i)[1]) return false;
        }
        return true;
    }

    private static boolean sameTokens(List<BPETokenizer.Token> fast, List<int[]> naive) {
        if (fast.size() != naive.size()) return false;
        for (int i = 0; i < fast.size(); i++) {
            if (fast.get(i).position != naive.get(i)[0] || fast.get(i).id != naive.get(i)[1]) return false;
        }
        return true;
    }

    private static String joined(List<BPETokenizer.Token> tokens) {
        StringBuilder sb = new StringBuilder();
        for (BPETokenizer.Token t : tokens) {
            if (sb.length() > 0) sb.append(' ');
            sb.append(t.seq);
        }
        return sb.toString();
    }

    /** Random DNA with planted repeats and occasional N, so merges actually happen. */
    private static String randomDna(Random rng, int length) {
        String alphabet = rng.nextBoolean() ? "ACGT" : (rng.nextBoolean() ? "AC" : "A");
        StringBuilder sb = new StringBuilder();
        while (sb.length() < length) {
            int r = rng.nextInt(10);
            if (r < 2 && sb.length() > 4) {
                int start = rng.nextInt(sb.length() - 3);
                int len = 2 + rng.nextInt(Math.min(8, sb.length() - start - 1));
                sb.append(sb, start, start + len); // copy an earlier stretch (a repeat)
            } else if (r == 2 && rng.nextInt(5) == 0) {
                sb.append('N');
            } else {
                sb.append(alphabet.charAt(rng.nextInt(alphabet.length())));
            }
        }
        sb.setLength(length);
        return sb.toString();
    }

    // ------------------------------------------------------------------
    // Tests
    // ------------------------------------------------------------------

    /**
     * Worked example: AACGAACGAACT.
     *   1. AA and AC tie at 3; AA = (0,0) has the smaller ids -> merge A+A.
     *   2. AA+C occurs 3 times -> merge to AAC (id 5).
     *   3. AAC+G and G+AAC tie at 2; (G=2, AAC=5) is smaller than (5, 2) -> merge G+AAC.
     */
    private static void testWorkedExample() {
        BPETokenizer tok = BPETokenizer.train("AACGAACGAACT", 7);
        check(tok.vocabSize() == 7, "worked example: vocab size " + tok.vocabSize());
        check(tok.tokenString(4).equals("AA"), "worked example: merge 1 is " + tok.tokenString(4));
        check(tok.tokenString(5).equals("AAC"), "worked example: merge 2 is " + tok.tokenString(5));
        check(tok.tokenString(6).equals("GAAC"), "worked example: merge 3 is " + tok.tokenString(6));

        String train = joined(tok.encode("AACGAACGAACT"));
        check(train.equals("AAC GAAC GAAC T"), "worked example: training sequence -> " + train);

        List<BPETokenizer.Token> enc = tok.encode("AACGTAAC");
        check(joined(enc).equals("AAC G T AAC"), "worked example: new sequence -> " + joined(enc));
        check(enc.get(0).position == 0 && enc.get(1).position == 3
                        && enc.get(2).position == 4 && enc.get(3).position == 5,
                "worked example: boundaries should be 0, 3, 4, 5");
    }

    /** Overlapping pairs: AAAAA with A+A must give AA AA A (left to right). */
    private static void testOverlaps() {
        BPETokenizer tok = BPETokenizer.train("AAAAA", 5);
        check(tok.tokenString(4).equals("AA"), "overlap: first merge is " + tok.tokenString(4));
        check(joined(tok.encode("AAAAA")).equals("AA AA A"), "overlap: AAAAA -> " + joined(tok.encode("AAAAA")));
    }

    /** N breaks tokens, positions stay in original coordinates, lowercase is accepted. */
    private static void testNandCase() {
        BPETokenizer tok = BPETokenizer.train("ACACACAC", 6);
        List<BPETokenizer.Token> enc = tok.encode("acacNNacac");
        for (BPETokenizer.Token t : enc) {
            check(t.position < 4 || t.position >= 6, "N handling: token starts at an N position " + t.position);
            check(t.position >= 4 || t.position + t.length <= 4, "N handling: token spans the N run");
        }
        int covered = 0;
        for (BPETokenizer.Token t : enc) covered += t.length;
        check(covered == 8, "N handling: tokens should cover the 8 bases, covered " + covered);
    }

    /** Fast vs brute force on many random sequences. */
    private static void testAgainstBruteForce() {
        Random rng = new Random(12345);
        for (int trial = 0; trial < 500; trial++) {
            String trainSeq = randomDna(rng, 1 + rng.nextInt(300));
            String otherSeq = randomDna(rng, 1 + rng.nextInt(300));
            int vocab = 4 + rng.nextInt(40);

            BPETokenizer fast = BPETokenizer.train(trainSeq, vocab);
            List<int[]> naiveMerges = naiveTrain(trainSeq, vocab);
            check(sameMerges(fast.getMerges(), naiveMerges),
                    "random trial " + trial + ": merges differ (train=" + trainSeq + ", vocab=" + vocab + ")");

            check(sameTokens(fast.encode(trainSeq), naiveEncode(naiveMerges, trainSeq)),
                    "random trial " + trial + ": encoding of training sequence differs");
            check(sameTokens(fast.encode(otherSeq), naiveEncode(naiveMerges, otherSeq)),
                    "random trial " + trial + ": encoding of new sequence differs (seq=" + otherSeq + ")");
        }
    }

    /** Tokens are contiguous and spell out the input exactly (ignoring non-ACGT). */
    private static void testReconstruction() {
        Random rng = new Random(99);
        for (int trial = 0; trial < 200; trial++) {
            String seq = randomDna(rng, 1 + rng.nextInt(500));
            BPETokenizer tok = BPETokenizer.train(randomDna(rng, 300), 4 + rng.nextInt(60));
            StringBuilder rebuilt = new StringBuilder();
            boolean positionsOk = true;
            for (BPETokenizer.Token t : tok.encode(seq)) {
                rebuilt.append(t.seq);
                positionsOk &= seq.substring(t.position, t.position + t.length).equals(t.seq);
            }
            check(positionsOk, "reconstruction trial " + trial + ": a token does not match the sequence at its position");
            check(rebuilt.toString().equals(seq.replaceAll("[^ACGT]", "")),
                    "reconstruction trial " + trial + ": tokens do not spell out the input");
        }
    }

    /** Training to a smaller vocabulary gives a prefix of the larger run's merges. */
    private static void testTruncation() {
        Random rng = new Random(7);
        for (int trial = 0; trial < 50; trial++) {
            String seq = randomDna(rng, 400);
            BPETokenizer big = BPETokenizer.train(seq, 60);
            int small = 4 + rng.nextInt(56);
            check(sameMerges(big.truncated(small).getMerges(), BPETokenizer.train(seq, small).getMerges()),
                    "truncation trial " + trial + ": truncated(" + small + ") != train(" + small + ")");
        }
    }

    /** The one-pass sweep matches encoding separately at each vocabulary size. */
    private static void testSweep() {
        Random rng = new Random(11);
        for (int trial = 0; trial < 100; trial++) {
            BPETokenizer tok = BPETokenizer.train(randomDna(rng, 400), 4 + rng.nextInt(60));
            String seq = randomDna(rng, 1 + rng.nextInt(400));
            int[] sizes = {4, 5, 8, 16, 32, 64, 80};
            long[][] stats = tok.sweep(seq, sizes);
            for (int i = 0; i < sizes.length; i++) {
                if (sizes[i] > tok.vocabSize()) {
                    check(stats[i] == null, "sweep trial " + trial + ": size beyond vocabulary should be null");
                    continue;
                }
                List<BPETokenizer.Token> tokens = tok.truncated(sizes[i]).encode(seq);
                int maxLen = 0;
                for (BPETokenizer.Token t : tokens) maxLen = Math.max(maxLen, t.length);
                check(stats[i] != null && stats[i][0] == tokens.size() && stats[i][1] == maxLen,
                        "sweep trial " + trial + ": size " + sizes[i] + " differs from encode");
            }
        }
    }

    /** Saving and loading the merges gives the same tokenizer. */
    private static void testSaveLoad() throws IOException {
        Random rng = new Random(3);
        String seq = randomDna(rng, 1000);
        BPETokenizer tok = BPETokenizer.train(seq, 50);
        File f = File.createTempFile("bpe_merges", ".tsv");
        f.deleteOnExit();
        tok.save(f.getPath());
        BPETokenizer loaded = BPETokenizer.load(f.getPath());
        check(sameMerges(tok.getMerges(), loaded.getMerges()), "save/load: merges differ");
        check(joined(tok.encode(seq)).equals(joined(loaded.encode(seq))), "save/load: encodings differ");
    }

    public static void main(String[] args) throws IOException {
        testWorkedExample();
        testOverlaps();
        testNandCase();
        testAgainstBruteForce();
        testReconstruction();
        testTruncation();
        testSweep();
        testSaveLoad();
        System.out.println(failures == 0
                ? "All " + checks + " checks passed."
                : failures + " of " + checks + " checks FAILED.");
        if (failures > 0) System.exit(1);
    }
}
