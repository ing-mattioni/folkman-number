import java.math.BigInteger;
import java.nio.file.Path;
import java.util.*;
import java.util.concurrent.*;

/**
 * Independent rigorous verifier of an edge-Folkman certificate (see README.md).
 * Usage: java -cp out Verify <certificate> [--all-blocks] [--threads k]   (k <= 4)
 * Exit code 0 iff the certificate is VALID.
 */
public final class Verify {
    static final BigInteger TEN32 = Trig.SCALE;

    public static void main(String[] args) throws Exception {
        String file = null; boolean all = false; int threads = 4; int[] del = null;
        for (int i = 0; i < args.length; i++) {
            switch (args[i]) {
                case "--all-blocks" -> all = true;
                case "--threads" -> threads = Math.max(1, Math.min(4, Integer.parseInt(args[++i])));
                case "--delete" -> del = Arrays.stream(args[++i].split(",")).mapToInt(s -> Integer.parseInt(s.trim())).toArray();
                default -> file = args[i];
            }
        }
        if (file == null) { System.out.println("usage: Verify <cert> [--all-blocks] [--threads k] [--delete v1,v2,...]"); System.exit(2); }
        System.exit(run(Path.of(file), all, threads, del) ? 0 : 1);
    }

    static void out(String s) { synchronized (System.out) { System.out.println(s); System.out.flush(); } }

    static boolean run(Path file, boolean all, int threads, int[] del) throws Exception {
        long t0 = System.nanoTime();
        out("=== Folkman F_e(3,3;4) certificate verifier (independent, exact) ===");
        out("certificate: " + file.toAbsolutePath());
        Cert c = Cert.parse(file);
        if (c.S == null || c.Sp == null) { fail(c.errors.toString()); return false; }
        out("n = " + c.n + ", |S| = " + c.S.length + ", m = |S+| = " + c.m + ", h = 2^-1 mod n = " + c.h
                + ", multipliers = " + Arrays.toString(c.gens) + ", lambda = " + c.lambda + " = " + c.lambda.dec(8));
        List<String> reasons = new ArrayList<>();

        // C1
        String k4 = c.findK4();
        out("C1 (K4-free): " + (k4 == null ? "PASS" : "FAIL, K4 = " + k4));
        if (k4 != null) reasons.add("C1 fails: G contains K4 " + k4);

        // C2
        if (!c.ok()) {
            for (String e : c.errors) out("  error: " + e);
            reasons.add("C2/format: " + c.errors.get(0));
            out("C2 (weights well defined, complete): FAIL");
            fail(String.join("; ", reasons));
            return false;
        }
        out("C2 (weights well defined, complete): PASS");

        long N = (long) c.n * c.m;
        int T = c.classKey.size();
        Rat t = Rat.ZERO, SW = Rat.ZERO, sumG = Rat.ZERO;
        int degenerate = 0;
        for (int ci = 0; ci < T; ci++) {
            t = t.add(Rat.of(c.classSize[ci]));
            SW = SW.add(c.w[ci].mul(c.classSize[ci]));
            if (c.classSize[ci] != c.n) degenerate++;
        }
        for (int e = 0; e < c.m; e++) sumG = sumG.add(c.gamma[e]);
        Rat SG = sumG.mul(c.n);
        out("edge classes = " + c.m + ", triangle classes = " + T + " (" + degenerate + " of size n/3), N = " + N + ", t = " + t);
        out("SG = " + SG + ", SW = " + SW + " = " + SW.dec(6));

        // trig
        long tt = System.nanoTime();
        Trig trig = new Trig(c.n);
        out("trig: working scale 10^-" + Trig.W + ", output denominator 10^" + Trig.OUT + ", proven delta = "
                + trig.deltaProven.round(new java.math.MathContext(4)) + " <= 1e-30; sanity: " + trig.sanity()
                + " (" + ms(tt) + ")");

        // eta: max row/column sum of |w| over terms, times 2*delta (2 > sqrt 2)
        Rat[] rowA = new Rat[c.m], colA = new Rat[c.m];
        Arrays.fill(rowA, Rat.ZERO); Arrays.fill(colA, Rat.ZERO);
        for (int i = 0; i < c.tRow.length; i++) {
            Rat a = c.w[c.tCls[i]].abs();
            rowA[c.tRow[i]] = rowA[c.tRow[i]].add(a);
            colA[c.tCol[i]] = colA[c.tCol[i]].add(a);
        }
        Rat R = Rat.ZERO;
        for (int i = 0; i < c.m; i++) R = R.max(rowA[i]).max(colA[i]);
        Rat delta = Rat.of(BigInteger.ONE, BigInteger.TEN.pow(30));
        Rat eta = R.mul(Rat.of(2)).mul(delta);
        Rat shift = c.lambda.add(eta);
        out("eta = " + R + " * 2 * 1e-30 = " + eta.dec(36) + "   (test matrices: Bt_j - (lambda+eta) I)");

        // common denominator
        BigInteger Dw = c.lambda.den;
        for (Rat x : c.gamma) Dw = Rat.lcm(Dw, x.den);
        for (Rat x : c.w) Dw = Rat.lcm(Dw, x.den);
        Rat D = Rat.of(Dw.multiply(TEN32), BigInteger.ONE);
        BigInteger[] wInt = new BigInteger[T]; // w * Dw
        for (int ci = 0; ci < T; ci++) wInt[ci] = req(c.w[ci].mul(Rat.of(Dw, BigInteger.ONE)));
        BigInteger[] diag = new BigInteger[c.m]; // (gamma - lambda - eta) * D
        for (int e = 0; e < c.m; e++) diag[e] = req(c.gamma[e].sub(shift).mul(D));
        out("common denominator D = " + Dw + " * 10^32");

        // C3
        int[] reps = c.blockReps(all);
        out("C3: checking " + reps.length + " blocks" + (all ? " (--all-blocks: every j in 0..(n-1)/2)"
                : (c.gens.length > 0 ? " (one per orbit of <multipliers,-1> on Z_n)" : " (j in 0..(n-1)/2; B_{n-j} = conj B_j)"))
                + ", threads = " + threads);
        ExecutorService ex = Executors.newFixedThreadPool(threads);
        List<Future<double[]>> fut = new ArrayList<>();
        for (int j : reps) fut.add(ex.submit(() -> checkBlock(c, trig, j, wInt, diag)));
        ex.shutdown();
        int failed = 0, firstFail = -1;
        double gmin = Double.POSITIVE_INFINITY; int gminJ = -1;
        double maxSec = 0, sumSec = 0;
        for (int i = 0; i < reps.length; i++) {
            double[] r;
            try { r = fut.get(i).get(); }
            catch (ExecutionException ee) { out("block j=" + reps[i] + ": ERROR " + ee.getCause()); r = new double[]{0, Double.NaN, 0}; }
            if (r[0] == 0) { failed++; if (firstFail < 0) firstFail = reps[i]; }
            if (r[1] < gmin) { gmin = r[1]; gminJ = reps[i]; }
            maxSec = Math.max(maxSec, r[2]); sumSec += r[2];
        }
        out(String.format(Locale.ROOT, "C3 summary: %d/%d blocks PASS; per-block time avg %.2f s, max %.2f s; float estimate of global min eigenvalue = %.8f (j=%d)",
                reps.length - failed, reps.length, sumSec / reps.length, maxSec, gmin, gminJ));
        if (failed > 0) reasons.add("C3 fails: " + failed + " block(s) not certified PSD (first j=" + firstFail + ")");

        // C4
        Rat lhs = SG.sub(c.lambda.mul(N)), rhs = SW.mul(Rat.of(2));
        boolean c4 = lhs.compareTo(rhs) < 0 && SW.signum() > 0;
        out("C4: SG - N*lambda = " + lhs + " = " + lhs.dec(6) + "  <  2*SW = " + rhs + " = " + rhs.dec(6)
                + " ?  " + (lhs.compareTo(rhs) < 0) + ";  SW > 0 ? " + (SW.signum() > 0) + "  -> " + (c4 ? "PASS" : "FAIL"));
        if (!c4) reasons.add("C4 fails (SG - N*lambda = " + lhs.dec(4) + " vs 2*SW = " + rhs.dec(4) + ", SW>0: " + (SW.signum() > 0) + ")");

        out("total time " + ms(t0));
        if (!reasons.isEmpty()) { fail(String.join("; ", reasons)); return false; }
        if (del == null) { out("CERTIFICATE VALID: F_e(3,3;4) <= " + c.n); return true; }
        out("full graph: C1-C4 all hold.");
        return induced(c, del, N, SG, SW);
    }

    /**
     * Induced subgraph G - D. M' = principal submatrix of M on surviving edges, so M' - lambda I is PSD
     * (Cauchy interlacing); G' is K4-free; G' arrows (3,3) if SG' - N' lambda < 2 SW' and SW' > 0.
     */
    static boolean induced(Cert c, int[] delList, long N, Rat SG, Rat SW) {
        long t0 = System.nanoTime();
        TreeSet<Integer> D = new TreeSet<>();
        for (int v : delList) {
            if (v < 0 || v >= c.n) { fail("deleted vertex " + v + " out of range"); return false; }
            if (!D.add(v)) { fail("deleted vertex " + v + " listed twice"); return false; }
        }
        Induced ind = new Induced(c);
        // cross-check of the explicit enumeration with D empty
        Rat[] s0 = ind.stats(new boolean[c.n]);
        boolean cross = s0[0].equals(Rat.of(N)) && s0[1].equals(SG) && s0[2].equals(SW);
        out("induced: explicit enumeration " + ind.nE + " edges, " + ind.nT + " triangles; cross-check D = {} vs (N, SG, SW): " + (cross ? "MATCH" : "MISMATCH"));
        if (!cross) { fail("explicit enumeration does not match class-based counts"); return false; }
        boolean[] del = new boolean[c.n];
        for (int v : D) del[v] = true;
        Rat[] s = ind.stats(del);
        Rat Np = s[0], SGp = s[1], SWp = s[2];
        Rat lhs = SGp.sub(c.lambda.mul(Np)), rhs = SWp.mul(Rat.of(2));
        out("deleted D = " + D + " (|D| = " + D.size() + "), n' = " + (c.n - D.size()));
        out("N' = " + Np + ", SG' = " + SGp + " = " + SGp.dec(6) + ", SW' = " + SWp + " = " + SWp.dec(6));
        boolean ok = lhs.compareTo(rhs) < 0 && SWp.signum() > 0;
        out("C4': SG' - N'*lambda = " + lhs + " = " + lhs.dec(6) + "  <  2*SW' = " + rhs + " = " + rhs.dec(6)
                + " ?  " + (lhs.compareTo(rhs) < 0) + ";  SW' > 0 ? " + (SWp.signum() > 0) + "; slack 2SW'-SG'+N'lambda = " + rhs.sub(lhs).dec(6)
                + "  -> " + (ok ? "PASS" : "FAIL") + " (" + ms(t0) + ")");
        if (ok) { out("CERTIFICATE VALID: F_e(3,3;4) <= " + (c.n - D.size()) + " (induced subgraph, deleted = " + D + ")"); return true; }
        fail("C4' fails for induced subgraph G - " + D);
        return false;
    }

    static void fail(String why) { out("CERTIFICATE INVALID: " + why); }
    static String ms(long t0) { return String.format(Locale.ROOT, "%.2f s", (System.nanoTime() - t0) / 1e9); }
    static BigInteger req(Rat x) { if (!x.isInteger()) throw new IllegalStateException("not integral after scaling"); return x.num; }

    /** Returns {pass?1:0, float min eigenvalue, seconds}. */
    static double[] checkBlock(Cert c, Trig trig, int j, BigInteger[] wInt, BigInteger[] diag) {
        long t0 = System.nanoTime();
        int m = c.m, n = c.n;
        // (a) B_j is exactly Hermitian as a formal sum: coefficient of omega^e at (r,col) equals that of omega^-e at (col,r)
        HashMap<Long, Rat> formal = new HashMap<>();
        for (int i = 0; i < c.tRow.length; i++) {
            int e = Cert.mod((long) j * c.tE0[i], n);
            formal.merge(((long) c.tRow[i] * m + c.tCol[i]) * n + e, c.w[c.tCls[i]], Rat::add);
        }
        for (Map.Entry<Long, Rat> en : formal.entrySet()) {
            long k = en.getKey(); int e = (int) (k % n); int col = (int) ((k / n) % m), r = (int) (k / n / m);
            Rat o = formal.getOrDefault(((long) col * m + r) * n + (n - e) % n, Rat.ZERO);
            if (!o.equals(en.getValue())) throw new IllegalStateException("B_" + j + " not formally Hermitian");
        }
        // (b) exact integer matrix D*(Bt_j - (lambda+eta) I) over Z[i]
        BigInteger[][] re = new BigInteger[m][m], im = new BigInteger[m][m];
        for (int r = 0; r < m; r++) { Arrays.fill(re[r], BigInteger.ZERO); Arrays.fill(im[r], BigInteger.ZERO); re[r][r] = diag[r]; }
        for (int i = 0; i < c.tRow.length; i++) {
            int e = Cert.mod((long) j * c.tE0[i], n);
            BigInteger wi = wInt[c.tCls[i]];
            int r = c.tRow[i], col = c.tCol[i];
            re[r][col] = re[r][col].add(wi.multiply(trig.C[e]));
            im[r][col] = im[r][col].add(wi.multiply(trig.S[e]));
        }
        for (int r = 0; r < m; r++) for (int col = 0; col < m; col++) {
            if (!re[r][col].equals(re[col][r]) || !im[r][col].equals(im[col][r].negate()))
                throw new IllegalStateException("Bt_" + j + " not Hermitian");
        }
        // floating estimate (info only), independent of the exact pipeline
        double[][][] bd = c.blockDouble(j);
        double fmin = LinAlg.hermEig(bd[0], bd[1])[0];
        // (c) Sylvester via Bareiss
        BigInteger[] minors = new BigInteger[m];
        int bad = LinAlg.hermitianBareiss(re, im, minors);
        double sec = (System.nanoTime() - t0) / 1e9;
        String msg = bad < 0
                ? "PASS (all " + m + " leading minors > 0; last minor has " + minors[m - 1].toString().length() + " digits)"
                : "FAIL (leading minor of order " + (bad + 1) + " has sign " + minors[bad].signum() + ")";
        out(String.format(Locale.ROOT, "block j=%d: %s; float min eig = %.8f; %.2f s", j, msg, fmin, sec));
        return new double[]{bad < 0 ? 1 : 0, fmin, sec};
    }
}
