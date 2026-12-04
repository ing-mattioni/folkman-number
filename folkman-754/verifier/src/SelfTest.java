import java.math.BigInteger;
import java.util.*;

/** Unit tests T5 (i)-(iv). Exit code 0 iff all pass. */
public final class SelfTest {
    static int failures = 0;
    static void check(boolean ok, String what) { if (!ok) { failures++; System.out.println("  FAIL: " + what); } }

    public static void main(String[] args) {
        Random rnd = new Random(20261204L);
        testBareiss(rnd);
        testTrig();
        testBlocks(rnd, 13, 2, false);   // squares mod 13
        testBlocks(rnd, 37, 3, false);   // cubes mod 37
        testBlocksRandomS(rnd, 21);      // 3 | n: degenerate classes {0,7,14}, and z = -s terms
        testBlocks(rnd, 37, 3, true);    // (iv) orbit reduction: spec(B_uj) = spec(B_j) for invariant weights
        System.out.println(failures == 0 ? "SELFTEST: ALL PASS" : "SELFTEST: " + failures + " FAILURES");
        System.exit(failures == 0 ? 0 : 1);
    }

    // ---------- (i) Bareiss vs determinants ----------
    static void testBareiss(Random rnd) {
        int cases = 0, pd = 0, zeroStop = 0, negStop = 0, compared = 0;
        for (int size = 1; size <= 6; size++) for (int rep = 0; rep < 60; rep++) {
            int type = rep % 4; // 0 random, 1 PD, 2 singular (duplicated row/col), 3 low-rank PSD
            BigInteger[][] re = new BigInteger[size][size], im = new BigInteger[size][size];
            long[][] xr, xi;
            if (type == 1 || type == 3) {
                int r = type == 1 ? size : Math.max(1, size - 1 - rnd.nextInt(Math.max(1, size - 1)));
                xr = new long[size][r]; xi = new long[size][r];
                for (int i = 0; i < size; i++) for (int k = 0; k < r; k++) { xr[i][k] = rnd.nextInt(7) - 3; xi[i][k] = rnd.nextInt(7) - 3; }
                for (int i = 0; i < size; i++) for (int j = 0; j < size; j++) {
                    long sr = 0, si = 0; // (X X^*)_{ij} = sum x_ik conj(x_jk)
                    for (int k = 0; k < r; k++) { sr += xr[i][k] * xr[j][k] + xi[i][k] * xi[j][k]; si += xi[i][k] * xr[j][k] - xr[i][k] * xi[j][k]; }
                    if (type == 1 && i == j) sr += 1;
                    re[i][j] = BigInteger.valueOf(sr); im[i][j] = BigInteger.valueOf(si);
                }
            } else {
                for (int i = 0; i < size; i++) for (int j = i; j < size; j++) {
                    long a = rnd.nextInt(11) - 5, b = i == j ? 0 : rnd.nextInt(11) - 5;
                    if (i == j) a = rnd.nextInt(15) - 2;
                    re[i][j] = BigInteger.valueOf(a); im[i][j] = BigInteger.valueOf(b);
                    re[j][i] = BigInteger.valueOf(a); im[j][i] = BigInteger.valueOf(-b);
                }
                if (type == 2 && size >= 2) { // make row/col 1 = row/col 0 -> leading 2x2 minor 0
                    for (int j = 0; j < size; j++) { re[1][j] = re[0][j]; im[1][j] = im[0][j]; }
                    for (int i = 0; i < size; i++) { re[i][1] = re[i][0]; im[i][1] = im[i][0]; }
                    re[0][0] = re[0][0].abs().add(BigInteger.ONE); re[1][1] = re[0][0]; re[0][1] = re[0][0]; re[1][0] = re[0][0];
                    im[0][1] = BigInteger.ZERO; im[1][0] = BigInteger.ZERO;
                }
            }
            cases++;
            BigInteger[][] cr = new BigInteger[size][], ci = new BigInteger[size][];
            for (int i = 0; i < size; i++) { cr[i] = re[i].clone(); ci[i] = im[i].clone(); }
            BigInteger[] minors = new BigInteger[size];
            int bad = LinAlg.hermitianBareiss(cr, ci, minors);
            int last = bad < 0 ? size - 1 : bad;
            for (int k = 0; k <= last; k++) {
                BigInteger[] d = LinAlg.det(re, im, k + 1);
                check(d[1].signum() == 0, "det of Hermitian not real");
                check(d[0].equals(minors[k]), "minor " + (k + 1) + " mismatch size " + size);
                compared++;
            }
            if (bad < 0) pd++; else if (minors[bad].signum() == 0) zeroStop++; else negStop++;
            // cross-check with floating eigenvalues: PD iff min eig > 0; det = product of eigenvalues
            double[][] fr = new double[size][size], fi = new double[size][size];
            for (int i = 0; i < size; i++) for (int j = 0; j < size; j++) { fr[i][j] = re[i][j].doubleValue(); fi[i][j] = im[i][j].doubleValue(); }
            double[] ev = LinAlg.hermEig(fr, fi);
            double prod = 1; for (double x : ev) prod *= x;
            double det = LinAlg.det(re, im, size)[0].doubleValue();
            double scl = 1; for (double x : ev) scl *= Math.max(1, Math.abs(x));
            check(Math.abs(prod - det) <= 1e-9 * scl, "det vs eigen product");
            if (bad < 0) check(ev[0] > 0, "Bareiss PD but min eig <= 0");
            if (bad >= 0 && minors[bad].signum() < 0) check(ev[0] < 0, "negative minor but min eig >= 0");
            if (type == 2 && size >= 2) check(bad == 1 && minors[1].signum() == 0, "singular case should stop at minor 2 = 0");
        }
        System.out.println("T5(i) Bareiss: " + cases + " matrices (sizes 1..6), " + compared + " minors compared with Laplace determinants; "
                + pd + " PD, " + negStop + " stopped at negative minor, " + zeroStop + " stopped at zero minor");
    }

    // ---------- (ii) trig ----------
    static void testTrig() {
        for (int n : new int[]{7, 127, 763, 941}) {
            Trig t = new Trig(n);
            t.sanity();
            double md = 0;
            for (int k = 0; k < n; k++) {
                double c = new java.math.BigDecimal(t.C[k], Trig.OUT).doubleValue(), s = new java.math.BigDecimal(t.S[k], Trig.OUT).doubleValue();
                md = Math.max(md, Math.max(Math.abs(c - Math.cos(2 * Math.PI * k / n)), Math.abs(s - Math.sin(2 * Math.PI * k / n))));
            }
            check(md <= 1e-14, "trig n=" + n);
            System.out.printf(Locale.ROOT, "T5(ii) trig n=%d: max |approx - Math.cos/sin| = %.2e, proven delta = %s%n", n, md, t.deltaProven.round(new java.math.MathContext(3)));
        }
    }

    // ---------- (iii)/(iv) block formula vs explicit N x N matrix ----------
    static Rat rndRat(Random r) { return Rat.of(r.nextInt(41) - 20, 1 + r.nextInt(9)); }

    static Cert make(int n, Collection<Integer> S, int[] gens) {
        Cert c = new Cert();
        c.build(n, S, gens, Rat.ZERO, Rat.ZERO, List.of(), List.of(), Rat.ZERO, List.of(), List.of());
        if (!c.ok()) throw new IllegalStateException(c.errors.toString());
        return c;
    }

    static void testBlocks(Random rnd, int n, int k, boolean orbit) {
        TreeSet<Integer> S = new TreeSet<>();
        for (long x = 1; x < n; x++) { long p = 1; for (int i = 0; i < k; i++) p = p * x % n; S.add((int) p); }
        if (!orbit) { Cert c = make(n, S, new int[0]); randomize(c, rnd); compareFull(c, "n=" + n + " (" + k + "-th powers)"); return; }
        // (iv): multiplier u = a generator of the k-th powers; weights random but invariant under u
        int u = -1;
        for (int g : S) { long p = g; int ord = 1; while (p != 1) { p = p * g % n; ord++; } if (ord == S.size()) { u = g; break; } }
        Cert c = make(n, S, new int[]{u});
        Rat[] w = new Rat[c.classKey.size()];
        for (int ci = 0; ci < w.length; ci++) if (w[ci] == null) {
            Rat v = rndRat(rnd); long key = c.classKey.get(ci);
            for (int it = 0; it < n; it++) {
                int cj = c.classIdx.get(key); w[cj] = v;
                key = c.key(Cert.mod((long) u * c.keyA(key), n), Cert.mod((long) u * c.keyB(key), n));
            }
        }
        c.w = w;
        Rat g0 = rndRat(rnd); Arrays.fill(c.gamma, g0); // S+ is a single orbit under <u,-1>
        double md = 0;
        for (int j = 0; j < n; j++) {
            double[] a = eig(c, j), b = eig(c, Cert.mod((long) u * j, n));
            for (int i = 0; i < a.length; i++) md = Math.max(md, Math.abs(a[i] - b[i]));
        }
        check(md <= 1e-9, "orbit invariance");
        System.out.printf(Locale.ROOT, "T5(iv) n=%d, u=%d, invariant random weights: max |spec B_j - spec B_uj| = %.2e over all j (%d blocks reduce to %d reps)%n",
                n, u, md, (n + 1) / 2, c.blockReps(false).length);
    }

    static void testBlocksRandomS(Random rnd, int n) {
        TreeSet<Integer> S = new TreeSet<>(List.of(n / 3, 2 * n / 3));
        for (int x = 1; x <= n / 2; x++) if (rnd.nextInt(3) == 0) { S.add(x); S.add(n - x); }
        Cert c = make(n, S, new int[0]);
        randomize(c, rnd);
        compareFull(c, "n=" + n + " random S=" + S);
    }

    static void randomize(Cert c, Random rnd) {
        for (int i = 0; i < c.w.length; i++) c.w[i] = rndRat(rnd);
        for (int i = 0; i < c.m; i++) c.gamma[i] = rndRat(rnd);
    }

    static double[] eig(Cert c, int j) { double[][][] b = c.blockDouble(j); return LinAlg.hermEig(b[0], b[1]); }

    static void compareFull(Cert c, String label) {
        int n = c.n, m = c.m, N = n * m;
        double[][] M = new double[N][N];
        for (int x = 0; x < n; x++) for (int si = 0; si < m; si++) M[x * m + si][x * m + si] = c.gamma[si].dbl();
        int tri = 0;
        for (int x = 0; x < n; x++) for (int y = x + 1; y < n; y++) {
            if (!c.inS[y - x]) continue;
            for (int z = y + 1; z < n; z++) {
                if (!c.inS[z - y] || !c.inS[z - x]) continue;
                tri++;
                double wv = c.w[c.classIdx.get(c.key(y - x, z - y))].dbl();
                int[] e = {edge(c, x, y), edge(c, y, z), edge(c, x, z)};
                for (int a = 0; a < 3; a++) for (int b = 0; b < 3; b++) if (a != b) M[e[a]][e[b]] += wv;
            }
        }
        double[] full = LinAlg.jacobi(M);
        double[] union = new double[N];
        for (int j = 0; j < n; j++) System.arraycopy(eig(c, j), 0, union, j * m, m);
        Arrays.sort(union);
        double md = 0;
        for (int i = 0; i < N; i++) md = Math.max(md, Math.abs(full[i] - union[i]));
        // triangle count consistency with class sizes
        long t = 0; int deg = 0; for (int s : c.classSize) { t += s; if (s != n) deg++; }
        check(t == tri, "triangle count " + tri + " vs sum of class sizes " + t);
        check(md <= 1e-9, "block spectra " + label);
        System.out.printf(Locale.ROOT, "T5(iii) %s: N=%d, triangles=%d (= sum of class sizes %d), classes=%d (%d of size n/3); max |spec M - union spec B_j| = %.2e%n",
                label, N, tri, t, c.classKey.size(), deg, md);
    }

    static int edge(Cert c, int u, int v) {
        int d = Cert.mod((long) v - u, c.n), si = c.absIdx[d];
        return (c.Sp[si] == d ? u : v) * c.m + si;
    }
}
