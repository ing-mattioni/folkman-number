import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;

/**
 * Certificate data and the combinatorial structures of G = Cay(Z_n, S):
 * S, S+ (representative of {s,-s} = min(s, n-s)), triangle classes with canonical keys,
 * gamma per edge class, w per triangle class, and the list of "terms" defining B_j.
 * Structural problems are collected in 'errors' (reported as C2 / format failures).
 */
final class Cert {
    int n, h, m;
    boolean[] inS;
    int[] S, Sp, absIdx;        // absIdx[z] = index in Sp of |z| (or -1)
    int[] gens = new int[0];
    Rat lambda;
    final List<String> errors = new ArrayList<>();

    // triangle classes
    final HashMap<Long, Integer> classIdx = new HashMap<>();
    final List<Long> classKey = new ArrayList<>();
    int[] classSize;
    Rat[] w;
    Rat[] gamma;

    // terms of B_j: B_j[row][col] += w[cls] * omega^(j*e0 mod n)
    int[] tRow, tCol, tE0, tCls;

    static int mod(long x, int n) { long r = x % n; return (int) (r < 0 ? r + n : r); }
    int neg(int x) { return (n - x) % n; }

    long enc(int a, int b, int c) { return ((long) a * n + b) * n + c; }

    /** canonical key of the class of triangle {x, x+a, x+a+b}. */
    long key(int a, int b) {
        a = mod(a, n); b = mod(b, n);
        int c = mod(-(long) a - b, n);
        int na = neg(a), nb = neg(b), nc = neg(c);
        long k = enc(a, b, c);
        k = Math.min(k, enc(b, c, a));
        k = Math.min(k, enc(c, a, b));
        k = Math.min(k, enc(nc, nb, na));
        k = Math.min(k, enc(nb, na, nc));
        k = Math.min(k, enc(na, nc, nb));
        return k;
    }
    int keyA(long k) { return (int) (k / ((long) n * n)); }
    int keyB(long k) { return (int) ((k / n) % n); }

    // ---------------- parsing ----------------
    static Cert parse(Path file) throws IOException {
        Integer n = null; List<Integer> sList = new ArrayList<>(); List<Integer> gl = new ArrayList<>();
        Rat lambda = null, gDef = null, wDef = null;
        List<long[]> gIdx = new ArrayList<>(); List<Rat> gVal = new ArrayList<>();
        List<long[]> wIdx = new ArrayList<>(); List<Rat> wVal = new ArrayList<>();
        List<String> errs = new ArrayList<>();
        int ln = 0;
        for (String raw : Files.readAllLines(file)) {
            ln++;
            String line = raw.trim();
            if (line.isEmpty() || line.startsWith("#")) continue;
            String[] t = line.split("\\s+");
            try {
                switch (t[0]) {
                    case "n" -> n = Integer.parseInt(t[1]);
                    case "S" -> { for (int i = 1; i < t.length; i++) sList.add(Integer.parseInt(t[i])); }
                    case "gen" -> { for (int i = 1; i < t.length; i++) gl.add(Integer.parseInt(t[i])); }
                    case "lambda" -> lambda = Rat.parse(t[1]);
                    case "gamma" -> {
                        if (t.length != 3) throw new IllegalArgumentException("gamma needs 2 args");
                        if (t[1].equals("*")) { if (gDef != null) throw new IllegalArgumentException("duplicate gamma *"); gDef = Rat.parse(t[2]); }
                        else { gIdx.add(new long[]{Long.parseLong(t[1])}); gVal.add(Rat.parse(t[2])); }
                    }
                    case "w" -> {
                        if (t.length == 3 && t[1].equals("*")) { if (wDef != null) throw new IllegalArgumentException("duplicate w *"); wDef = Rat.parse(t[2]); }
                        else if (t.length == 4) { wIdx.add(new long[]{Long.parseLong(t[1]), Long.parseLong(t[2])}); wVal.add(Rat.parse(t[3])); }
                        else throw new IllegalArgumentException("bad w line");
                    }
                    default -> throw new IllegalArgumentException("unknown keyword '" + t[0] + "'");
                }
            } catch (RuntimeException e) {
                errs.add("line " + ln + ": " + e.getMessage());
            }
        }
        if (n == null) errs.add("missing n");
        if (lambda == null) errs.add("missing lambda");
        Cert c = new Cert();
        c.errors.addAll(errs);
        if (n == null) return c;
        int[] g = gl.stream().mapToInt(Integer::intValue).toArray();
        c.build(n, sList, g, lambda == null ? Rat.ZERO : lambda, gDef, gIdx, gVal, wDef, wIdx, wVal);
        return c;
    }

    /** Builds everything. gamma/w explicit entries: gIdx = {s}, wIdx = {a, b}. */
    void build(int n, Collection<Integer> sList, int[] g, Rat lambda, Rat gDef, List<long[]> gIdx, List<Rat> gVal,
               Rat wDef, List<long[]> wIdx, List<Rat> wVal) {
        this.n = n; this.lambda = lambda; this.gens = g;
        if (n < 3 || n % 2 == 0) { errors.add("n must be odd and >= 3"); return; }
        h = (n + 1) / 2;
        for (int u : g) if (java.math.BigInteger.valueOf(u).gcd(java.math.BigInteger.valueOf(n)).intValue() != 1)
            errors.add("multiplier " + u + " is not a unit mod n");
        inS = new boolean[n];
        Deque<Integer> st = new ArrayDeque<>();
        for (int s : sList) { int x = mod(s, n); if (!inS[x]) { inS[x] = true; st.push(x); } }
        if (g.length > 0) { // closure under x -> u x and x -> -x
            while (!st.isEmpty()) {
                int x = st.pop();
                int[] imgs = new int[g.length + 1];
                for (int i = 0; i < g.length; i++) imgs[i] = mod((long) g[i] * x, n);
                imgs[g.length] = neg(x);
                for (int y : imgs) if (!inS[y]) { inS[y] = true; st.push(y); }
            }
        }
        if (inS[0]) { errors.add("0 in S"); return; }
        for (int x = 1; x < n; x++) if (inS[x] != inS[neg(x)]) { errors.add("S != -S (element " + x + ")"); return; }
        S = java.util.stream.IntStream.range(1, n).filter(x -> inS[x]).toArray();
        if (S.length == 0) { errors.add("S empty"); return; }
        Sp = Arrays.stream(S).filter(x -> x < n - x).toArray();
        m = Sp.length;
        absIdx = new int[n];
        Arrays.fill(absIdx, -1);
        for (int i = 0; i < m; i++) { absIdx[Sp[i]] = i; absIdx[neg(Sp[i])] = i; }

        // triangle classes
        List<Integer> sizes = new ArrayList<>();
        for (int a : S) for (int b : S) {
            if (!inS[mod((long) a + b, n)]) continue;
            long k = key(a, b);
            if (!classIdx.containsKey(k)) {
                classIdx.put(k, classKey.size());
                classKey.add(k);
                int c = mod(-(long) a - b, n);
                sizes.add((a == b && b == c) ? n / 3 : n);
            }
        }
        classSize = sizes.stream().mapToInt(Integer::intValue).toArray();
        int T = classKey.size();

        // gamma
        gamma = new Rat[m];
        for (int i = 0; i < gIdx.size(); i++) {
            int s = mod(gIdx.get(i)[0], n);
            if (!inS[s]) { errors.add("gamma for " + gIdx.get(i)[0] + " not in S"); continue; }
            // orbit of edge class |s| under <gens, -1>
            Deque<Integer> q = new ArrayDeque<>(); Set<Integer> seen = new HashSet<>();
            q.add(absIdx[s]); seen.add(absIdx[s]);
            while (!q.isEmpty()) {
                int e = q.poll();
                if (gamma[e] != null && !gamma[e].equals(gVal.get(i))) errors.add("C2: inconsistent gamma for edge class " + Sp[e]);
                gamma[e] = gVal.get(i);
                for (int u : g) { int f = absIdx[mod((long) u * Sp[e], n)]; if (seen.add(f)) q.add(f); }
            }
        }
        for (int e = 0; e < m; e++) if (gamma[e] == null) {
            if (gDef != null) gamma[e] = gDef; else errors.add("C2: no gamma for edge class " + Sp[e]);
        }

        // weights
        w = new Rat[T];
        for (int i = 0; i < wIdx.size(); i++) {
            int a = mod(wIdx.get(i)[0], n), b = mod(wIdx.get(i)[1], n);
            if (!inS[a] || !inS[b] || !inS[mod((long) a + b, n)]) { errors.add("C2: w " + wIdx.get(i)[0] + " " + wIdx.get(i)[1] + " is not a triangle of G"); continue; }
            Deque<Long> q = new ArrayDeque<>(); Set<Long> seen = new HashSet<>();
            long k0 = key(a, b); q.add(k0); seen.add(k0);
            while (!q.isEmpty()) {
                long k = q.poll();
                int ci = classIdx.get(k);
                if (w[ci] != null && !w[ci].equals(wVal.get(i)))
                    errors.add("C2: inconsistent weights on class of (" + keyA(k) + "," + keyB(k) + "): " + w[ci] + " vs " + wVal.get(i));
                w[ci] = wVal.get(i);
                for (int u : g) {
                    long k2 = key(mod((long) u * keyA(k), n), mod((long) u * keyB(k), n));
                    if (seen.add(k2)) q.add(k2);
                }
            }
        }
        int missing = 0;
        for (int ci = 0; ci < T; ci++) if (w[ci] == null) { if (wDef != null) w[ci] = wDef; else missing++; }
        if (missing > 0) errors.add("C2: " + missing + " triangle classes without weight");

        // explicit invariance re-check under the multipliers (defensive; holds by construction)
        if (missing == 0) for (int u : g) {
            for (int x : S) if (!inS[mod((long) u * x, n)]) errors.add("S not invariant under " + u);
            for (int e = 0; e < m; e++) if (gamma[e] != null && !gamma[e].equals(gamma[absIdx[mod((long) u * Sp[e], n)]])) { errors.add("gamma not invariant under " + u); break; }
            for (int ci = 0; ci < T; ci++) {
                long k = classKey.get(ci);
                Integer cj = classIdx.get(key(mod((long) u * keyA(k), n), mod((long) u * keyB(k), n)));
                if (cj == null || !w[ci].equals(w[cj])) { errors.add("w not invariant under " + u); break; }
            }
        }

        // terms: for s in S+, z in S with z-s in S: triangle {0,s,z}
        List<int[]> terms = new ArrayList<>();
        for (int r = 0; r < m; r++) {
            int s = Sp[r];
            for (int z : S) {
                int zs = mod((long) z - s, n);
                if (!inS[zs]) continue;
                int ci = classIdx.get(key(s, zs));
                terms.add(new int[]{r, absIdx[z], mod((long) h * zs, n), ci});
                terms.add(new int[]{r, absIdx[zs], mod((long) h * z, n), ci});
            }
        }
        int nt = terms.size();
        tRow = new int[nt]; tCol = new int[nt]; tE0 = new int[nt]; tCls = new int[nt];
        for (int i = 0; i < nt; i++) { int[] t = terms.get(i); tRow[i] = t[0]; tCol[i] = t[1]; tE0[i] = t[2]; tCls[i] = t[3]; }
    }

    boolean ok() { return errors.isEmpty(); }

    /** (C1) returns null if K4-free, else a witness string. */
    String findK4() {
        for (int ia = 0; ia < S.length; ia++) for (int ib = ia + 1; ib < S.length; ib++) {
            int a = S[ia], b = S[ib];
            if (!inS[mod((long) b - a, n)]) continue;
            for (int ic = ib + 1; ic < S.length; ic++) {
                int c = S[ic];
                if (inS[mod((long) c - a, n)] && inS[mod((long) c - b, n)]) return "{0," + a + "," + b + "," + c + "}";
            }
        }
        return null;
    }

    /** Representatives j of the orbits of <gens, -1> acting multiplicatively on Z_n (or only {j,-j} if no gens). */
    int[] blockReps(boolean all) {
        if (all) return java.util.stream.IntStream.rangeClosed(0, (n - 1) / 2).toArray();
        boolean[] seen = new boolean[n];
        List<Integer> reps = new ArrayList<>();
        for (int j = 0; j < n; j++) {
            if (seen[j]) continue;
            reps.add(j);
            Deque<Integer> q = new ArrayDeque<>(); q.add(j); seen[j] = true;
            while (!q.isEmpty()) {
                int x = q.poll();
                int y = neg(x); if (!seen[y]) { seen[y] = true; q.add(y); }
                for (int u : gens) { y = mod((long) u * x, n); if (!seen[y]) { seen[y] = true; q.add(y); } }
            }
        }
        return reps.stream().mapToInt(Integer::intValue).toArray();
    }

    /** Floating-point B_j (info/tests only), using Math.cos/Math.sin directly. */
    double[][][] blockDouble(int j) {
        double[][] re = new double[m][m], im = new double[m][m];
        for (int r = 0; r < m; r++) re[r][r] += gamma[r].dbl();
        for (int i = 0; i < tRow.length; i++) {
            int e = mod((long) j * tE0[i], n);
            double ang = 2 * Math.PI * e / n, wv = w[tCls[i]].dbl();
            re[tRow[i]][tCol[i]] += wv * Math.cos(ang);
            im[tRow[i]][tCol[i]] += wv * Math.sin(ang);
        }
        return new double[][][]{re, im};
    }
}
