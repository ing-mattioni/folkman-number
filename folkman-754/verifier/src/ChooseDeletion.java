import java.math.BigInteger;
import java.nio.file.Path;
import java.util.*;

/**
 * HEURISTIC (not part of the proof): find a large vertex set D with
 *   slack(D) = 2 SW' - SG' + N' lambda > 0   (condition C4' for G - D).
 * Exact arithmetic: all quantities scaled by L = lcm of denominators to longs (overflow-checked).
 * Search: seeds (single vertex 0, fibres {multiples of n/p} for primes p | n, edges {0,s}, triangles of
 * each class up to multipliers), greedy extension (vertex keeping the largest slack), then local search
 * (add if slack stays > 0, else best improving swap). Best = largest |D|, then largest slack.
 * Usage: java -cp out ChooseDeletion <cert> [maxSeeds]
 */
public final class ChooseDeletion {
    final Cert c; final Induced ind; final long L;
    final long[] ev, tv; // slack change when an edge (by edge class) / triangle (by class) disappears
    final long slack0;
    final boolean[] inD;
    long slack;
    final List<Integer> D = new ArrayList<>();

    ChooseDeletion(Cert c) {
        this.c = c; ind = new Induced(c);
        BigInteger l = c.lambda.den;
        for (Rat x : c.gamma) l = Rat.lcm(l, x.den);
        for (Rat x : c.w) l = Rat.lcm(l, x.den);
        L = l.longValueExact();
        Rat Lr = Rat.of(l, BigInteger.ONE);
        ev = new long[c.m]; tv = new long[c.w.length];
        for (int e = 0; e < c.m; e++) ev[e] = c.gamma[e].sub(c.lambda).mul(Lr).num.longValueExact();
        for (int k = 0; k < tv.length; k++) tv[k] = c.w[k].mul(Rat.of(-2)).mul(Lr).num.longValueExact();
        Rat[] s = ind.stats(new boolean[c.n]);
        slack0 = s[2].mul(Rat.of(2)).sub(s[1]).add(s[0].mul(c.lambda)).mul(Lr).num.longValueExact();
        inD = new boolean[c.n];
        slack = slack0;
    }

    /** slack change when v is added to the current D (v not in D). */
    long delta(int v) {
        long s = 0;
        for (int e : ind.vEdges[v]) { int o = ind.eX[e] == v ? ind.eY[e] : ind.eX[e]; if (!inD[o]) s = Math.addExact(s, ev[ind.eCls[e]]); }
        for (int t : ind.vTris[v]) {
            int a = ind.tX[t], b = ind.tY[t], d = ind.tZ[t];
            if ((a == v || !inD[a]) && (b == v || !inD[b]) && (d == v || !inD[d])) s = Math.addExact(s, tv[ind.tCls[t]]);
        }
        return s;
    }
    void add(int v) { slack += delta(v); inD[v] = true; D.add(v); }
    void remove(int v) { inD[v] = false; D.remove((Integer) v); slack -= delta(v); }
    void reset() { for (int v : D) inD[v] = false; D.clear(); slack = slack0; }

    /** greedy + local search from the current D. */
    void improve() {
        for (int iter = 0; iter < 200; iter++) {
            int bv = -1; long bd = Long.MIN_VALUE;
            for (int v = 0; v < c.n; v++) if (!inD[v]) { long d = delta(v); if (d > bd) { bd = d; bv = v; } }
            if (bv >= 0 && slack + bd > 0) { add(bv); continue; }
            // best improving swap
            long best = slack; int bo = -1, bi = -1;
            for (int d : new ArrayList<>(D)) {
                remove(d);
                for (int v = 0; v < c.n; v++) if (!inD[v] && v != d) { long s = slack + delta(v); if (s > best) { best = s; bo = d; bi = v; } }
                add(d);
            }
            if (bo < 0) return;
            remove(bo); add(bi);
        }
    }

    public static void main(String[] args) throws Exception {
        Cert c = Cert.parse(Path.of(args[0]));
        if (!c.ok()) { System.out.println("certificate errors: " + c.errors); System.exit(1); }
        int maxSeeds = args.length > 1 ? Integer.parseInt(args[1]) : 400;
        ChooseDeletion h = new ChooseDeletion(c);
        int n = c.n;
        System.out.printf(Locale.ROOT, "n=%d, |S|=%d, lambda=%s, L=%d, slack(empty) = %.6f%n", n, c.S.length, c.lambda.dec(7), h.L, h.slack0 / (double) h.L);
        List<int[]> seeds = new ArrayList<>();
        seeds.add(new int[]{0});
        for (int p = 2; p <= n; p++) if (n % p == 0 && isPrime(p) && p <= 40) {
            int[] f = new int[p]; for (int i = 0; i < p; i++) f[i] = i * (n / p); seeds.add(f);
        }
        for (int s : c.Sp) seeds.add(new int[]{0, s});
        Set<Integer> seenCls = new HashSet<>();
        for (int k = 0; k < c.classKey.size(); k++) {
            long key = c.classKey.get(k); int a = c.keyA(key), b = c.keyB(key);
            // skip classes in the orbit of an earlier one under the multipliers
            boolean dup = false;
            for (int u : c.gens) if (seenCls.contains(c.classIdx.get(c.key(Cert.mod((long) u * a, n), Cert.mod((long) u * b, n))))) dup = true;
            seenCls.add(k);
            if (!dup) seeds.add(new int[]{0, a, Cert.mod((long) a + b, n)});
        }
        if (seeds.size() > maxSeeds) seeds = seeds.subList(0, maxSeeds);
        System.out.println("seeds: " + seeds.size());
        List<Integer> best = null; long bestSlack = 0; String bestSeed = "";
        long t0 = System.currentTimeMillis();
        for (int[] seed : seeds) {
            h.reset();
            for (int v : seed) h.add(v);
            if (h.slack <= 0) continue;
            h.improve();
            if (h.slack > 0 && (best == null || h.D.size() > best.size() || (h.D.size() == best.size() && h.slack > bestSlack))) {
                best = new ArrayList<>(h.D); bestSlack = h.slack; bestSeed = Arrays.toString(seed);
                Collections.sort(best);
                System.out.printf(Locale.ROOT, "  new best |D|=%d slack=%.6f D=%s (seed %s, %.1f s)%n", best.size(), bestSlack / (double) h.L, best, bestSeed, (System.currentTimeMillis() - t0) / 1e3);
            }
        }
        StringBuilder sb = new StringBuilder();
        for (int v : best) sb.append(sb.length() == 0 ? "" : ",").append(v);
        System.out.printf(Locale.ROOT, "BEST |D| = %d, slack = %d/%d = %.6f, D = %s%n", best.size(), bestSlack, h.L, bestSlack / (double) h.L, sb);
    }

    static boolean isPrime(int p) { for (int d = 2; (long) d * d <= p; d++) if (p % d == 0) return false; return p >= 2; }
}
