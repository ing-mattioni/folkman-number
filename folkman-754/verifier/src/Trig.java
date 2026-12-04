import java.math.BigDecimal;
import java.math.BigInteger;
import java.math.RoundingMode;

/**
 * Rigorous rational enclosures of cos(2 pi k/n), sin(2 pi k/n), k = 0..n-1.
 * Output: integers C[k], S[k] with c_k = C[k]/10^OUT, s_k = S[k]/10^OUT and
 *   |c_k - cos(2 pi k/n)| <= deltaProven,  |s_k - sin(2 pi k/n)| <= deltaProven,
 * where deltaProven is an explicit upper bound computed below and asserted <= 10^-30.
 *
 * ERROR ANALYSIS (u := 10^-W, W = working number of decimal places).
 * All quantities are BigDecimals at scale W. Additions, subtractions and multiplications
 * by integers are EXACT. The only inexact operation is div(a,b) = a/b rounded HALF_EVEN to
 * scale W, whose error is <= u/2 <= u. Products X*Y of two BigDecimals are exact; they are
 * only ever followed by one div().
 *
 * (1) arctan(1/q), q in {5, 239}:  arctan(1/q) = sum_k (-1)^k t_k/(2k+1), t_k = q^-(2k+1).
 *     T_0 = div(1,q), T_k = div(T_{k-1}, q^2). Error e_k := |T_k - t_k| satisfies
 *     e_0 <= u/2, e_k <= e_{k-1}/q^2 + u/2, hence e_k <= (u/2)/(1-1/25) < u.
 *     term_k = div(T_k, 2k+1): |term_k - t_k/(2k+1)| <= e_k/(2k+1) + u/2 < 2u; we charge 3u.
 *     We stop after index K as soon as q^(2K+3) >= 10^W; the alternating series with
 *     decreasing terms has remainder <= t_{K+1}/(2K+3) <= q^-(2K+3) <= u.
 *     So err(arctan) <= 3u (K+1) + u.
 * (2) pi = 16 arctan(1/5) - 4 arctan(1/239) (Machin), combination exact:
 *     errPi <= 16 err5 + 4 err239.
 * (3) For 1 <= k <= (n-1)/2: X_k = div(2k*P, n). True x_k = 2 pi k/n. Since 2k/n < 1,
 *     |X_k - x_k| <= (2k/n) errPi + u/2 <= errPi + u. Also 0 <= X_k <= 4 (asserted).
 * (4) Taylor at X (exact rational): tau_i = X^i/i!. Computed term_0 = 1 (exact),
 *     term_i = div(term_{i-1} * X, i). Error eps_i <= eps_{i-1} |X|/i + u/2 <= (4/i) eps_{i-1} + u.
 *     eps_1<=u, eps_2<=3u, eps_3<=5u, eps_4<=6u, and for i>=5: eps_i <= 0.8*6u + u <= 6u.
 *     So eps_i <= 6u for all i. cos~ = sum_{i even <= NT} (+-) term_i, sin~ = sum_{i odd <= NT}:
 *     rounding error <= 6u (NT+1) each. Truncation (Lagrange remainder, |derivatives| <= 1):
 *     |R| <= |X|^(NT+1)/(NT+1)! <= 4^(NT+1)/(NT+1)! <= u by the choice of NT (checked exactly).
 *     |cos X - cos x| <= |X - x| (1-Lipschitz), same for sin.
 *     Total before output rounding: 6u(NT+1) + u + errPi + u.
 * (5) Output rounding to OUT decimals (HALF_EVEN): + (1/2) 10^-OUT.
 * (6) k = 0: c=1, s=0 exactly. k > (n-1)/2: c_k := c_{n-k}, s_k := -s_{n-k}; exact identities
 *     cos(2pi(n-k)/n) = cos(2pi k/n), sin(2pi(n-k)/n) = -sin(2pi k/n), so the same bound holds.
 * deltaProven is computed from (1)-(5) as an exact decimal (all bounds are upper bounds).
 */
final class Trig {
    static final int W = 80;     // working decimal places
    static final int OUT = 32;   // output decimal places
    static final BigDecimal U = BigDecimal.ONE.movePointLeft(W);
    static final BigDecimal DELTA = BigDecimal.ONE.movePointLeft(30);
    static final BigInteger SCALE = BigInteger.TEN.pow(OUT);

    final int n;
    final BigInteger[] C, S;
    final BigDecimal deltaProven;

    private static BigDecimal div(BigDecimal a, BigDecimal b) { return a.divide(b, W, RoundingMode.HALF_EVEN); }

    /** returns {arctan(1/q) approx, error bound} */
    static BigDecimal[] arctanInv(int q) {
        BigDecimal Q = BigDecimal.valueOf(q), Q2 = BigDecimal.valueOf((long) q * q);
        BigInteger q2 = BigInteger.valueOf((long) q * q), tenW = BigInteger.TEN.pow(W);
        BigInteger qpow = BigInteger.valueOf(q); // q^(2k+1)
        BigDecimal T = div(BigDecimal.ONE, Q);
        BigDecimal sum = BigDecimal.ZERO.setScale(W), err = BigDecimal.ZERO;
        BigDecimal threeU = U.multiply(BigDecimal.valueOf(3));
        for (int k = 0; ; k++) {
            BigDecimal term = div(T, BigDecimal.valueOf(2L * k + 1));
            sum = (k % 2 == 0) ? sum.add(term) : sum.subtract(term);
            err = err.add(threeU);
            qpow = qpow.multiply(q2); // q^(2k+3)
            if (qpow.compareTo(tenW) >= 0) { err = err.add(U); break; }
            T = div(T, Q2);
        }
        return new BigDecimal[]{sum, err};
    }

    static BigDecimal[] pi() {
        BigDecimal[] a5 = arctanInv(5), a239 = arctanInv(239);
        BigDecimal p = a5[0].multiply(BigDecimal.valueOf(16)).subtract(a239[0].multiply(BigDecimal.valueOf(4)));
        BigDecimal e = a5[1].multiply(BigDecimal.valueOf(16)).add(a239[1].multiply(BigDecimal.valueOf(4)));
        return new BigDecimal[]{p, e};
    }

    Trig(int n) {
        this.n = n;
        C = new BigInteger[n]; S = new BigInteger[n];
        BigDecimal[] pe = pi();
        BigDecimal P = pe[0], errPi = pe[1];
        // NT: smallest with 4^(NT+1) * 10^W <= (NT+1)!
        int NT = 1;
        BigInteger fact = BigInteger.TWO; // (NT+1)!
        BigInteger tenW = BigInteger.TEN.pow(W);
        while (BigInteger.valueOf(4).pow(NT + 1).multiply(tenW).compareTo(fact) > 0) { NT++; fact = fact.multiply(BigInteger.valueOf(NT + 1)); }
        BigDecimal bound = U.multiply(BigDecimal.valueOf(6L * (NT + 1)))  // rounding of Taylor sum
                .add(U)                                                   // truncation
                .add(errPi).add(U)                                        // angle error
                .add(BigDecimal.ONE.movePointLeft(OUT).divide(BigDecimal.valueOf(2))); // output rounding
        deltaProven = bound;
        if (deltaProven.compareTo(DELTA) > 0) throw new IllegalStateException("trig error bound too large: " + deltaProven);
        BigDecimal four = BigDecimal.valueOf(4), nn = BigDecimal.valueOf(n);
        C[0] = SCALE; S[0] = BigInteger.ZERO;
        for (int k = 1; k <= (n - 1) / 2; k++) {
            BigDecimal X = div(P.multiply(BigDecimal.valueOf(2L * k)), nn);
            if (X.signum() < 0 || X.compareTo(four) > 0) throw new IllegalStateException("angle out of range");
            BigDecimal term = BigDecimal.ONE.setScale(W);
            BigDecimal cs = BigDecimal.ONE.setScale(W), sn = BigDecimal.ZERO.setScale(W);
            for (int i = 1; i <= NT; i++) {
                term = div(term.multiply(X), BigDecimal.valueOf(i));
                switch (i % 4) {
                    case 1 -> sn = sn.add(term);
                    case 2 -> cs = cs.subtract(term);
                    case 3 -> sn = sn.subtract(term);
                    default -> cs = cs.add(term);
                }
            }
            C[k] = cs.setScale(OUT, RoundingMode.HALF_EVEN).unscaledValue();
            S[k] = sn.setScale(OUT, RoundingMode.HALF_EVEN).unscaledValue();
            C[n - k] = C[k];
            S[n - k] = S[k].negate();
        }
    }

    /** Sanity checks (not part of the proof): c^2+s^2 within 3 delta of 1; symmetry; addition formula within 6 delta. */
    String sanity() {
        BigInteger sc2 = SCALE.multiply(SCALE);
        // delta in units of 10^-2*OUT : 10^-30 * 10^64 = 10^34
        BigInteger d2 = BigInteger.TEN.pow(2 * OUT - 30);
        BigInteger maxDev = BigInteger.ZERO, maxAdd = BigInteger.ZERO;
        for (int k = 0; k < n; k++) {
            BigInteger dev = C[k].multiply(C[k]).add(S[k].multiply(S[k])).subtract(sc2).abs();
            if (dev.compareTo(d2.multiply(BigInteger.valueOf(3))) > 0) throw new IllegalStateException("c^2+s^2 check failed at k=" + k);
            maxDev = maxDev.max(dev);
            if (!C[k].equals(C[(n - k) % n]) || !S[k].equals(S[(n - k) % n].negate())) throw new IllegalStateException("symmetry failed");
            int k1 = (k + 1) % n; // cos(x+y) = cos x cos y - sin x sin y with y = 2pi/n
            BigInteger cAdd = C[k].multiply(C[1]).subtract(S[k].multiply(S[1])).subtract(C[k1].multiply(SCALE)).abs();
            BigInteger sAdd = S[k].multiply(C[1]).add(C[k].multiply(S[1])).subtract(S[k1].multiply(SCALE)).abs();
            BigInteger a = cAdd.max(sAdd);
            if (a.compareTo(d2.multiply(BigInteger.valueOf(6))) > 0) throw new IllegalStateException("addition formula failed at k=" + k);
            maxAdd = maxAdd.max(a);
        }
        return "max|c^2+s^2-1| = " + new BigDecimal(maxDev, 2 * OUT).round(new java.math.MathContext(3)).toString()
                + ", max addition-formula defect = " + new BigDecimal(maxAdd, 2 * OUT).round(new java.math.MathContext(3)).toString();
    }
}
