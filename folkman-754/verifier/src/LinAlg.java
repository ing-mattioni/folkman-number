import java.math.BigInteger;
import java.util.Arrays;

/** Exact Bareiss elimination over Z[i] and a floating-point Jacobi eigen-solver (info only). */
final class LinAlg {

    /**
     * Fraction-free (Bareiss) elimination without pivoting on a Hermitian matrix over Z[i]
     * given by (re, im); arrays are overwritten (only the upper triangle j >= i is used/updated:
     * the Bareiss update of a Hermitian matrix stays Hermitian, a_ik = conj(a_ki)).
     * The k-th pivot equals the (k+1)-th leading principal minor. minors[k] receives it.
     * Returns -1 if all m leading minors are > 0 (positive definite by Sylvester), else the
     * 0-based index of the first leading minor that is <= 0 (elimination stops there).
     * Throws if a pivot has nonzero imaginary part or a division is inexact.
     */
    static int hermitianBareiss(BigInteger[][] re, BigInteger[][] im, BigInteger[] minors) {
        int m = re.length;
        BigInteger prev = BigInteger.ONE;
        for (int k = 0; k < m; k++) {
            if (im[k][k].signum() != 0) throw new IllegalStateException("pivot " + k + " not real");
            BigInteger p = re[k][k];
            if (minors != null) minors[k] = p;
            if (p.signum() <= 0) return k;
            BigInteger[] rk = re[k], ik = im[k];
            for (int i = k + 1; i < m; i++) {
                BigInteger xr = rk[i], xi = ik[i]; // a_ki ; a_ik = conj(a_ki) = xr - i xi
                BigInteger[] ri = re[i], ii = im[i];
                for (int j = i; j < m; j++) {
                    BigInteger yr = rk[j], yi = ik[j]; // a_kj
                    // conj(x)*y = (xr yr + xi yi) + i (xr yi - xi yr)
                    BigInteger nr = p.multiply(ri[j]).subtract(xr.multiply(yr).add(xi.multiply(yi)));
                    BigInteger ni = p.multiply(ii[j]).subtract(xr.multiply(yi).subtract(xi.multiply(yr)));
                    BigInteger[] qr = nr.divideAndRemainder(prev), qi = ni.divideAndRemainder(prev);
                    if (qr[1].signum() != 0 || qi[1].signum() != 0) throw new IllegalStateException("inexact Bareiss division");
                    ri[j] = qr[0]; ii[j] = qi[0];
                }
            }
            prev = p;
        }
        return -1;
    }

    /** Exact determinant over Z[i] by Laplace expansion (tests only, small sizes). Returns {re, im}. */
    static BigInteger[] det(BigInteger[][] re, BigInteger[][] im, int size) {
        int[] cols = new int[size];
        for (int i = 0; i < size; i++) cols[i] = i;
        return detRec(re, im, 0, cols);
    }
    private static BigInteger[] detRec(BigInteger[][] re, BigInteger[][] im, int row, int[] cols) {
        if (cols.length == 0) return new BigInteger[]{BigInteger.ONE, BigInteger.ZERO};
        BigInteger sr = BigInteger.ZERO, si = BigInteger.ZERO;
        for (int t = 0; t < cols.length; t++) {
            int c = cols[t];
            int[] rest = new int[cols.length - 1];
            for (int u = 0, v = 0; u < cols.length; u++) if (u != t) rest[v++] = cols[u];
            BigInteger[] d = detRec(re, im, row + 1, rest);
            BigInteger ar = re[row][c], ai = im[row][c];
            BigInteger pr = ar.multiply(d[0]).subtract(ai.multiply(d[1]));
            BigInteger pi = ar.multiply(d[1]).add(ai.multiply(d[0]));
            if (t % 2 == 0) { sr = sr.add(pr); si = si.add(pi); } else { sr = sr.subtract(pr); si = si.subtract(pi); }
        }
        return new BigInteger[]{sr, si};
    }

    /** Eigenvalues (ascending) of a real symmetric matrix, cyclic Jacobi. Floating point, info only. */
    static double[] jacobi(double[][] a0) {
        int n = a0.length;
        double[][] a = new double[n][];
        for (int i = 0; i < n; i++) a[i] = a0[i].clone();
        double fro = 0;
        for (double[] r : a) for (double x : r) fro += x * x;
        for (int sweep = 0; sweep < 100; sweep++) {
            double off = 0;
            for (int p = 0; p < n; p++) for (int q = p + 1; q < n; q++) off += a[p][q] * a[p][q];
            if (off <= 1e-30 * Math.max(fro, 1e-300)) break;
            for (int p = 0; p < n; p++) for (int q = p + 1; q < n; q++) {
                double apq = a[p][q];
                if (apq == 0) continue;
                double theta = (a[q][q] - a[p][p]) / (2 * apq);
                double t = Math.signum(theta) / (Math.abs(theta) + Math.sqrt(theta * theta + 1));
                if (theta == 0) t = 1;
                double c = 1 / Math.sqrt(t * t + 1), s = t * c;
                for (int k = 0; k < n; k++) { double akp = a[k][p], akq = a[k][q]; a[k][p] = c * akp - s * akq; a[k][q] = s * akp + c * akq; }
                double[] rp = a[p], rq = a[q];
                for (int k = 0; k < n; k++) { double apk = rp[k], aqk = rq[k]; rp[k] = c * apk - s * aqk; rq[k] = s * apk + c * aqk; }
                a[p][q] = 0; a[q][p] = 0;
            }
        }
        double[] ev = new double[n];
        for (int i = 0; i < n; i++) ev[i] = a[i][i];
        Arrays.sort(ev);
        return ev;
    }

    /** Eigenvalues (ascending, each once) of a complex Hermitian matrix via the real 2m x 2m embedding. */
    static double[] hermEig(double[][] re, double[][] im) {
        int m = re.length;
        double[][] e = new double[2 * m][2 * m];
        for (int i = 0; i < m; i++) for (int j = 0; j < m; j++) {
            e[i][j] = re[i][j]; e[i + m][j + m] = re[i][j];
            e[i][j + m] = -im[i][j]; e[i + m][j] = im[i][j];
        }
        double[] ev = jacobi(e), out = new double[m];
        for (int i = 0; i < m; i++) out[i] = ev[2 * i]; // each eigenvalue appears twice
        return out;
    }
}
