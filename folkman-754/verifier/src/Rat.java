import java.math.BigDecimal;
import java.math.BigInteger;
import java.math.RoundingMode;

/** Exact rational number num/den, den > 0, gcd(num,den) = 1. */
final class Rat implements Comparable<Rat> {
    static final Rat ZERO = new Rat(BigInteger.ZERO, BigInteger.ONE);
    static final Rat ONE = new Rat(BigInteger.ONE, BigInteger.ONE);
    final BigInteger num, den;

    private Rat(BigInteger n, BigInteger d) { num = n; den = d; }

    static Rat of(BigInteger n, BigInteger d) {
        if (d.signum() == 0) throw new ArithmeticException("zero denominator");
        if (d.signum() < 0) { n = n.negate(); d = d.negate(); }
        BigInteger g = n.gcd(d);
        if (!g.equals(BigInteger.ONE) && g.signum() != 0) { n = n.divide(g); d = d.divide(g); }
        if (n.signum() == 0) d = BigInteger.ONE;
        return new Rat(n, d);
    }
    static Rat of(long n) { return of(BigInteger.valueOf(n), BigInteger.ONE); }
    static Rat of(long n, long d) { return of(BigInteger.valueOf(n), BigInteger.valueOf(d)); }

    /** Parses "p/q", "p", or a decimal like "-15.2" / "1e-3", exactly. */
    static Rat parse(String s) {
        s = s.trim();
        int k = s.indexOf('/');
        if (k >= 0) return of(new BigInteger(s.substring(0, k).trim()), new BigInteger(s.substring(k + 1).trim()));
        BigDecimal b = new BigDecimal(s);
        if (b.scale() >= 0) return of(b.unscaledValue(), BigInteger.TEN.pow(b.scale()));
        return of(b.unscaledValue().multiply(BigInteger.TEN.pow(-b.scale())), BigInteger.ONE);
    }

    Rat add(Rat o) { return of(num.multiply(o.den).add(o.num.multiply(den)), den.multiply(o.den)); }
    Rat sub(Rat o) { return of(num.multiply(o.den).subtract(o.num.multiply(den)), den.multiply(o.den)); }
    Rat mul(Rat o) { return of(num.multiply(o.num), den.multiply(o.den)); }
    Rat mul(long k) { return of(num.multiply(BigInteger.valueOf(k)), den); }
    Rat div(Rat o) { return of(num.multiply(o.den), den.multiply(o.num)); }
    Rat neg() { return new Rat(num.negate(), den); }
    Rat abs() { return num.signum() < 0 ? neg() : this; }
    int signum() { return num.signum(); }
    boolean isInteger() { return den.equals(BigInteger.ONE); }
    Rat max(Rat o) { return compareTo(o) >= 0 ? this : o; }

    public int compareTo(Rat o) { return num.multiply(o.den).compareTo(o.num.multiply(den)); }
    @Override public boolean equals(Object o) { return o instanceof Rat r && num.equals(r.num) && den.equals(r.den); }
    @Override public int hashCode() { return num.hashCode() * 31 + den.hashCode(); }
    @Override public String toString() { return den.equals(BigInteger.ONE) ? num.toString() : num + "/" + den; }
    String dec(int digits) { return new BigDecimal(num).divide(new BigDecimal(den), digits, RoundingMode.HALF_EVEN).toPlainString(); }
    double dbl() { return new BigDecimal(num).divide(new BigDecimal(den), 40, RoundingMode.HALF_EVEN).doubleValue(); }

    static BigInteger lcm(BigInteger a, BigInteger b) { return a.divide(a.gcd(b)).multiply(b); }
}
