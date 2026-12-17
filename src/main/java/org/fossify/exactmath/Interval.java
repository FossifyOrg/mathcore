package org.fossify.exactmath;

import java.math.BigInteger;

import static java.math.BigInteger.ONE;
import static java.math.BigInteger.ZERO;

// Both endpoints are integers in units of 2^exponent. Round outwards, including for negative values.
record Interval(BigInteger lo, BigInteger hi, int exponent, int bits) {
    private static final int ZERO_TOLERANCE_BITS = -3655;

    Interval {
        int drop = Math.max(lo.abs().bitLength(), hi.abs().bitLength()) - bits;
        if (drop > 0) {
            lo = lo.shiftRight(drop);
            hi = hi.negate().shiftRight(drop).negate();
            exponent = Math.addExact(exponent, drop);
        }
    }

    static Interval integer(BigInteger n, int bits) {
        return new Interval(n, n, 0, bits);
    }

    Interval integer(long n) {
        return integer(BigInteger.valueOf(n), bits);
    }

    BigInteger magnitude() {
        return lo.abs().max(hi.abs());
    }

    int height() {
        return magnitude().signum() == 0 ? 0 : Math.addExact(exponent, magnitude().bitLength());
    }

    BigInteger lowerFloor() {
        return lo.shiftLeft(exponent);
    }

    boolean containsZero() {
        return lo.signum() <= 0 && hi.signum() >= 0;
    }

    Interval shift(int n) {
        return new Interval(lo, hi, Math.addExact(exponent, n), bits);
    }

    Interval negate() {
        return new Interval(hi.negate(), lo.negate(), exponent, bits);
    }

    Interval abs() {
        if (lo.signum() >= 0) return this;
        if (hi.signum() <= 0) return negate();
        return new Interval(ZERO, magnitude(), exponent, bits);
    }

    Interval add(Interval other) {
        if (magnitude().signum() == 0) return other;
        if (other.magnitude().signum() == 0) return this;
        int unit = Math.max(Math.min(exponent, other.exponent),
                Math.subtractExact(Math.max(height(), other.height()), bits));
        int a = Math.subtractExact(exponent, unit);
        int b = Math.subtractExact(other.exponent, unit);
        return new Interval(lo.shiftLeft(a).add(other.lo.shiftLeft(b)),
                hi.negate().shiftLeft(a).add(other.hi.negate().shiftLeft(b)).negate(), unit, bits);
    }

    Interval subtract(Interval other) {
        return add(other.negate());
    }

    Interval multiply(Interval other) {
        int exp = Math.addExact(exponent, other.exponent);
        if (lo.signum() >= 0) {
            if (other.lo.signum() >= 0) return new Interval(lo.multiply(other.lo), hi.multiply(other.hi), exp, bits);
            if (other.hi.signum() <= 0) return new Interval(hi.multiply(other.lo), lo.multiply(other.hi), exp, bits);
            return new Interval(hi.multiply(other.lo), hi.multiply(other.hi), exp, bits);
        }
        if (hi.signum() <= 0) {
            if (other.hi.signum() <= 0) return new Interval(hi.multiply(other.hi), lo.multiply(other.lo), exp, bits);
            if (other.lo.signum() >= 0) return new Interval(lo.multiply(other.hi), hi.multiply(other.lo), exp, bits);
            return new Interval(lo.multiply(other.hi), lo.multiply(other.lo), exp, bits);
        }
        if (other.lo.signum() >= 0) return new Interval(lo.multiply(other.hi), hi.multiply(other.hi), exp, bits);
        if (other.hi.signum() <= 0) return new Interval(hi.multiply(other.lo), lo.multiply(other.lo), exp, bits);
        BigInteger a = lo.multiply(other.lo);
        BigInteger b = lo.multiply(other.hi);
        BigInteger c = hi.multiply(other.lo);
        BigInteger d = hi.multiply(other.hi);
        return new Interval(a.min(b).min(c).min(d), a.max(b).max(c).max(d), exp, bits);
    }

    Interval divide(long divisor) {
        BigInteger n = BigInteger.valueOf(divisor);
        int extra = Math.addExact(Math.subtractExact(bits, magnitude().bitLength()), n.bitLength());
        return new Interval(floor(lo.shiftLeft(extra), n), floor(hi.negate().shiftLeft(extra), n).negate(),
                Math.subtractExact(exponent, extra), bits);
    }

    private static BigInteger floor(BigInteger x, BigInteger positive) {
        BigInteger[] qr = x.divideAndRemainder(positive);
        return qr[1].signum() < 0 ? qr[0].subtract(ONE) : qr[0];
    }

    Interval inverse() {
        if (magnitude().signum() == 0) throw new ArithmeticException("Division by zero");
        if (containsZero()) throw new Real.Refine();
        if (hi.signum() < 0) return negate().inverse().negate();
        int shift = Math.addExact(bits, hi.bitLength());
        BigInteger numerator = ONE.shiftLeft(shift);
        return new Interval(numerator.divide(hi), numerator.subtract(ONE).divide(lo).add(ONE),
                Math.subtractExact(Math.negateExact(shift), exponent), bits);
    }

    Interval divide(Interval other) {
        return multiply(other.inverse());
    }

    Interval sqrt() {
        if (hi.signum() < 0) throw new ArithmeticException("Negative square root");
        BigInteger low = lo;
        if (low.signum() < 0) {
            if (height() > ZERO_TOLERANCE_BITS) throw new Real.Refine();
            low = ZERO;
        }
        int shift = Math.subtractExact(Math.multiplyExact(2, bits), hi.bitLength());
        if (((exponent ^ shift) & 1) != 0) shift = Math.addExact(shift, 1);
        BigInteger lower = Real.floorRoot(low.shiftLeft(shift), 2);
        BigInteger high = hi.shiftLeft(shift);
        BigInteger upper;
        if (low.equals(hi)) {
            upper = lower.multiply(lower).equals(high) ? lower : lower.add(ONE);
        } else if (lower.signum() > 0 && hi.subtract(low).bitLength() <= bits / 2) {
            BigInteger remainder = high.subtract(lower.multiply(lower));
            BigInteger twoLower = lower.shiftLeft(1);
            upper = lower.add(remainder.add(twoLower).subtract(ONE).divide(twoLower));
        } else {
            upper = Real.floorRoot(high, 2);
            if (!upper.multiply(upper).equals(high)) upper = upper.add(ONE);
        }
        return new Interval(lower, upper, Math.subtractExact(exponent, shift) / 2, bits);
    }
}
