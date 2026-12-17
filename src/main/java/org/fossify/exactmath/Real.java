package org.fossify.exactmath;

import java.math.BigDecimal;
import java.math.BigInteger;
import java.math.MathContext;
import java.math.RoundingMode;
import java.util.function.Function;
import java.util.function.IntFunction;

public final class Real {
    private static final double BITS_PER_DIGIT = Math.log(10) / Math.log(2);
    public static final Real ONE = valueOf(1);
    public static final Real PI = new Real(Functions::pi);

    private final IntFunction<Interval> evaluate;
    private volatile Interval cached;

    Real(IntFunction<Interval> evaluate) {
        this.evaluate = evaluate;
    }

    public static Real valueOf(long n) {
        return valueOf(BigInteger.valueOf(n));
    }

    public static Real valueOf(BigInteger n) {
        return new Real(bits -> Interval.integer(n, bits));
    }

    // Integer Newton iteration, starting above the root. Older Android versions lack BigInteger.sqrt().
    public static BigInteger floorRoot(BigInteger n, int degree) {
        if (n.signum() < 0 || degree < 1) throw new IllegalArgumentException();
        if (n.signum() == 0 || degree == 1) return n;
        if (degree >= n.bitLength()) return BigInteger.ONE;
        if (degree == 2) return floorSqrt(n);
        BigInteger d = BigInteger.valueOf(degree);
        BigInteger x = BigInteger.ONE.shiftLeft((n.bitLength() - 1) / degree + 1);
        while (true) {
            EvaluationControl.check();
            BigInteger quotient = n.divide(x.pow(degree - 1));
            if (quotient.compareTo(x) >= 0) return x;
            x = x.multiply(d.subtract(BigInteger.ONE)).add(quotient).divide(d);
        }
    }

    private static BigInteger floorSqrt(BigInteger n) {
        EvaluationControl.check();
        int bitLength = n.bitLength();
        if (bitLength <= 50) return BigInteger.valueOf((long) Math.sqrt(n.doubleValue()));
        int half = (bitLength - 2) >>> 2;
        BigInteger s = floorSqrt(n.shiftRight(half << 1)).shiftLeft(half);
        BigInteger x = s.add(n.divide(s)).shiftRight(1);
        BigInteger remainder = n.subtract(x.multiply(x));
        if (remainder.signum() < 0) return x.subtract(BigInteger.ONE);
        return remainder.compareTo(x.shiftLeft(1)) > 0 ? x.add(BigInteger.ONE) : x;
    }

    Interval bounds(int bits) {
        EvaluationControl.check();
        Interval value = cached;
        if (value != null && value.bits() >= bits) {
            if (value.bits() == bits) return value;
            return new Interval(value.lo(), value.hi(), value.exponent(), bits);
        }
        value = evaluate.apply(bits);
        cached = value;
        return value;
    }

    public Real negate() {
        return new Real(bits -> bounds(bits).negate());
    }

    public Real abs() {
        return new Real(bits -> bounds(bits).abs());
    }

    public Real add(Real other) {
        return new Real(bits -> bounds(bits).add(other.bounds(bits)));
    }

    public Real subtract(Real other) {
        return new Real(bits -> bounds(bits).subtract(other.bounds(bits)));
    }

    public Real multiply(Real other) {
        if (other == ONE) return this;
        if (this == ONE) return other;
        return new Real(bits -> bounds(bits).multiply(other.bounds(bits)));
    }

    public Real inverse() {
        return new Real(bits -> bounds(bits).inverse());
    }

    public Real divide(Real other) {
        if (other == ONE) return this;
        return new Real(bits -> bounds(bits).divide(other.bounds(bits)));
    }

    public Real sqrt() {
        return new Real(bits -> bounds(bits).sqrt());
    }

    public Real ln() {
        return new Real(bits -> Functions.ln(bounds(bits)));
    }

    public Real exp() {
        return new Real(bits -> Functions.exp(bounds(bits)));
    }

    public Real sin() {
        return new Real(bits -> Functions.trig(this, bits, false));
    }

    public Real cos() {
        return new Real(bits -> Functions.trig(this, bits, true));
    }

    public Real asin() {
        return new Real(bits -> Functions.asin(bounds(bits)));
    }

    public Real atan() {
        return new Real(bits -> Functions.atan(bounds(bits)));
    }

    public Real tanh() {
        return new Real(bits -> Functions.tanh(bounds(bits)));
    }

    static final class Refine extends RuntimeException {}

    private <T> T approximate(int bits, Function<Interval, T> decide) {
        while (true) {
            try {
                T result = decide.apply(bounds(bits));
                if (result != null) return result;
            } catch (Refine retry) {
                // An intermediate interval straddled a domain boundary.
            }
            bits = Math.multiplyExact(bits, 2);
        }
    }

    public int signum() {
        return signum(Integer.MIN_VALUE);
    }

    public int signum(int tolerance) {
        return approximate(64, x -> {
            if (x.lo().signum() > 0) return 1;
            if (x.hi().signum() < 0) return -1;
            if (x.magnitude().signum() == 0 || x.height() <= tolerance) return 0;
            return null;
        });
    }

    public int compareTo(Real other) {
        return this == other ? 0 : subtract(other).signum();
    }

    public int compareTo(Real other, int tolerance) {
        return this == other ? 0 : subtract(other).signum(tolerance);
    }

    // Return n such that |value / 2^exponent - n| < 1.
    public BigInteger scaledInteger(int exponent) {
        return approximate(64, x -> {
            int shift = Math.subtractExact(x.exponent(), exponent);
            BigInteger lowerCeil = x.lo().negate().shiftLeft(shift).negate();
            BigInteger upperFloor = x.hi().shiftLeft(shift);
            return upperFloor.compareTo(lowerCeil) <= 0 ? upperFloor : null;
        });
    }

    public BigDecimal toDecimal(MathContext context, int zeroDigits) {
        int zeroBits = (int) Math.ceil(zeroDigits * BITS_PER_DIGIT);
        int targetBits = (int) Math.ceil(context.getPrecision() * BITS_PER_DIGIT);
        int initialBits = Math.addExact(targetBits, 24);
        int tieBits = Math.addExact(targetBits, 128);
        return approximate(initialBits, x -> {
            if (x.containsZero()) {
                if (x.magnitude().signum() == 0 || x.height() <= -zeroBits) return BigDecimal.ZERO;
                return null;
            }
            BigDecimal lower = decimal(x.lo(), x.exponent(), context);
            BigDecimal upper = decimal(x.hi(), x.exponent(), context);
            if (lower.compareTo(upper) == 0) return lower;
            int widthBits = x.hi().subtract(x.lo()).bitLength();
            if (Math.addExact(x.exponent(), widthBits) <= Math.subtractExact(x.height(), tieBits)) {
                MathContext extended = new MathContext(context.getPrecision() + 1, RoundingMode.HALF_EVEN);
                return decimal(x.lo().add(x.hi()), Math.subtractExact(x.exponent(), 1), extended).round(context);
            }
            return null;
        });
    }

    private static BigDecimal decimal(BigInteger n, int exponent, MathContext context) {
        if (exponent >= 0) return new BigDecimal(n.shiftLeft(exponent), context);
        return new BigDecimal(n).divide(new BigDecimal(BigInteger.ONE.shiftLeft(-exponent)), context);
    }

    public double doubleValue() {
        return toDecimal(MathContext.DECIMAL128, 325).doubleValue();
    }

    @Override
    public String toString() {
        return toDecimal(MathContext.DECIMAL128, 325).toString();
    }
}
