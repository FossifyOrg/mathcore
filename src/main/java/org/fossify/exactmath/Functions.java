package org.fossify.exactmath;

import java.math.BigInteger;

final class Functions {
    private Functions() {}

    private enum Series { EXP, SIN, COS, ATAN, ATANH }

    private static Interval series(Series function, Interval x) {
        boolean trig = function == Series.SIN || function == Series.COS;
        boolean odd = function == Series.ATAN || function == Series.ATANH;
        if (x.magnitude().signum() != 0 && x.height() > (trig ? 0 : -1)) throw new Real.Refine();
        Interval factor = function == Series.EXP ? x : x.multiply(x);
        if (trig || function == Series.ATAN) factor = factor.negate();
        long n = function == Series.EXP || function == Series.COS ? 0 : 1;
        Interval power = n == 0 ? x.integer(1) : x;
        Interval sum = power;
        while (true) {
            EvaluationControl.check();
            power = power.multiply(factor);
            if (!odd) {
                power = power.divide(++n);
                if (trig) power = power.divide(++n);
            } else {
                n += 2;
            }
            Interval term = odd ? power.divide(n) : power;
            if (term.magnitude().signum() == 0) return sum;
            if (term.height() <= sum.height() - x.bits()) {
                // Each subsequent term shrinks by at least half on the reduced domain.
                BigInteger tail = term.magnitude().shiftLeft(1);
                return sum.add(new Interval(tail.negate(), tail, term.exponent(), x.bits()));
            }
            sum = sum.add(term);
        }
    }

    static Interval pi(int bits) {
        int guard = 32 + 2 * (32 - Integer.numberOfLeadingZeros(Math.max(1, bits)));
        int working = Math.addExact(bits, guard);
        BigInteger a = BigInteger.ONE.shiftLeft(working);
        BigInteger b = Real.floorRoot(BigInteger.ONE.shiftLeft(Math.multiplyExact(2, working) - 1), 2);
        BigInteger t = BigInteger.ONE.shiftLeft(working - 2);
        int shift = 0;
        while (true) {
            EvaluationControl.check();
            BigInteger nextA = a.add(b).shiftRight(1);
            BigInteger nextB = Real.floorRoot(a.multiply(b), 2);
            BigInteger diff = a.subtract(nextA);
            t = t.subtract(diff.multiply(diff).shiftRight(working - shift));
            a = nextA;
            b = nextB;
            shift++;
            BigInteger gap = a.subtract(b);
            if (gap.signum() <= 0 || gap.bitLength() <= working - bits / 2 - shift / 2 - 12) {
                BigInteger sum = a.add(b);
                BigInteger pi = sum.multiply(sum).divide(t.shiftLeft(2));
                BigInteger error = BigInteger.valueOf(shift + 2L).shiftLeft(shift + 7)
                        .add(BigInteger.ONE.shiftLeft(guard - 16));
                return new Interval(pi.subtract(error), pi.add(error), -working, bits);
            }
        }
    }

    static Interval exp(Interval x) {
        int halves = Math.max(0, x.height() + 1);
        Interval result = series(Series.EXP, x.shift(-halves));
        for (int i = 0; i < halves; i++) {
            EvaluationControl.check();
            result = result.multiply(result);
        }
        return result;
    }

    static Interval tanh(Interval x) {
        if (x.hi().signum() < 0) return tanh(x.negate()).negate();
        Interval one = x.integer(1);
        if (x.lowerFloor().compareTo(BigInteger.valueOf(x.bits())) >= 0) {
            // 1 - tanh(x) < 2 exp(-2x).
            BigInteger unit = BigInteger.ONE.shiftLeft(x.bits());
            return new Interval(unit.subtract(BigInteger.ONE), unit, -x.bits(), x.bits());
        }
        Interval e = exp(x.shift(1));
        return e.subtract(one).divide(e.add(one));
    }

    private static final Real LN2 = new Real(bits ->
            series(Series.ATANH, Interval.integer(BigInteger.ONE, bits).divide(3)).shift(1));

    static Interval ln(Interval x) {
        if (x.hi().signum() <= 0) throw new ArithmeticException("Nonpositive logarithm");
        if (x.containsZero()) throw new Real.Refine();
        int k = x.height() - 1;
        Interval m = x.shift(-k);
        Interval one = x.integer(1);
        Interval z = m.subtract(one).divide(m.add(one));
        Interval result = series(Series.ATANH, z).shift(1);
        return k == 0 ? result : result.add(LN2.bounds(x.bits()).multiply(x.integer(k)));
    }

    static Interval trig(Real angle, int bits, boolean cosine) {
        // Only quadrant reduction needs the extra bits lost to the integer part.
        int working = Math.addExact(bits, Math.max(0, angle.bounds(bits).height()));
        Interval x = angle.bounds(working);
        Interval halfPi = Real.PI.bounds(working).shift(-1);
        Interval ratio = x.divide(halfPi);
        BigInteger quadrant = ratio.add(x.integer(1).shift(-1)).lowerFloor();
        Interval reduced = x.subtract(halfPi.multiply(Interval.integer(quadrant, x.bits())));
        int phase = (quadrant.intValue() + (cosine ? 1 : 0)) & 3;
        Interval argument = new Interval(reduced.lo(), reduced.hi(), reduced.exponent(), bits);
        Interval value = series((phase & 1) == 0 ? Series.SIN : Series.COS, argument);
        return phase >= 2 ? value.negate() : value;
    }

    static Interval atan(Interval x) {
        for (int i = 0; i < 2; i++) {
            Interval denominator = x.integer(1).add(x.multiply(x).add(x.integer(1)).sqrt());
            x = x.divide(denominator);
        }
        return series(Series.ATAN, x).shift(2);
    }

    static Interval asin(Interval x) {
        Interval one = x.integer(1);
        Interval denominator = one.add(one.subtract(x.multiply(x)).sqrt());
        return atan(x.divide(denominator)).shift(1);
    }
}
