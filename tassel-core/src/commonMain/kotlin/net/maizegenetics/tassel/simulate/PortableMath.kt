package net.maizegenetics.tassel.simulate

/**
 * Natural logarithm and exponential that give the same bits on every target.
 *
 * `kotlin.math.ln` and `exp` call each platform's library (the JVM's `Math`, V8, glibc or Apple's libm), and those may
 * differ in the last bit, which would make a seeded simulation differ between targets. These are transcriptions of
 * fdlibm 5.3's `e_log.c` and `e_exp.c` (the code `java.lang.StrictMath` uses), written with integer operations and
 * IEEE `+`, `-`, `*`, `/` only, so every target computes the same result: `StrictMath.log` and `StrictMath.exp` bit for
 * bit (`PortableMathJvmTest`), within 1 ulp of the exact value.
 *
 * @see java.lang.StrictMath.log
 * @see java.lang.StrictMath.exp
 */
internal object PortableMath {
    private val LN2_HI = Double.fromBits(0x3FE62E42FEE00000L)
    private val LN2_LO = Double.fromBits(0x3DEA39EF35793C76L)
    private val TWO54 = Double.fromBits(0x4350000000000000L)
    private val LG1 = Double.fromBits(0x3FE5555555555593L)
    private val LG2 = Double.fromBits(0x3FD999999997FA04L)
    private val LG3 = Double.fromBits(0x3FD2492494229359L)
    private val LG4 = Double.fromBits(0x3FCC71C51D8E78AFL)
    private val LG5 = Double.fromBits(0x3FC7466496CB03DEL)
    private val LG6 = Double.fromBits(0x3FC39A09D078C69FL)
    private val LG7 = Double.fromBits(0x3FC2F112DF3E5244L)

    private val O_THRESHOLD = Double.fromBits(0x40862E42FEFA39EFL)
    private val U_THRESHOLD = Double.fromBits(0xC0874910D52D3051uL.toLong())
    private val INV_LN2 = Double.fromBits(0x3FF71547652B82FEL)
    private val TWO_M1000 = Double.fromBits(0x0170000000000000L)
    private val P1 = Double.fromBits(0x3FC555555555553EL)
    private val P2 = Double.fromBits(0xBF66C16C16BEBD93uL.toLong())
    private val P3 = Double.fromBits(0x3F11566AAF25DE2CL)
    private val P4 = Double.fromBits(0xBEBBBD41C5D26BF1uL.toLong())
    private val P5 = Double.fromBits(0x3E66376972BEA4D0L)

    /** `log(x)`, as fdlibm's `__ieee754_log`: NaN below 0, `-Infinity` at 0. */
    fun ln(value: Double): Double {
        var x = value
        var hx = highWord(x)
        var k = 0
        if (hx < 0x00100000) {
            // x < 2^-1022: zero, negative, or subnormal.
            if (((hx and 0x7fffffff) or lowWord(x)) == 0) return Double.NEGATIVE_INFINITY
            if (hx < 0) return Double.NaN
            k -= 54
            x *= TWO54
            hx = highWord(x)
        }
        if (hx >= 0x7ff00000) return x + x
        k += (hx shr 20) - 1023
        hx = hx and 0x000fffff
        val i = (hx + 0x95f64) and 0x100000
        x = withHighWord(x, hx or (i xor 0x3ff00000)) // normalize x or x / 2
        k += i shr 20
        val f = x - 1.0
        val dk = k.toDouble()
        if ((0x000fffff and (2 + hx)) < 3) {
            // |f| < 2^-20
            if (f == 0.0) return if (k == 0) 0.0 else dk * LN2_HI + dk * LN2_LO
            val r = f * f * (0.5 - 0.33333333333333333 * f)
            return if (k == 0) f - r else dk * LN2_HI - ((r - dk * LN2_LO) - f)
        }
        val s = f / (2.0 + f)
        val z = s * s
        val w = z * z
        val t1 = w * (LG2 + w * (LG4 + w * LG6))
        val t2 = z * (LG1 + w * (LG3 + w * (LG5 + w * LG7)))
        val r = t2 + t1
        return if (((hx - 0x6147a) or (0x6b851 - hx)) > 0) {
            val hfsq = 0.5 * f * f
            if (k == 0) f - (hfsq - s * (hfsq + r)) else dk * LN2_HI - ((hfsq - (s * (hfsq + r) + dk * LN2_LO)) - f)
        } else {
            if (k == 0) f - s * (f - r) else dk * LN2_HI - ((s * (f - r) - dk * LN2_LO) - f)
        }
    }

    /** `e^x`, as fdlibm's `__ieee754_exp`: `+Infinity` above about 709.78, 0 below about -745.13. */
    fun exp(value: Double): Double {
        var x = value
        val xsb = highWord(x) ushr 31
        val hx = highWord(x) and 0x7fffffff
        if (hx >= 0x40862E42) {
            // |x| >= 709.78..., or not finite
            if (hx >= 0x7ff00000) {
                return when {
                    ((hx and 0xfffff) or lowWord(x)) != 0 -> x + x
                    xsb == 0 -> x
                    else -> 0.0
                }
            }
            if (x > O_THRESHOLD) return Double.POSITIVE_INFINITY
            if (x < U_THRESHOLD) return 0.0
        }
        var hi = 0.0
        var lo = 0.0
        var k = 0
        if (hx > 0x3fd62e42) {
            // |x| > 0.5 ln 2: reduce to x = k ln 2 + r, |r| <= 0.5 ln 2
            if (hx < 0x3FF0A2B2) {
                // and |x| < 1.5 ln 2
                hi = if (xsb == 0) x - LN2_HI else x + LN2_HI
                lo = if (xsb == 0) LN2_LO else -LN2_LO
                k = 1 - xsb - xsb
            } else {
                k = (INV_LN2 * x + (if (xsb == 0) 0.5 else -0.5)).toInt()
                val t = k.toDouble()
                hi = x - t * LN2_HI // exact
                lo = t * LN2_LO
            }
            x = hi - lo
        } else if (hx < 0x3e300000) {
            // |x| < 2^-28
            return 1.0 + x
        }
        val t = x * x
        val c = x - t * (P1 + t * (P2 + t * (P3 + t * (P4 + t * P5))))
        if (k == 0) return 1.0 - ((x * c) / (c - 2.0) - x)
        val y = 1.0 - ((lo - (x * c) / (2.0 - c)) - hi)
        // Add k to y's exponent.
        return if (k >= -1021) {
            Double.fromBits(y.toRawBits() + (k.toLong() shl 52))
        } else {
            Double.fromBits(y.toRawBits() + ((k + 1000).toLong() shl 52)) * TWO_M1000
        }
    }

    private fun highWord(x: Double): Int = (x.toRawBits() ushr 32).toInt()

    private fun lowWord(x: Double): Int = x.toRawBits().toInt()

    private fun withHighWord(x: Double, high: Int): Double =
        Double.fromBits((high.toLong() shl 32) or (x.toRawBits() and 0xFFFFFFFFL))
}
