package net.maizegenetics.tassel.table

import kotlin.math.abs
import kotlin.math.pow
import kotlin.random.Random
import kotlin.test.Test
import kotlin.test.assertEquals

/**
 * [floatToString] and [doubleToString] against Java's `Float.toString` and `Double.toString`, which
 * is how TASSEL 5 spells distance-matrix cells and quantitative annotations. The expected strings
 * were printed by a JVM; Kotlin itself only agrees on the JVM, so this test is what keeps the other
 * targets honest.
 */
class ShortestDecimalTest {
    @Test
    fun writesFloatsAsJavaDoes() {
        val expected = mapOf(
            1.7978103f to "1.7978103",
            0.03960289f to "0.03960289",
            -0.008272289f to "-0.008272289",
            -3.1861675e-4f to "-3.1861675E-4",
            3.1348677e-6f to "3.1348677E-6",
            8.1197644e-4f to "8.1197644E-4",
            0.0f to "0.0",
            -0.0f to "-0.0",
            1.0f to "1.0",
            -1.0f to "-1.0",
            100.0f to "100.0",
            0.1f to "0.1",
            1.0e-3f to "0.001",
            9.99e-4f to "9.99E-4",
            9999999.0f to "9999999.0",
            1.0e7f to "1.0E7",
            1.23456e10f to "1.23456E10",
            Float.MAX_VALUE to "3.4028235E38",
            Float.NaN to "NaN",
            Float.POSITIVE_INFINITY to "Infinity",
            Float.NEGATIVE_INFINITY to "-Infinity",
        )
        assertEquals(expected, expected.keys.associateWith { floatToString(it) })
    }

    @Test
    fun writesDoublesAsJavaDoes() {
        val expected = mapOf(
            918.7297856754799 to "918.7297856754799",
            0.0 to "0.0",
            -0.0 to "-0.0",
            1.0 to "1.0",
            0.001 to "0.001",
            9.99e-4 to "9.99E-4",
            9999999.0 to "9999999.0",
            1.0e7 to "1.0E7",
            1.0 / 3.0 to "0.3333333333333333",
            Double.MAX_VALUE to "1.7976931348623157E308",
            Double.NaN to "NaN",
            Double.POSITIVE_INFINITY to "Infinity",
            Double.NEGATIVE_INFINITY to "-Infinity",
        )
        assertEquals(expected, expected.keys.associateWith { doubleToString(it) })
    }

    /**
     * The one place the digits are not Java's. For the smallest subnormals, Java writes a digit more
     * than it needs (`1.4E-45` for `Float.MIN_VALUE`, `4.9E-324` for `Double.MIN_VALUE`), while every
     * other target writes the genuinely shortest decimal. Both parse back to the same value, and no
     * analysis produces a number near there, so the layout is what matters and the digits are left
     * to the platform rather than reimplemented.
     */
    /** Kotlin/Wasm writes `7668.1141812907445` for the first of these; Java's shortest digits are the rest. */
    @Test
    fun writesTheShortestDigitsWhereThePlatformWritesMore() {
        for (text in listOf("7668.114181290744", "286.41294579060923", "0.6134140471131591", "9.273922540419748E-4")) {
            val value = net.maizegenetics.tassel.association.exactDouble(text)
            assertEquals(text, doubleToString(value), text)
            assertEquals("-$text", doubleToString(-value), "-$text")
        }
    }

    @Test
    fun keepsThePlatformDigitsForTheSmallestSubnormals() {
        assertEquals(Float.MIN_VALUE, floatToString(Float.MIN_VALUE).toFloat())
        assertEquals(Double.MIN_VALUE, doubleToString(Double.MIN_VALUE).toDouble())
    }

    /**
     * The bisection for the fewest digits (tassel-6#209) against the search it replaced, which tried every length from
     * one up. Each value is searched from its platform digits and from its 17-digit spelling, which is longer than the
     * shortest for nearly every value, so the bisection runs on every target and not only where the platform writes
     * extra digits. Short decimals, such as `0.4371`, are the values whose fewest digits are far below 17.
     */
    @Test
    fun findsTheDigitsTheSearchOfEveryLengthFinds() {
        val random = Random(209)
        repeat(3000) {
            val value = when (it % 3) {
                0 -> Double.fromBits(random.nextLong())
                1 -> random.nextInt(1, 1_000_000) / 10.0.pow(random.nextInt(0, 12)) * (if (it % 2 == 0) 1 else -1)
                else -> random.nextDouble()
            }
            if (value.isNaN() || value.isInfinite() || value == 0.0) return@repeat
            for (platform in listOf(value.toString(), seventeenDigits(value))) {
                assertEquals(
                    searchEveryLength(value, platform),
                    shortestRoundTrip(value, platform),
                    "$value from $platform",
                )
            }
        }
    }

    private fun seventeenDigits(value: Double): String {
        val nearest = DoubleFormat.significantDigits(abs(value), 17).first()
        val sign = if (value < 0.0) "-" else ""
        return sign + nearest.digits[0] + "." + nearest.digits.drop(1).ifEmpty { "0" } + "E" + nearest.power
    }

    /** The search before tassel-6#209. */
    private fun searchEveryLength(value: Double, platform: String): String {
        val mantissa = platform.trimStart('-').substringBefore('e').substringBefore('E')
        val significant = mantissa.replace(".", "").trim('0').length
        if (significant <= 15) return platform
        val sign = if (value < 0.0) "-" else ""
        for (count in 1 until significant) {
            for (candidate in DoubleFormat.significantDigits(abs(value), count)) {
                val digits = candidate.digits
                if (!readsBackAs(value, digits.toLong(), candidate.power - digits.length + 1)) continue
                return sign + digits[0] + "." + digits.drop(1).ifEmpty { "0" } + "E" + candidate.power
            }
        }
        return platform
    }

    @Test
    fun everyFormattedFloatParsesBackToItself() {
        var bits = 1
        repeat(2000) {
            bits = bits * 1664525 + 1013904223
            val value = Float.fromBits(bits)
            if (!value.isNaN() && !value.isInfinite()) {
                assertEquals(value, floatToString(value).toFloat(), "round trip of $value")
            }
        }
    }
}
