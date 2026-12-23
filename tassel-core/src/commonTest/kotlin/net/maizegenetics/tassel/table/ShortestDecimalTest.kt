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
 *
 * [doubleToString] is the JDK's `Double.toString` on the JVM and [portableDoubleToString] elsewhere
 * (tassel-6#278), so the double tests check both functions: on the JVM that is both paths against
 * the strings JDK 25 printed, and on every other target it is the one path twice.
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
        assertEquals(expected, expected.keys.associateWith { portableDoubleToString(it) })
    }

    /**
     * One table per value class of tassel-6#278, each spelling printed by JDK 25's `Double.toString`. Values are given
     * by their bits, so no target's parser is involved. The smallest subnormals, where Java writes a digit more than it
     * needs, are left to [keepsThePlatformDigitsForTheSmallestSubnormals].
     */
    @Test
    fun writesEveryValueClassAsJavaDoes() {
        val classes = mapOf(
            "signed zero" to mapOf(
                bits(0x0000000000000000uL) to "0.0",
                bits(0x8000000000000000uL) to "-0.0",
            ),
            "subnormals" to mapOf(
                bits(0x0000000000000003uL) to "1.5E-323", // 3 * MIN_VALUE
                bits(0x000FFFFFFFFFFFFFuL) to "2.225073858507201E-308", // the largest
                bits(0x0008000000000000uL) to "1.1125369292536007E-308",
                bits(0x000012688B70E62BuL) to "1.0E-310",
                bits(0x800012688B70E62BuL) to "-1.0E-310",
                bits(0x0000000123456789uL) to "2.414359655E-314",
                bits(0x800ABCDEF0123456uL) to "-1.493271648020669E-308",
                bits(0x000B8C671A49A369uL) to "1.606009390337905E-308",
            ),
            "non-finite" to mapOf(
                Double.NaN to "NaN",
                bits(0x7FF0000000000001uL) to "NaN", // a signalling NaN
                bits(0xFFF8000000000000uL) to "NaN", // a NaN with the sign bit set
                bits(0x7FFFFFFFFFFFFFFFuL) to "NaN",
                Double.POSITIVE_INFINITY to "Infinity",
                Double.NEGATIVE_INFINITY to "-Infinity",
            ),
            "exponent boundaries" to mapOf(
                bits(0x0010000000000000uL) to "2.2250738585072014E-308", // MIN_NORMAL
                bits(0x0010000000000001uL) to "2.225073858507202E-308",
                bits(0x3F50624DD2F1A9FBuL) to "9.999999999999998E-4", // below 0.001, the plain layout's lower bound
                bits(0x3F50624DD2F1A9FDuL) to "0.0010000000000000002",
                bits(0xBF50624DD2F1A9FCuL) to "-0.001",
                bits(0x416312CFFFFFFFFFuL) to "9999999.999999998", // below 1e7, the plain layout's upper bound
                bits(0x416312D000000001uL) to "1.0000000000000002E7",
                bits(0xC16312D000000000uL) to "-1.0E7",
                bits(0x3EE4F8B588E368F1uL) to "1.0E-5",
                bits(0x4480F0CF064DD592uL) to "1.0E22",
                bits(0x44B52D02C7E14AF6uL) to "1.0E23",
                bits(0x4340000000000000uL) to "9.007199254740992E15", // 2^53
                // A power of two's neighbour below is twice as close as the one above.
                bits(0x43B0000000000000uL) to "1.152921504606847E18", // 2^60
                bits(0x43AFFFFFFFFFFFFFuL) to "1.1529215046068468E18",
                bits(0x3C30000000000000uL) to "8.673617379884035E-19", // 2^-60
                bits(0x3FE0000000000000uL) to "0.5",
                bits(0x7FEFFFFFFFFFFFFEuL) to "1.7976931348623155E308",
                bits(0xFFEFFFFFFFFFFFFFuL) to "-1.7976931348623157E308",
            ),
            "adjacent representable values" to mapOf(
                bits(0x3FB9999999999999uL) to "0.09999999999999999",
                bits(0x3FB999999999999AuL) to "0.1",
                bits(0x3FB999999999999BuL) to "0.10000000000000002",
                bits(0x3FEFFFFFFFFFFFFFuL) to "0.9999999999999999",
                bits(0x3FF0000000000001uL) to "1.0000000000000002",
                bits(0x3FD3333333333332uL) to "0.29999999999999993",
                bits(0x3FD3333333333334uL) to "0.30000000000000004", // 0.1 + 0.2
                bits(0x0090000000000001uL) to "5.696189077778437E-306",
            ),
            // java.util.SplittableRandom(278): p-values, F statistics, effects, and raw bits.
            "fixed seed" to mapOf(
                bits(0x3FC47F51BCE76310uL) to "0.16013547633954106",
                bits(0x3FDAAADCAE8F1F82uL) to "0.41667859122070905",
                bits(0x3FD9136F11411C50uL) to "0.391811148500385",
                bits(0x3FEFB3DEAC51A8E6uL) to "0.9907067647557397",
                bits(0x3FEC29AFD4FE0709uL) to "0.8800887260442504",
                bits(0x3FDC802CF665D820uL) to "0.445323219893341",
                bits(0x33218854677394FFuL) to "2.130961938265639E-62",
                bits(0x06D9EAB4DE8C2622uL) to "1.1696225485224958E-275",
                bits(0x0384F90BECCFE1EAuL) to "1.050827469090779E-291",
                bits(0x3D9226CE91C6968BuL) to "4.127193619628486E-12",
                bits(0x08698B8E8314DCC8uL) to "3.8683184179399045E-268",
                bits(0x1B7079791761D28AuL) to "1.626203519142897E-176",
                bits(0x408873B6DABFE3C8uL) to "782.4642844191922",
                bits(0x4082B4366FA0CDC7uL) to "598.52658010128",
                bits(0x4078BDA6DB765FE1uL) to "395.85323663940477",
                bits(0x407A87B27379C3BFuL) to "424.481067157405",
                bits(0xC0361C2018B7D7EDuL) to "-22.109864754565866",
                bits(0x401AA2E33A1E8690uL) to "6.659069927323472",
                bits(0x4026FD8C713B6B08uL) to "11.495212114813981",
                bits(0xC0390F5AD7CF9D72uL) to "-25.05997990435339",
                bits(0x0BCFF03F9E59A603uL) to "8.712599594701311E-252",
                bits(0xEF6C0A9B6A373E9BuL) to "-5.3143107337604774E228",
                bits(0xA736E8A402F486A3uL) to "-8.871625016600213E-120",
                bits(0x1D3319E024BD06C0uL) to "5.061278904871866E-168",
                bits(0x40148697209E9727uL) to "5.131435880355446",
            ),
        )
        for ((name, expected) in classes) {
            // A map keyed by Double would merge the NaNs, so compare in order.
            val values = expected.keys.toList()
            assertEquals(expected.values.toList(), values.map { doubleToString(it) }, name)
            assertEquals(expected.values.toList(), values.map { portableDoubleToString(it) }, name)
        }
    }

    private fun bits(value: ULong): Double = Double.fromBits(value.toLong())

    /** Kotlin/Wasm writes `7668.1141812907445` for the first of these; Java's shortest digits are the rest. */
    @Test
    fun writesTheShortestDigitsWhereThePlatformWritesMore() {
        for (text in listOf("7668.114181290744", "286.41294579060923", "0.6134140471131591", "9.273922540419748E-4")) {
            val value = net.maizegenetics.tassel.association.exactDouble(text)
            assertEquals(text, doubleToString(value), text)
            assertEquals("-$text", doubleToString(-value), "-$text")
            assertEquals(text, portableDoubleToString(value), text)
            assertEquals("-$text", portableDoubleToString(-value), "-$text")
        }
    }

    /**
     * The one place the digits are not Java's off the JVM. For the smallest subnormals, Java writes a digit more
     * than it needs (`1.4E-45` for `Float.MIN_VALUE`, `4.9E-324` for `Double.MIN_VALUE`), while every
     * other target writes the genuinely shortest decimal. Both parse back to the same value, and no
     * analysis produces a number near there, so the layout is what matters and the digits are left
     * to the platform rather than reimplemented. On the JVM the platform's digits are Java's.
     */
    @Test
    fun keepsThePlatformDigitsForTheSmallestSubnormals() {
        assertEquals(Float.MIN_VALUE, floatToString(Float.MIN_VALUE).toFloat())
        assertEquals(Double.MIN_VALUE, doubleToString(Double.MIN_VALUE).toDouble())
        assertEquals(Double.MIN_VALUE, portableDoubleToString(Double.MIN_VALUE).toDouble())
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
