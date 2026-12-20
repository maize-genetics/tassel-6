package net.maizegenetics.tassel.table

import kotlin.math.nextDown
import kotlin.math.nextUp
import kotlin.math.pow
import kotlin.random.Random
import kotlin.test.Test
import kotlin.test.assertEquals
import kotlin.test.fail

/**
 * [floatToString] and [doubleToString] against the JVM's own `Float.toString` and `Double.toString`,
 * which are what TASSEL 5 wrote the goldens with.
 *
 * On the JVM, [doubleToString] is the JDK's `Double.toString` (tassel-6#278), so the double tests
 * here are about [portableDoubleToString]: the path every other target takes, and the JVM's own
 * before tassel-6#278. Each value class of tassel-6#278 is swept, and the JDK's spelling, the JVM's
 * [doubleToString], and [portableDoubleToString] must be the same string for every value. If they
 * ever differ, the JDK path is not a drop-in for the portable one.
 */
class ShortestDecimalJvmTest {
    @Test
    fun agreesWithJavaOverRandomFloats() {
        val random = Random(20261104)
        repeat(VALUES) {
            val value = Float.fromBits(random.nextInt())
            if (!value.isNaN() && !value.isInfinite()) {
                assertEquals(java.lang.Float.toString(value), floatToString(value))
            }
        }
    }

    @Test
    fun agreesWithJavaOverRandomDoubles() {
        val random = Random(20261104)
        val checked = sweep {
            repeat(VALUES) { add(Double.fromBits(random.nextLong())) }
        }
        assertEquals(2 * VALUES, checked)
    }

    @Test
    fun agreesWithJavaOnEveryKinshipGoldenValue() {
        var bits = 1
        val doubles = DoubleArray(VALUES)
        repeat(VALUES) {
            // Values the size of a kinship coefficient, where the plain and scientific forms meet.
            bits = bits * 1664525 + 1013904223
            val value = (bits % 4_000_000) / 1_000_000.0f
            assertEquals(java.lang.Float.toString(value), floatToString(value))
            doubles[it] = value.toDouble()
        }
        sweep { doubles.forEach { add(it) } }
    }

    /** What reports hold: p-values down to the smallest double, test statistics, effects, and short decimals. */
    @Test
    fun agreesWithJavaOnReportValues() {
        val random = Random(278)
        sweep {
            repeat(VALUES / 4) {
                add(random.nextDouble())
                add(10.0.pow(-random.nextDouble(0.0, 323.0)))
                add(random.nextDouble(0.0, 1000.0))
                add(random.nextDouble(-50.0, 50.0))
                add(random.nextInt(1, 1_000_000) / 10.0.pow(random.nextInt(0, 12)))
                add(random.nextInt(0, 100_000).toDouble())
            }
        }
    }

    @Test
    fun agreesWithJavaOnSignedZeroAndNonFiniteValues() {
        val random = Random(278)
        val checked = sweep {
            add(0.0)
            add(-0.0)
            add(Double.POSITIVE_INFINITY)
            add(Double.NEGATIVE_INFINITY)
            add(Double.NaN)
            // NaNs with every payload and sign, signalling and quiet.
            repeat(1000) {
                val payload = (random.nextLong() and 0x000F_FFFF_FFFF_FFFFL).coerceAtLeast(1L)
                add(Double.fromBits(0x7FF0_0000_0000_0000L or payload))
            }
        }
        assertEquals(2 * 1005, checked)
    }

    /** The first and last subnormals, the first normals, and subnormals at random. */
    @Test
    fun agreesWithJavaOnSubnormals() {
        val random = Random(278)
        val checked = sweep {
            for (bits in 1L..20_000L) add(Double.fromBits(bits))
            for (bits in 0x000F_FFFF_FFFF_FFFFL - 20_000L..0x0010_0000_0000_0000L + 20_000L) add(Double.fromBits(bits))
            repeat(50_000) { add(Double.fromBits(random.nextLong(1L, 0x0010_0000_0000_0000L))) }
        }
        assertEquals(2 * (20_000 + 40_002 + 50_000), checked)
    }

    /**
     * Every power of two, every power of ten, and the values around them: where the binary or decimal exponent
     * changes, where the gap to the neighbour below halves, and where Java's layout switches between plain and
     * scientific notation (`0.001` and `1.0E7`).
     */
    @Test
    fun agreesWithJavaAtExponentBoundaries() {
        sweep {
            for (power in -1074..1023) around(java.lang.Math.scalb(1.0, power), 8)
            for (power in -323..308) around("1e$power".toDouble(), 8)
            around(0.001, 5000)
            around(1.0e7, 5000)
            around(Double.MAX_VALUE, 8)
        }
    }

    /** Runs of consecutive doubles, from random starting points across the whole range. */
    @Test
    fun agreesWithJavaOnAdjacentRepresentableValues() {
        val random = Random(278)
        sweep {
            repeat(500) {
                var value = Double.fromBits(random.nextLong(1L, 0x7FF0_0000_0000_0000L))
                repeat(256) {
                    add(value)
                    value = value.nextUp()
                }
            }
        }
    }

    /** Collects values, adds their negatives, and compares the three spellings of each; returns how many it checked. */
    private fun sweep(values: Values.() -> Unit): Int {
        val collected = Values().apply(values)
        var checked = 0
        for (value in collected.all) {
            for (signed in listOf(value, -value)) {
                val java = java.lang.Double.toString(signed)
                val jvm = doubleToString(signed)
                val portable = portableDoubleToString(signed)
                if (jvm != java || portable != java) {
                    fail("${signed.toRawBits().toULong().toString(16)}: Java $java, JVM $jvm, portable $portable")
                }
                checked++
            }
        }
        return checked
    }

    private class Values {
        val all = ArrayList<Double>()

        fun add(value: Double) {
            all += value
        }

        /** [center] and the [count] doubles on each side of it, positive and finite. */
        fun around(center: Double, count: Int) {
            var below = center
            var above = center
            add(center)
            repeat(count) {
                below = below.nextDown()
                above = above.nextUp()
                if (below > 0.0) add(below)
                if (above.isFinite()) add(above)
            }
        }
    }

    private companion object {
        const val VALUES = 200_000
    }
}
