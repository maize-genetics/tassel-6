package net.maizegenetics.tassel.simulate

import kotlin.random.Random
import kotlin.test.Test
import kotlin.test.assertEquals
import kotlin.test.assertTrue

/**
 * [PortableMath] against `java.lang.StrictMath`, which runs fdlibm, bit for bit (a NaN only as a NaN): random doubles
 * across the whole range, the ranges the simulator uses, and the edges of fdlibm's branches.
 */
class PortableMathJvmTest {
    private val random = Random(20261211)

    @Test
    fun lnMatchesStrictMathEverywhere() {
        val inputs = buildList {
            repeat(200_000) { add(Double.fromBits(random.nextLong(0L, 0x7FF0_0000_0000_0000L))) }
            repeat(200_000) { add(random.nextDouble()) } // the polar method's s and Marsaglia-Tsang's u
            repeat(50_000) { add(1.0 + (random.nextDouble() - 0.5) * 1e-5) } // |f| < 2^-20
            repeat(50_000) { add(random.nextDouble(1.0, 50.0)) } // Marsaglia-Tsang's v
            addAll(EDGES)
            addAll(listOf(-1.0, -0.0, 0.0, Double.MIN_VALUE, Double.MAX_VALUE, Double.NaN, Double.POSITIVE_INFINITY))
        }
        inputs.forEach { assertSameBits(StrictMath.log(it), PortableMath.ln(it), "ln($it)") }
    }

    @Test
    fun expMatchesStrictMathEverywhere() {
        val inputs = buildList {
            repeat(200_000) { add(random.nextDouble(-750.0, 712.0)) }
            repeat(100_000) { add(random.nextDouble(-2.0, 2.0)) }
            repeat(50_000) { add(random.nextDouble(-1e-8, 1e-8)) }
            repeat(50_000) { add(Double.fromBits(random.nextLong())) }
            addAll(EDGES)
            addAll(EDGES.map { -it })
            addAll(listOf(709.782712893384, 709.79, -745.1332191019411, -745.14, -708.4, -708.39641853226408))
            addAll(listOf(-0.0, 0.0, Double.NaN, Double.POSITIVE_INFINITY, Double.NEGATIVE_INFINITY))
        }
        inputs.forEach { assertSameBits(StrictMath.exp(it), PortableMath.exp(it), "exp($it)") }
    }

    /**
     * Every number bit for bit; a NaN only as a NaN. fdlibm makes the NaN of a negative logarithm as `(x - x) / 0`,
     * whose sign and payload are the processor's (x86 sets the sign bit, ARM does not), while [PortableMath] returns
     * [Double.NaN] on every target.
     */
    private fun assertSameBits(expected: Double, actual: Double, what: String) {
        if (expected.isNaN()) {
            assertTrue(actual.isNaN(), "$what: StrictMath NaN, PortableMath $actual")
            return
        }
        assertEquals(expected.toRawBits(), actual.toRawBits(), "$what: StrictMath $expected, PortableMath $actual")
    }

    private companion object {
        /** Values on and beside fdlibm's branch points: 0.5 ln 2, 1.5 ln 2, 2^-28, 2^-20 around 1, 2^-1022. */
        val EDGES: List<Double> = listOf(0.34657359027997264, 1.0397207708399179, 3.725290298461914e-9, 1.0, 2.0)
            .flatMap { listOf(it, Math.nextUp(it), Math.nextDown(it)) } +
            listOf(2.2250738585072014e-308, 1.0 + 1.0 / (1 shl 20), 1.0 - 1.0 / (1 shl 20), 0.5, 4.0, 1e300, 1e-300)
    }
}
