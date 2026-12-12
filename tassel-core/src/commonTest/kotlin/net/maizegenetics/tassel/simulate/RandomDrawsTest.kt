package net.maizegenetics.tassel.simulate

import kotlin.math.abs
import kotlin.math.exp
import kotlin.math.ln
import kotlin.math.sqrt
import kotlin.random.Random
import kotlin.test.Test
import kotlin.test.assertEquals
import kotlin.test.assertTrue

/**
 * The samplers' moments, within five standard errors at fixed seeds, and [PortableMath] against `kotlin.math` on every
 * target. `PortableMathJvmTest` checks [PortableMath] against `StrictMath` bit for bit.
 */
class RandomDrawsTest {
    @Test
    fun normalDrawsHaveMeanZeroAndVarianceOne() {
        val draws = RandomDraws(Random(1))
        val n = 100_000
        val values = DoubleArray(n) { draws.normal() }
        val mean = values.average()
        val variance = values.sumOf { (it - mean) * (it - mean) } / (n - 1)
        assertTrue(abs(mean) < 5 / sqrt(n.toDouble()), "mean $mean")
        assertTrue(abs(variance - 1) < 5 * sqrt(2.0 / n), "variance $variance")
        val beyond2 = values.count { abs(it) > 2 }.toDouble() / n
        assertTrue(abs(beyond2 - 0.0455) < 0.004, "P(|Z| > 2) = $beyond2")
    }

    @Test
    fun gammaDrawsHaveMeanAndVarianceEqualToTheShape() {
        for (shape in listOf(0.3, 1.0, 4.5)) {
            val draws = RandomDraws(Random(2))
            val n = 50_000
            val values = DoubleArray(n) { draws.gamma(shape) }
            val mean = values.average()
            val variance = values.sumOf { (it - mean) * (it - mean) } / (n - 1)
            assertTrue(abs(mean - shape) < 5 * sqrt(shape / n), "shape $shape: mean $mean")
            assertTrue(abs(variance - shape) / shape < 0.06, "shape $shape: variance $variance")
        }
    }

    @Test
    fun baldingNicholsDrawsHaveMeanPAndVarianceFpq() {
        for ((p, fst) in listOf(0.3 to 0.1, 0.05 to 0.25, 0.5 to 0.02)) {
            val draws = RandomDraws(Random(3))
            val n = 50_000
            val values = DoubleArray(n) { draws.baldingNichols(p, fst) }
            val mean = values.average()
            val variance = values.sumOf { (it - mean) * (it - mean) } / (n - 1)
            val expected = fst * p * (1 - p)
            assertTrue(values.all { it in 0.0..1.0 })
            assertTrue(abs(mean - p) < 5 * sqrt(expected / n), "p $p, F $fst: mean $mean")
            assertTrue(
                abs(variance - expected) / expected < 0.06,
                "p $p, F $fst: variance $variance, expected $expected",
            )
        }
        assertEquals(0.0, RandomDraws(Random(4)).baldingNichols(0.0, 0.2))
    }

    @Test
    fun portableMathIsWithinTwoUlpsOfThePlatform() {
        val random = Random(5)
        repeat(20_000) {
            val x = random.nextDouble(1e-300, 1e300)
            val u = random.nextDouble()
            val y = random.nextDouble(-700.0, 700.0)
            assertTrue(abs(PortableMath.ln(x) - ln(x)) <= 2 * ulp(ln(x)), "ln($x)")
            assertTrue(abs(PortableMath.ln(u) - ln(u)) <= 2 * ulp(ln(u)), "ln($u)")
            assertTrue(abs(PortableMath.exp(y) - exp(y)) <= 2 * ulp(exp(y)), "exp($y)")
        }
        assertEquals(0.0, PortableMath.ln(1.0))
        assertEquals(Double.NEGATIVE_INFINITY, PortableMath.ln(0.0))
        assertTrue(PortableMath.ln(-1.0).isNaN())
        assertEquals(1.0, PortableMath.exp(0.0))
        assertEquals(Double.POSITIVE_INFINITY, PortableMath.exp(710.0))
        assertEquals(0.0, PortableMath.exp(-746.0))
    }

    private fun ulp(value: Double): Double = abs(Double.fromBits(value.toRawBits() + 1) - value)
}
