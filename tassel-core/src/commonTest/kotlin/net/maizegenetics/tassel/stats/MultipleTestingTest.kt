package net.maizegenetics.tassel.stats

import kotlin.math.abs
import kotlin.math.log10
import kotlin.math.pow
import kotlin.test.Test
import kotlin.test.assertEquals
import kotlin.test.assertFailsWith
import kotlin.test.assertTrue

/**
 * [Log10PAdjustment] on families worked by hand (tassel-6#207). R's `p.adjust` on generated families is in
 * `MultipleTestingOracleTest`.
 */
class MultipleTestingTest {
    private fun log10s(vararg p: Double) = DoubleArray(p.size) { log10(p[it]) }

    private fun adjustedP(correction: PValueCorrection, vararg p: Double): List<Double> =
        Log10PAdjustment.of(log10s(*p), correction).adjust(log10s(*p)).map { 10.0.pow(it) }

    private fun assertCloseTo(expected: List<Double>, actual: List<Double>) {
        assertEquals(expected.size, actual.size)
        expected.zip(actual).forEach { (e, a) ->
            assertTrue(abs(e - a) <= 1e-14 * e, "expected $expected, got $actual")
        }
    }

    @Test
    fun bonferroniAndBhOfAWorkedFamily() {
        // m = 4. BH from the largest p down: 0.04; min(0.04, 0.03 * 4/3) = 0.04; min(0.04, 0.01 * 4/2) = 0.02;
        // min(0.02, 0.005 * 4/1) = 0.02. R gives the same: p.adjust(c(0.01, 0.04, 0.03, 0.005), "BH").
        assertCloseTo(listOf(0.02, 0.04, 0.04, 0.02), adjustedP(PValueCorrection.bh, 0.01, 0.04, 0.03, 0.005))
        assertCloseTo(listOf(0.04, 0.16, 0.12, 0.02), adjustedP(PValueCorrection.bonferroni, 0.01, 0.04, 0.03, 0.005))
    }

    @Test
    fun tiesShareOneValueAsInR() {
        // p.adjust(c(0.03, 0.01, 0.01), "BH") is 0.03, 0.015, 0.015: both 0.01 take the rank 2 value.
        assertCloseTo(listOf(0.03, 0.015, 0.015), adjustedP(PValueCorrection.bh, 0.03, 0.01, 0.01))
    }

    @Test
    fun anAdjustedPIsAtMostOne() {
        assertEquals(listOf(1.0, 1.0), adjustedP(PValueCorrection.bonferroni, 0.6, 0.9))
        assertEquals(listOf(1.0, 1.0, 1.0), adjustedP(PValueCorrection.bh, 1.0, 1.0, 1.0))
        // p.adjust(c(0.7, 0.8), "BH") is 0.8 for both: the smaller p takes the larger's value, not 0.7 * 2.
        assertEquals(log10(0.8), Log10PAdjustment.of(log10s(0.7, 0.8), PValueCorrection.bh)[log10(0.7)])
    }

    @Test
    fun pastUnderflowValuesKeepTheOrderOfTheirLog10P() {
        // p = 10^-400 and 10^-350 are 0 as doubles and 10^-320 is subnormal; their log10 p still order them.
        val family = doubleArrayOf(-2.0, -350.0, -400.0, -320.0)
        val bh = Log10PAdjustment.of(family, PValueCorrection.bh)
        assertEquals(-400.0 + log10(4.0), bh[-400.0])
        assertEquals(-350.0 + log10(2.0), bh[-350.0])
        assertEquals(-320.0 + log10(4.0 / 3.0), bh[-320.0])
        assertEquals(-2.0, bh[-2.0])
        val bonferroni = Log10PAdjustment.of(family, PValueCorrection.bonferroni)
        assertEquals(listOf(-2.0 + log10(4.0), -350.0 + log10(4.0)), listOf(bonferroni[-2.0], bonferroni[-350.0]))
        for (adjustment in listOf(bh, bonferroni)) {
            val ordered = listOf(-400.0, -350.0, -320.0, -2.0).map { adjustment[it] }
            assertTrue(ordered.zipWithNext().all { (a, b) -> a < b }, "$ordered")
        }
    }

    @Test
    fun anExactFitIsATestWhoseAdjustedPIsZero() {
        // The family of tassel-6#324, m = 5. BH from the largest p down: 0.6987; min(0.6987, 0.5897 * 5/4) = 0.6987;
        // 0.3834 * 5/3 = 0.639; min(0.639, 0.2582 * 5/2) = 0.639; 0. Without the 0, both 0.639 would be 0.6987.
        assertCloseTo(
            listOf(0.6987, 0.639, 0.0, 0.639, 0.6987),
            adjustedP(PValueCorrection.bh, 0.6987, 0.2582, 0.0, 0.3834, 0.5897),
        )
        // Under Bonferroni the 0 makes the multiplier 5, which shows below the cap.
        assertCloseTo(
            listOf(0.05, 1.0, 0.0, 0.1, 1.0),
            adjustedP(PValueCorrection.bonferroni, 0.01, 0.2582, 0.0, 0.02, 0.5897),
        )
        for (correction in listOf(PValueCorrection.bh, PValueCorrection.bonferroni)) {
            val adjustment = Log10PAdjustment.of(log10s(0.3, 0.0), correction)
            assertEquals(2, adjustment.size)
            assertEquals(Double.NEGATIVE_INFINITY, adjustment[Double.NEGATIVE_INFINITY])
        }
    }

    @Test
    fun severalExactFitsAllCount() {
        // Two zeros take ranks 1 and 2, so the 0.01 has rank 3 of 4: p.adjust(c(0, 0.01, 0, 0.9), "BH").
        assertCloseTo(listOf(0.0, 0.01 * 4 / 3, 0.0, 0.9), adjustedP(PValueCorrection.bh, 0.0, 0.01, 0.0, 0.9))
        assertCloseTo(listOf(0.0, 0.04, 0.0, 1.0), adjustedP(PValueCorrection.bonferroni, 0.0, 0.01, 0.0, 0.9))
        // A family of exact fits only, and of one.
        for (correction in listOf(PValueCorrection.bh, PValueCorrection.bonferroni)) {
            assertEquals(listOf(0.0, 0.0, 0.0), adjustedP(correction, 0.0, 0.0, 0.0))
            assertEquals(listOf(0.0), adjustedP(correction, 0.0))
        }
        // An exact fit ranks below every p that only underflows.
        val bh = Log10PAdjustment.of(
            doubleArrayOf(-400.0, Double.NEGATIVE_INFINITY, -2.0),
            PValueCorrection.bh,
        )
        assertEquals(-400.0 + log10(3.0 / 2.0), bh[-400.0])
        assertEquals(Double.NEGATIVE_INFINITY, bh[Double.NEGATIVE_INFINITY])
    }

    @Test
    fun aValueOutsideTheFamilyIsNotAdjusted() {
        val bh = Log10PAdjustment.of(log10s(0.01, 0.2), PValueCorrection.bh)
        val bonferroni = Log10PAdjustment.bonferroni(2)
        for (notAPValue in listOf(Double.NaN, 0.5, Double.POSITIVE_INFINITY)) {
            assertTrue(bh[notAPValue].isNaN() && bonferroni[notAPValue].isNaN(), "$notAPValue")
            assertFailsWith<IllegalArgumentException> {
                Log10PAdjustment.of(doubleArrayOf(-1.0, notAPValue), PValueCorrection.bh)
            }
        }
        assertFailsWith<IllegalArgumentException> { bh[log10(0.05)] }
        assertFailsWith<IllegalArgumentException>("this family has no exact fit") { bh[Double.NEGATIVE_INFINITY] }
        assertTrue(Log10PAdjustment.of(log10s(0.01), PValueCorrection.none)[log10(0.01)].isNaN())
    }

    @Test
    fun bonferroniNeedsOnlyTheFamilySize() {
        val adjustment = Log10PAdjustment.bonferroni(1000)
        assertEquals(1000, adjustment.size)
        assertEquals(-5.0, adjustment[-8.0], 1e-15)
        assertEquals(0.0, adjustment[-2.0])
    }
}
