package net.maizegenetics.tassel.app.chart

import kotlinx.coroutines.test.runTest
import kotlin.math.abs
import kotlin.math.log10
import kotlin.test.Test
import kotlin.test.assertContentEquals
import kotlin.test.assertEquals
import kotlin.test.assertFailsWith
import kotlin.test.assertTrue

/** The arithmetic behind the Manhattan and QQ plots (tassel-6#202): offsets, quantiles, and which points to draw. */
class AssociationPlotsTest {
    private fun points(
        chromosomes: List<String>,
        chromosome: IntArray,
        position: IntArray,
        values: DoubleArray? = null,
    ) = TraitPoints(
        trait = "EarHT",
        chromosomes = chromosomes,
        chromosome = chromosome,
        position = position,
        minusLog10P = values ?: DoubleArray(position.size) { 1.0 },
        marker = { "m$it" },
    )

    @Test
    fun chromosomesAreLaidEndToEndWithAGap() {
        // Chromosome 1 spans 100..1100, chromosome 2 spans 50..50 + 2000.
        val layout = ManhattanLayout(
            points(listOf("1", "2"), intArrayOf(0, 0, 1, 1, 0), intArrayOf(100, 600, 50, 2050, 1100)),
        )
        val gap = 3000 * ManhattanLayout.GAP_FRACTION
        assertEquals(30.0, gap)
        assertEquals(gap, layout.gap)
        assertEquals(0.0, layout.start(0))
        assertEquals(1000.0, layout.end(0))
        assertEquals(1000.0 + gap, layout.start(1))
        assertEquals(1000.0 + gap + 2000.0, layout.end(1))
        assertEquals(layout.end(1), layout.length)
        assertEquals(500.0, layout.center(0))
        assertContentEquals(doubleArrayOf(0.0, 500.0, 1030.0, 3030.0, 1000.0), layout.x)
    }

    @Test
    fun aPointsXDoesNotDependOnRowOrder() {
        val sorted = ManhattanLayout(
            points(listOf("1", "2"), intArrayOf(0, 0, 0, 1, 1), intArrayOf(10, 20, 30, 5, 15)),
        )
        // The same points, shuffled, keeping chromosome 1 first.
        val shuffled = ManhattanLayout(
            points(listOf("1", "2"), intArrayOf(1, 0, 1, 0, 0), intArrayOf(15, 30, 5, 10, 20)),
        )
        val bySortedIndex = intArrayOf(4, 2, 3, 0, 1)
        for ((shuffledIndex, sortedIndex) in bySortedIndex.withIndex()) {
            assertEquals(sorted.x[sortedIndex], shuffled.x[shuffledIndex])
        }
    }

    @Test
    fun singlePointChromosomesStillGetAGap() {
        val layout = ManhattanLayout(points(listOf("1", "2", "3"), intArrayOf(0, 1, 2), intArrayOf(7, 7, 7)))
        assertEquals(1.0, layout.gap)
        assertContentEquals(doubleArrayOf(0.0, 1.0, 2.0), layout.x)
        assertEquals(2.0, layout.length)
    }

    @Test
    fun positionsPastIntRangeAddUp() {
        val layout = ManhattanLayout(
            points(listOf("1", "2"), intArrayOf(0, 0, 1), intArrayOf(0, Int.MAX_VALUE, Int.MAX_VALUE)),
        )
        assertEquals(Int.MAX_VALUE.toDouble(), layout.end(0))
        assertTrue(layout.start(1) > Int.MAX_VALUE.toDouble())
    }

    @Test
    fun anEmptyTraitHasAnEmptyLayout() {
        val layout = ManhattanLayout(points(emptyList(), IntArray(0), IntArray(0)))
        assertEquals(0.0, layout.length)
        assertEquals(0, layout.x.size)
    }

    @Test
    fun expectedQuantilesAreMidpoints() {
        assertClose(-log10(0.125), expectedMinusLog10P(1, 4))
        assertClose(-log10(0.375), expectedMinusLog10P(2, 4))
        assertClose(-log10(0.875), expectedMinusLog10P(4, 4))
        assertClose(-log10(0.5), expectedMinusLog10P(1, 1))
        assertFailsWith<IllegalArgumentException> { expectedMinusLog10P(0, 4) }
        assertFailsWith<IllegalArgumentException> { expectedMinusLog10P(5, 4) }
    }

    @Test
    fun qqPointsPairTheMostSignificantWithTheFirstRank() = runTest {
        val qq = QqPoints.of(doubleArrayOf(0.5, 7.25, 0.0, 2.0))
        assertContentEquals(doubleArrayOf(7.25, 2.0, 0.5, 0.0), qq.observed)
        assertContentEquals(DoubleArray(4) { expectedMinusLog10P(it + 1, 4) }, qq.expected)
    }

    @Test
    fun theBonferroniLineAndTheCutoffUnderIt() {
        assertClose(-log10(0.05 / 3093), bonferroniLine(3093))
        assertClose(bonferroniLine(1_000_000) - 2.0, alwaysDrawnAbove(1_000_000))
        // Two tests put the line at 1.6, so everything is drawn.
        assertEquals(0.0, alwaysDrawnAbove(2))
    }

    @Test
    fun pointsAboveTheCutoffAreNeverDropped() = runTest {
        // 200 points piled on one pixel of a 30 x 30 plot: below the cutoff one survives, above it all do.
        val x = DoubleArray(400) { 5.0 }
        val y = DoubleArray(400) { if (it < 200) 1.0 else 9.0 }
        val frame = PlotFrame(width = 30f, height = 30f, xLow = 0.0, xHigh = 10.0, yHigh = 10.0)
        val kept = selectPoints(x, y, frame, cutoff = 8.0)
        assertContentEquals(intArrayOf(0) + IntArray(200) { 200 + it }, kept)
    }

    @Test
    fun belowTheCutoffOnePointPerSquareSurvivesInIndexOrder() = runTest {
        val frame = PlotFrame(width = 9f, height = 9f, xLow = 0.0, xHigh = 9.0, yHigh = 9.0)
        // Pixel (x, 9 - y). Points 0 and 1 share the bottom-left square, 2 is beside it, 3 shares 2's square.
        val x = doubleArrayOf(0.5, 1.5, 4.0, 5.0, 8.9)
        val y = doubleArrayOf(0.5, 1.0, 0.5, 2.0, 8.9)
        assertContentEquals(intArrayOf(0, 2, 4), selectPoints(x, y, frame, cutoff = 100.0))
    }

    @Test
    fun aRoomyPlotKeepsEveryPoint() = runTest {
        val frame = PlotFrame(width = 300f, height = 300f, xLow = 0.0, xHigh = 99.0, yHigh = 99.0)
        val x = DoubleArray(100) { it.toDouble() }
        assertContentEquals(IntArray(100) { it }, selectPoints(x, x, frame, cutoff = 1000.0))
    }

    @Test
    fun selectionPausesBetweenSlices() = runTest {
        val n = SELECT_SLICE * 2 + 5
        var pauses = 0
        val frame = PlotFrame(width = 100f, height = 100f, xLow = 0.0, xHigh = 1.0, yHigh = 1.0)
        selectPoints(DoubleArray(n), DoubleArray(n), frame, cutoff = 2.0, pause = { pauses++ })
        assertEquals(2, pauses)
    }

    @Test
    fun anEmptyOrZeroSizedPlotDrawsNothing() = runTest {
        val frame = PlotFrame(width = 0f, height = 10f, xLow = 0.0, xHigh = 1.0, yHigh = 1.0)
        assertEquals(0, selectPoints(doubleArrayOf(0.5), doubleArrayOf(0.5), frame, cutoff = 0.0).size)
        val roomy = PlotFrame(width = 10f, height = 10f, xLow = 0.0, xHigh = 1.0, yHigh = 1.0)
        assertEquals(0, selectPoints(DoubleArray(0), DoubleArray(0), roomy, cutoff = 0.0).size)
    }

    @Test
    fun framesMapDataToPixels() {
        val frame = PlotFrame(width = 200f, height = 100f, xLow = 10.0, xHigh = 20.0, yHigh = 5.0)
        assertEquals(0f, frame.pixelX(10.0))
        assertEquals(200f, frame.pixelX(20.0))
        assertEquals(100f, frame.pixelY(0.0))
        assertEquals(0f, frame.pixelY(5.0))
        assertEquals(50f, frame.pixelY(2.5))
        // A flat range draws in the middle rather than dividing by zero.
        assertEquals(100f, PlotFrame(200f, 100f, 3.0, 3.0, 1.0).pixelX(3.0))
    }

    @Test
    fun theHoveredPointIsTheNearestWithinTheRadius() {
        val x = floatArrayOf(10f, 13f, 100f, 13f)
        val y = floatArrayOf(10f, 10f, 50f, 10f)
        val index = PointIndex(x, y, width = 200f, height = 100f)
        assertEquals(1, index.nearest(14f, 10f))
        // Points 1 and 3 coincide; the first drawn wins.
        assertEquals(1, index.nearest(13f, 10f))
        assertEquals(0, index.nearest(9f, 11f))
        assertEquals(2, index.nearest(103f, 53f))
        assertEquals(-1, index.nearest(60f, 60f))
        // Off the plot still finds a point within reach.
        assertEquals(0, index.nearest(6f, 10f))
        assertEquals(-1, index.nearest(10f, 10f + HOVER_RADIUS))
    }

    @Test
    fun theSlicedSortIsASort() = runTest {
        var seed = 42L
        fun next(): Double {
            seed = seed * 6364136223846793005L + 1442695040888963407L
            return (seed ushr 11).toDouble() / (1L shl 53) * -20.0
        }
        for (n in listOf(0, 1, 2, 7, 64, 65, 100, 1000, 4097)) {
            val values = DoubleArray(n) { if (it % 5 == 0) -1.0 else next() }
            val expected = values.sortedArray()
            var pauses = 0
            sortSliced(values, pause = { pauses++ }, slice = 64)
            assertContentEquals(expected, values, "n = $n")
            if (n > 64) assertTrue(pauses >= n / 64, "n = $n paused $pauses times")
        }
    }

    @Test
    fun ticksAreRoundSteps() {
        assertContentEquals(doubleArrayOf(0.0, 1.0, 2.0, 3.0, 4.0, 5.0), ticks(4.79))
        assertContentEquals(doubleArrayOf(0.0, 2.0, 4.0, 6.0, 8.0, 10.0, 12.0), ticks(11.3))
        assertContentEquals(doubleArrayOf(0.0, 0.2, 0.4, 0.6000000000000001, 0.8), ticks(0.7))
        assertContentEquals(doubleArrayOf(0.0, 100.0, 200.0, 300.0, 400.0), ticks(400.0))
        assertContentEquals(doubleArrayOf(0.0, 1.0), ticks(0.0))
        assertEquals(0, tickDigits(1.0))
        assertEquals(1, tickDigits(0.2))
        assertEquals(2, tickDigits(0.05))
    }

    @Test
    fun labelsAreSpelledWithoutPlatformFormatting() {
        assertEquals("5.432", decimals(5.4321, 3))
        assertEquals("0.13", decimals(0.125, 2))
        assertEquals("-0.500", decimals(-0.5, 3))
        assertEquals("0.000", decimals(-0.0001, 3))
        assertEquals("12", decimals(11.5, 0))
        assertEquals("1,234,567", grouped(1_234_567))
        assertEquals("999", grouped(999))
        assertEquals("-1,000", grouped(-1000))
        assertEquals("1.6e-5", scientific(0.05 / 3093))
        assertEquals("1.0e-4", scientific(0.0000996))
        assertEquals("5.0e-8", scientific(0.05 / 1_000_000))
    }

    private fun kept(size: Int, maxP: Double = 1e-3, genomicInflation: Double = Double.NaN) = TraitPoints(
        trait = "EarHT",
        chromosomes = if (size == 0) emptyList() else listOf("1"),
        chromosome = IntArray(size),
        position = IntArray(size) { it },
        minusLog10P = DoubleArray(size) { 4.0 },
        marker = { "m$it" },
        maxP = maxP,
        genomicInflation = genomicInflation,
    )

    @Test
    fun lambdaIsLabelledToThreeDecimalsWhenItIsKnown() {
        assertEquals("λGC = 1.023", lambdaLabel(kept(3, maxP = 1.0, genomicInflation = 1.0234)))
        assertEquals("λGC = 0.950", lambdaLabel(kept(3, maxP = 1.0, genomicInflation = 0.95)))
        assertEquals(null, lambdaLabel(kept(3, maxP = 1.0)))
    }

    @Test
    fun aRunThatKeptOnlySomeTestsShowsTheLambdaOfEveryTestWhenTheCoreHasIt() {
        // glm and mlm count lambda over every tested marker before maxP (tassel-6#207).
        assertEquals(
            "The run kept only p ≤ 1.0e-3, so a QQ plot would describe the kept tests, not all of them. " +
                "Over every tested marker, λGC = 1.416.",
            keptOnlyMessage(kept(2, genomicInflation = 1.41608276)),
        )
        // fast-association has no lambda of its own, and its kept points have none.
        assertEquals(
            "The run kept only p ≤ 1.0e-3, so a QQ plot and lambda GC would describe the kept tests, not all of them.",
            keptOnlyMessage(kept(2)),
        )
        // A trait with no kept test was still tested.
        assertEquals(
            "No test of EarHT had p ≤ 5.0e-2. Over every tested marker, λGC = 1.000.",
            keptOnlyMessage(kept(0, maxP = 0.05, genomicInflation = 1.0)),
        )
        assertEquals("No test of EarHT had p ≤ 5.0e-2.", keptOnlyMessage(kept(0, maxP = 0.05)))
    }

    private fun assertClose(expected: Double, actual: Double) {
        assertTrue(abs(expected - actual) <= 1e-12 * abs(expected), "expected $expected, got $actual")
    }
}
