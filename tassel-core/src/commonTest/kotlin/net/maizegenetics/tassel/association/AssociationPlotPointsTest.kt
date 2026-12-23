package net.maizegenetics.tassel.association

import kotlinx.coroutines.test.runTest
import net.maizegenetics.tassel.dataset.DataSet
import net.maizegenetics.tassel.stats.mixed.MixedModelInputs
import net.maizegenetics.tassel.table.doubleToString
import kotlin.math.abs
import kotlin.math.log10
import kotlin.math.pow
import kotlin.test.Test
import kotlin.test.assertEquals
import kotlin.test.assertFalse
import kotlin.test.assertTrue

/** [plotPoints]: the points a Manhattan or QQ plot draws, and lambda GC (tassel-6#202), exact fits included (#325). */
class AssociationPlotPointsTest {
    private val provenance = AnalysisProvenance(operation = "glm")

    private fun record(
        trait: String,
        marker: Int,
        chromosome: String,
        position: Int,
        log10P: Double,
        test: AssociationTestKind = AssociationTestKind.Genotype,
        status: AssociationStatus = AssociationStatus.Ok,
    ) = AssociationRecord(
        trait = trait,
        markerIndex = marker,
        marker = "m$marker",
        chromosome = chromosome,
        position = position,
        test = test,
        log10P = log10P,
        status = status,
        skipReason = if (status == AssociationStatus.Skipped) SkipReason.Monomorphic else null,
    )

    private fun AssociationPlotPoints.rows() = (0 until size).map {
        listOf(marker(it), chromosomes[chromosome(it)], position(it).toString(), log10P(it).toString())
    }

    @Test
    fun aPointIsTheMainTestOfATestedMarker() = runTest {
        val table = AssociationTable.of(
            listOf(
                record("A", 0, "1", 10, -2.0),
                // Additive and dominance tests follow their omnibus test and are not points.
                record("A", 0, "1", 10, -5.0, test = AssociationTestKind.Additive),
                record("A", 0, "1", 10, -6.0, test = AssociationTestKind.Dominance),
                // Another trait's records for the same marker, as a scan appends them.
                record("B", 0, "1", 10, -1.0),
                record("A", 1, "1", 20, Double.NaN, status = AssociationStatus.Skipped),
                record("A", 2, "2", 5, -0.5),
                record("A", 3, "2", 7, -3.0, status = AssociationStatus.Failed),
                record("A", 4, "2", 9, Double.NaN),
                record("A", 5, "2", 11, Double.NEGATIVE_INFINITY),
                // Out of genome order: chromosome 1 again keeps its first number.
                record("A", 6, "1", 3, -400.0),
                record("B", 2, "3", 1, 0.0),
            ),
            provenance = provenance,
        )
        val (a, b) = table.plotPoints()
        assertEquals("A", a.trait)
        assertEquals(listOf("1", "2"), a.chromosomes)
        assertEquals(
            listOf(
                listOf("m0", "1", "10", "-2.0"),
                listOf("m2", "2", "5", "-0.5"),
                // A marker that fits the trait exactly, p = 0, is a test; m4 has no p and is not.
                listOf("m5", "2", "11", "-Infinity"),
                // log10 p is the stored value, finite past p's underflow.
                listOf("m6", "1", "3", "-400.0"),
            ),
            a.rows(),
        )
        assertEquals(listOf(0, 1, 1, 0), (0 until a.size).map { a.chromosome(it) })
        assertEquals("B", b.trait)
        assertEquals(listOf("1", "3"), b.chromosomes)
        assertEquals(listOf(listOf("m0", "1", "10", "-1.0"), listOf("m2", "3", "1", "0.0")), b.rows())
        assertTrue(a.complete && b.complete)
    }

    @Test
    fun aTraitWithNothingTestedHasNoPoints() = runTest {
        val table = AssociationTable.of(
            listOf(record("A", 0, "1", 10, Double.NaN, status = AssociationStatus.Skipped)),
            provenance = provenance,
        )
        val points = table.plotPoints().single()
        assertEquals(0, points.size)
        assertEquals(emptyList(), points.chromosomes)
        assertTrue(points.genomicInflation.isNaN())
    }

    /**
     * R 4.4: `qchisq(0.05, 1, lower.tail = FALSE)`, `qchisq(0.2, 1, lower.tail = FALSE)`, and `qchisq(0.5, 1)`, each
     * the square of the matching `qnorm` upper quantile.
     */
    private val chiSquared05 = 3.841458820694124
    private val chiSquared20 = 1.6423744151498185
    private val chiSquaredMedian = 0.45493642311957283

    @Test
    fun lambdaIsTheMedianPAsAOneDfChiSquared() = runTest {
        suspend fun lambda(vararg p: Double): Double = AssociationTable.of(
            p.mapIndexed { index, value -> record("A", index, "1", index, log10(value)) },
            provenance = provenance,
        ).plotPoints().single().genomicInflation

        assertClose(chiSquared05 / chiSquaredMedian, lambda(0.05))
        // Odd count: the middle p, whatever the order.
        assertClose(chiSquared05 / chiSquaredMedian, lambda(0.9, 0.05, 0.001))
        // Even count: the mean of the two middle p, (0.1 + 0.3) / 2 = 0.2.
        assertClose(chiSquared20 / chiSquaredMedian, lambda(0.3, 0.9, 0.001, 0.1))
        assertClose(1.0, lambda(0.5))
    }

    @Test
    fun exactFitsCountInThePointsLambda() = runTest {
        suspend fun lambda(vararg log10P: Double): Double = AssociationTable.of(
            log10P.mapIndexed { index, value -> record("A", index, "1", index, value) },
            provenance = provenance,
        ).plotPoints().single().pointInflation

        val exact = Double.NEGATIVE_INFINITY
        // The middle of 0, 0.05, 0.9 is 0.05; without the exact fit it would be the mean of the other two.
        assertClose(chiSquared05 / chiSquaredMedian, lambda(log10(0.9), exact, log10(0.05)))
        // The middle two of 0, 0, 0.4, 0.9 are 0 and 0.4.
        assertClose(chiSquared20 / chiSquaredMedian, lambda(exact, log10(0.4), exact, log10(0.9)))
        assertEquals(Double.POSITIVE_INFINITY, lambda(exact, log10(0.9), exact))
    }

    /**
     * The points of a `glm` run with exact fits are the tests its summary counts, so both give one lambda, and a run that
     * kept only `p <= maxP` still has the exact fits.
     */
    @Test
    fun glmPointsWithExactFitsAreTheSummarysTests() = runTest {
        val data = AssociationData.of(exactFitDesign())
        suspend fun points(maxP: Double) = glmTable(
            data,
            GenotypeMarkerSource.of(data.data),
            GlmOptions(maxP = maxP),
            mapOf("maxP" to maxP.toString()),
        ).let { it.plotPoints() to it.summary.inflation }

        fun exact(points: AssociationPlotPoints) =
            (0 until points.size).filter { points.log10P(it) == Double.NEGATIVE_INFINITY }.map { points.marker(it) }

        val expected = mapOf("one" to listOf("m4"), "two" to listOf("m2", "m6"), "noise" to emptyList())
        val (all, inflation) = points(maxP = 1.0)
        assertEquals(expected, all.associate { it.trait to exact(it) })
        all.zip(inflation).forEach { (trait, counted) ->
            assertEquals(8, trait.size, trait.trait)
            assertEquals(counted.tests, trait.size, trait.trait)
            assertEquals(counted.lambda, trait.pointInflation, trait.trait)
        }
        val (kept, keptInflation) = points(maxP = 1e-6)
        assertEquals(expected, kept.associate { it.trait to exact(it) })
        assertTrue(kept.sumOf { it.size } < 24, "maxP kept ${kept.map { it.size }}")
        assertEquals(inflation, keptInflation)
        assertEquals(inflation.map { it.lambda }, kept.map { it.genomicInflation })
    }

    @Test
    fun uniformPGiveALambdaOfOne() = runTest {
        val n = 10_001
        val table = AssociationTable.of(
            (0 until n).map { record("A", it, "1", it, log10((it + 0.5) / n)) },
            provenance = provenance,
        )
        // The middle p of this grid is exactly 0.5.
        assertClose(1.0, table.plotPoints().single().genomicInflation)
    }

    @Test
    fun readingPausesBetweenSlicesOfRows() = runTest {
        val n = PLOT_POINTS_SLICE * 2 + 3
        val table = AssociationTable.of(
            (0 until n).map { record("A", it, "1", it, -1.0 - it % 7) },
            provenance = provenance,
        )
        var pauses = 0
        val paused = table.plotPoints { pauses++ }.single()
        // Two passes over the rows, each pausing after the first and second full slice.
        assertEquals(4, pauses)
        assertEquals(table.plotPoints().single().rows(), paused.rows())
    }

    @Test
    fun medianSelectionMatchesASort() {
        var seed = 12345L
        fun next(): Double {
            seed = (seed * 6364136223846793005L + 1442695040888963407L)
            return -((seed ushr 11).toDouble() / (1L shl 53)) * 8.0
        }
        for (n in listOf(1, 2, 3, 10, 101, 1000, 4096)) {
            val values = DoubleArray(n) { if (it % 7 == 3) -1.0 else next() }
            val sorted = values.sortedArray()
            val expected = if (n % 2 == 1) {
                pOf(sorted[n / 2])
            } else {
                (pOf(sorted[n / 2 - 1]) + pOf(sorted[n / 2])) / 2.0
            }
            assertEquals(expected, medianP(values), "n = $n")
        }
    }

    @Test
    fun aRunFilteredByMaxPWithoutASummaryLambdaHasNoLambda() = runTest {
        // As fast-association: the result has no lambda of its own, and the kept points are not every test.
        val table = AssociationTable.of(
            listOf(record("A", 0, "1", 10, -3.0)),
            provenance = AnalysisProvenance(operation = "glm", parameters = mapOf("maxP" to "0.01")),
        )
        val points = table.plotPoints().single()
        assertEquals(1, points.size)
        assertFalse(points.complete)
        assertEquals(0.01, points.maxP)
        assertTrue(points.genomicInflation.isNaN())
    }

    @Test
    fun theSummaryLambdaIsTheLambdaAlsoWhenMaxPKeptOnlySomeTests() = runTest {
        // A glm or mlm result counts each trait's lambda over every tested marker before maxP (tassel-6#207).
        val table = AssociationTable.of(
            listOf(record("A", 0, "1", 10, -3.0), record("B", 0, "1", 10, -2.5)),
            provenance = AnalysisProvenance(operation = "glm", parameters = mapOf("maxP" to "0.01")),
            summary = AssociationSummary(
                inflation = listOf(GenomicInflation("A", 2947, 1.0625), GenomicInflation("B", 0, Double.NaN)),
            ),
        )
        val (a, b) = table.plotPoints()
        assertFalse(a.complete)
        assertEquals(1.0625, a.genomicInflation)
        assertTrue(a.pointInflation.isNaN())
        // A summary lambda that is not defined is not replaced by the points'.
        assertTrue(b.genomicInflation.isNaN())
    }

    @Test
    fun theSummaryLambdaWinsOverThePointsWhenTheRunKeptEveryTest() = runTest {
        val table = AssociationTable.of(
            listOf(record("A", 0, "1", 10, log10(0.05))),
            provenance = provenance,
            summary = AssociationSummary(inflation = listOf(GenomicInflation("A", 1, 2.5))),
        )
        val points = table.plotPoints().single()
        assertEquals(2.5, points.genomicInflation)
        assertClose(chiSquared05 / chiSquaredMedian, points.pointInflation)
    }

    @Test
    fun glmPointsAreTheModernReportsOmnibusRows() = runTest {
        val input = DataSet.of(MixedModelInputs.synthetic(), MixedModelInputs.syntheticTraits())
        val table = glmOperation.run(input, glmOperation.bind(mapOf("report" to "modern")))
        val report = table.reportParts().single { it.name == MODERN_STATISTICS }.table
        val column = report.columnNames.withIndex().associate { (index, name) -> name to index }
        val expected = (0 until report.rowCount).map { report.cells(it) }
            .filter { it[column.getValue("test")] == "genotype" && it[column.getValue("status")] == "ok" }
            .filter { it[column.getValue("log10_p")].isNotEmpty() }
            .groupBy({ it[column.getValue("trait")] }) { cells ->
                listOf("marker", "chr", "pos", "log10_p").map { cells[column.getValue(it)] }
            }

        val points = table.plotPoints()
        assertEquals(expected.keys.toList(), points.map { it.trait })
        for (trait in points) {
            assertTrue(trait.size > 0, trait.trait)
            // log10 p as the report spells it, which is every digit.
            val actual = (0 until trait.size).map {
                listOf(
                    trait.marker(it),
                    trait.chromosomes[trait.chromosome(it)],
                    trait.position(it).toString(),
                    doubleToString(trait.log10P(it)),
                )
            }
            assertEquals(expected.getValue(trait.trait), actual, trait.trait)
        }
    }

    private fun pOf(log10P: Double): Double = 10.0.pow(log10P)

    private fun assertClose(expected: Double, actual: Double) {
        assertTrue(abs(expected - actual) <= 1e-9 * abs(expected), "expected $expected, got $actual")
    }
}
