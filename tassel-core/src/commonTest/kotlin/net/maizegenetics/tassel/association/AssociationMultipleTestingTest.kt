package net.maizegenetics.tassel.association

import kotlinx.coroutines.test.runTest
import net.maizegenetics.tassel.stats.PValueCorrection
import net.maizegenetics.tassel.testing.SuspendLazy
import kotlin.math.abs
import kotlin.math.log10
import kotlin.math.pow
import kotlin.test.Test
import kotlin.test.assertContains
import kotlin.test.assertEquals
import kotlin.test.assertTrue

/**
 * Multiple-testing corrections and lambda GC in association results (tassel-6#207): each trait and test kind adjusted
 * as a family over its tested markers, whatever `maxP` keeps; lambda GC over every tested marker; the modern report's
 * columns and header lines; and what a front end is told. R's `p.adjust` is in [MultipleTestingOracleTest].
 */
class AssociationMultipleTestingTest {
    private val design = SuspendLazy { AssociationData.of(randomGlmDesign(seed = 207, markers = 120)) }

    private suspend fun glm(correction: PValueCorrection, maxP: Double = 1.0) = glmTable(
        design(),
        GenotypeMarkerSource.of(design().data),
        GlmOptions(maxP = maxP, correction = correction, blockSize = 25),
        mapOf("correction" to correction.name, "report" to "both", "maxP" to maxP.toString()),
    )

    /** R's `p.adjust(p, "BH")` as R writes it, in linear space: `pmin(1, cummin(m / i * p[o]))[order(o)]`. */
    private fun naiveBh(p: List<Double>): List<Double> {
        val order = p.indices.sortedByDescending { p[it] }
        val adjusted = DoubleArray(p.size)
        var running = 1.0
        order.forEachIndexed { k, index ->
            running = minOf(running, p.size.toDouble() / (p.size - k) * p[index])
            adjusted[index] = running
        }
        return adjusted.toList()
    }

    @Test
    fun eachTraitAndTestKindIsAFamilyOfItsTestedMarkers() = runTest {
        val table = glm(PValueCorrection.bh)
        val records = table.records.toList()
        val families = records.filter { it.counted }.groupBy { it.trait to it.test }
        assertEquals(
            setOf(AssociationTestKind.Genotype, AssociationTestKind.Additive, AssociationTestKind.Dominance),
            families.keys.map { it.second }.toSet(),
        )
        assertEquals(9, families.size)
        for ((family, tests) in families) {
            val expected = naiveBh(tests.map { 10.0.pow(it.log10P) })
            tests.zip(expected).forEach { (record, p) ->
                val actual = record.pAdjusted
                assertTrue(abs(actual - p) <= 1e-12 * p, "$family ${record.marker}: $actual vs $p")
            }
        }
        val notCounted = records.filter { !it.counted }
        assertTrue(notCounted.any { it.status == AssociationStatus.Skipped }, "the design has skipped markers")
        assertTrue(notCounted.all { it.log10PAdjusted.isNaN() })
    }

    @Test
    fun maxPKeepsTheValuesOfTheWholeRun() = runTest {
        for (correction in listOf(PValueCorrection.bh, PValueCorrection.bonferroni)) {
            val all = glm(correction).records.associateBy { Triple(it.trait, it.markerIndex, it.test) }
            val kept = glm(correction, maxP = 0.05)
            assertTrue(kept.size in 1 until all.size, "maxP kept ${kept.size} of ${all.size}")
            for (record in kept.records) {
                assertEquals(all.getValue(Triple(record.trait, record.markerIndex, record.test)), record)
            }
        }
    }

    @Test
    fun lambdaIsOverEveryTestedMarkerAndMaxPDoesNotChangeIt() = runTest {
        val table = glm(PValueCorrection.none)
        val points = table.plotPoints()
        assertEquals(points.map { it.trait }, table.summary.inflation.map { it.trait })
        points.zip(table.summary.inflation).forEach { (trait, inflation) ->
            assertEquals(trait.size, inflation.tests)
            // The summary counts the same main tests the plots draw, so the points give the same lambda.
            assertEquals(trait.pointInflation, inflation.lambda)
            assertEquals(trait.genomicInflation, inflation.lambda)
            assertTrue(inflation.lambda > 0.0)
        }
        val filtered = glm(PValueCorrection.none, maxP = 0.01)
        assertEquals(table.summary.inflation, filtered.summary.inflation)
        // The kept points have no lambda of their own; the plots take the summary's, over every tested marker.
        val filteredPoints = filtered.plotPoints()
        assertTrue(filteredPoints.all { it.pointInflation.isNaN() }, "the points' lambda needs every p")
        assertEquals(table.summary.inflation.map { it.lambda }, filteredPoints.map { it.genomicInflation })
        assertTrue(table.records.all { it.log10PAdjusted.isNaN() })
    }

    @Test
    fun theModernReportHasTheAdjustedColumnsAndEachTraitsLambda() = runTest {
        val table = glm(PValueCorrection.bonferroni)
        val lines = buildString { table.writeModernStatistics(this) }.lines()
        assertEquals("#schema=association/3", lines[0])
        val lambdas = lines.filter { it.startsWith("##lambda_gc.") }
        assertEquals(table.summary.inflation.map { "##lambda_gc.${it.trait}=${it.lambda}" }, lambdas)
        val header = lines.first { !it.startsWith("#") }.split('\t')
        assertEquals(MODERN_COLUMNS, header)
        assertEquals(header.indexOf("log10_p") + 1, header.indexOf("p_adjusted"))
        val rows = lines.drop(lines.indexOf(header.joinToString("\t")) + 1).filter { it.isNotEmpty() }
        val records = table.records.toList()
        assertEquals(records.size, rows.size)
        val familySize = records.filter { it.counted }.groupingBy { it.trait to it.test }.eachCount()
        rows.zip(records).forEach { (row, record) ->
            val cells = row.split('\t')
            val adjusted = cells[header.indexOf("log10_p_adjusted")]
            if (record.counted) {
                val m = familySize.getValue(record.trait to record.test).toDouble()
                assertEquals(minOf(0.0, record.log10P + log10(m)), adjusted.toDouble(), 1e-12)
                assertEquals(record.pAdjusted, cells[header.indexOf("p_adjusted")].toDouble())
            } else {
                assertEquals("", adjusted)
                assertEquals("", cells[header.indexOf("p_adjusted")])
            }
        }
    }

    @Test
    fun valuesPastUnderflowAreAdjustedInTheOrderOfTheirLog10P() = runTest {
        val collector = AssociationCollector(correction = PValueCorrection.bh, traits = listOf("y"))
        val log10Ps = listOf(-2.0, -400.0, -350.0, -0.5, -400.0)
        collector.accept(
            AssociationChunk(
                0,
                log10Ps.mapIndexed { i, log10P ->
                    AssociationRecord("y", i, "m$i", "1", i, p = 10.0.pow(log10P), log10P = log10P)
                },
            ),
        )
        val table = collector.finish(AnalysisProvenance("glm"))
        val adjusted = table.records.map { it.log10PAdjusted }.toList()
        assertEquals(listOf(0.0, 0.0, 0.0), table.records.filter { it.log10P < -300 }.map { it.p }.toList())
        assertTrue(adjusted.all { it.isFinite() }, "$adjusted")
        // The two values at -400 tie and share one adjusted value; -350 ranks above them, and both stay below -2.
        assertEquals(adjusted[1], adjusted[4])
        assertTrue(adjusted[1] < adjusted[2] && adjusted[2] < adjusted[0] && adjusted[0] < adjusted[3], "$adjusted")
        assertEquals(-400.0 + log10(5.0 / 2.0), adjusted[1])
        assertEquals(0.0, table.records.toList()[1].pAdjusted)
    }

    @Test
    fun aFrontEndIsToldEachTraitsLambdaAndThatTassel5ReportsHaveNoAdjustedP() {
        fun table(parameters: Map<String, String>, inflation: List<GenomicInflation>) = AssociationTable.of(
            emptyList(),
            provenance = AnalysisProvenance("mlm", parameters = parameters),
            summary = AssociationSummary(inflation = inflation),
        )
        val inflation = listOf(GenomicInflation("EarHT", 2947, 1.41608276), GenomicInflation("dpoll", 0, Double.NaN))
        val legacy = table(mapOf("correction" to "bh"), inflation)
        assertEquals(
            listOf(
                "mlm: EarHT: lambda GC = 1.416 over 2947 markers",
                "mlm: dpoll: lambda GC is not defined: no marker was tested",
            ),
            legacy.notes,
        )
        assertContains(
            legacy.warnings,
            "mlm: correction = bh is written only to the modern report (report = modern or both): TASSEL 5's " +
                "reports have no column for adjusted p-values",
        )
        assertTrue(table(mapOf("correction" to "bh", "report" to "both"), inflation).warnings.isEmpty())
        assertTrue(table(mapOf("correction" to "none"), inflation).warnings.isEmpty())
        assertTrue(table(emptyMap(), emptyList()).notes.isEmpty())
    }
}
