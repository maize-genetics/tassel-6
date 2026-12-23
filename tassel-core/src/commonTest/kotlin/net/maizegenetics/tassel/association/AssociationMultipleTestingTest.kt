package net.maizegenetics.tassel.association

import kotlinx.coroutines.test.runTest
import net.maizegenetics.tassel.dataset.DataSet
import net.maizegenetics.tassel.genotype.InMemoryGenotypeTable
import net.maizegenetics.tassel.genotype.Nucleotide
import net.maizegenetics.tassel.phenotype.AttributeType
import net.maizegenetics.tassel.phenotype.NumericAttribute
import net.maizegenetics.tassel.phenotype.PhenotypeTable
import net.maizegenetics.tassel.position.Chromosome
import net.maizegenetics.tassel.position.Position
import net.maizegenetics.tassel.position.PositionList
import net.maizegenetics.tassel.stats.PValueCorrection
import net.maizegenetics.tassel.taxa.TaxaList
import net.maizegenetics.tassel.testing.SuspendLazy
import kotlin.math.abs
import kotlin.math.log10
import kotlin.math.pow
import kotlin.random.Random
import kotlin.test.Test
import kotlin.test.assertContains
import kotlin.test.assertEquals
import kotlin.test.assertTrue

/**
 * 40 taxa and 9 markers for traits that a marker's dosage fits exactly (tassel-6#324): `m0` to `m5` are random, `m6`
 * is `m2` again, `m7` is `m2` with two calls changed, and `m8` is monomorphic, so it is not tested. The trait `one` is
 * the dosage of `m4`, `two` is that of `m2` and so of `m6`, and `noise` is no marker's.
 */
internal fun exactFitDesign(): DataSet {
    val random = Random(324)
    val calls = MutableList(6) { MutableList(40) { listOf("AA", "AC", "CC")[random.nextInt(3)] } }
    calls += calls[2].toMutableList()
    calls += calls[2].toMutableList().also { near -> for (t in 0..1) near[t] = if (near[t] == "AA") "AC" else "AA" }
    calls += MutableList(40) { "AA" }
    val taxa = List(40) { "t$it" }
    val genotypes = InMemoryGenotypeTable.of(
        TaxaList.of(taxa),
        PositionList(calls.indices.map { Position(Chromosome.of(1), (it + 1) * 100, "m$it") }),
    ) { taxon, site -> Nucleotide.genotype(calls[site][taxon]) }
    fun dosage(marker: Int) = FloatArray(40) { taxon -> calls[marker][taxon].count { it == 'A' }.toFloat() }
    fun trait(name: String, values: FloatArray) = NumericAttribute(name, AttributeType.data, values)
    return DataSet.of(
        genotypes,
        PhenotypeTable(
            listOf(
                PhenotypeTable.taxa(taxa),
                trait("one", dosage(4)),
                trait("two", dosage(2)),
                trait("noise", FloatArray(40) { random.nextGaussian().toFloat() }),
            ),
        ),
    )
}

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

    /**
     * A marker that fits a trait exactly has `p = 0` and is a test like any other (tassel-6#324): its adjusted p is 0,
     * and it counts in the family's size, in lambda GC, and in lambda's number of tests. Under `genotype` the exact
     * fits' dominance tests have no statistic and are `Ok` with `NaN`; those stay out.
     */
    @Test
    fun anExactFitCountsInItsFamilyAndInLambda() = runTest {
        val data = AssociationData.of(exactFitDesign())
        for (encoding in listOf(MarkerEncoding.additive, MarkerEncoding.genotype)) {
            for (correction in listOf(PValueCorrection.bh, PValueCorrection.bonferroni)) {
                val options = GlmOptions(marker = MarkerOptions(encoding = encoding), correction = correction)
                val table = glmTable(data, GenotypeMarkerSource.of(data.data), options)
                val main = table.records.toList().distinctBy { it.trait to it.markerIndex }.groupBy { it.trait }
                fun exact(trait: String) = main.getValue(trait).filter { it.p == 0.0 }.map { it.marker }
                assertEquals(listOf("m4"), exact("one"), "$encoding")
                assertEquals(listOf("m2", "m6"), exact("two"), "$encoding")
                assertEquals(emptyList(), exact("noise"), "$encoding")

                val families = table.records.filter { it.status == AssociationStatus.Ok && !it.p.isNaN() }.toList()
                    .groupBy { it.trait to it.test }
                for ((family, tests) in families) {
                    val p = tests.map { it.p }
                    val expected = when (correction) {
                        PValueCorrection.bh -> naiveBh(p)
                        else -> p.map { minOf(1.0, it * p.size) }
                    }
                    tests.zip(expected).forEach { (record, adjusted) ->
                        val where = "$encoding $correction $family ${record.marker}"
                        val actual = record.pAdjusted
                        assertTrue(abs(actual - adjusted) <= 1e-12 * adjusted, "$where: $actual vs $adjusted")
                        if (record.p == 0.0) assertEquals(Double.NEGATIVE_INFINITY, record.log10PAdjusted, where)
                    }
                }
                val near = main.getValue("two").single { it.marker == "m7" }
                assertTrue(near.p > 0 && near.pAdjusted < 0.01, "m7 is below Bonferroni's cap: ${near.pAdjusted}")
                val left = table.records.filter { it.status == AssociationStatus.Ok && it.p.isNaN() }.toList()
                assertEquals(encoding == MarkerEncoding.genotype, left.isNotEmpty(), "$encoding: Ok without a p")
                assertTrue(left.all { it.log10PAdjusted.isNaN() }, "$encoding: a test without a p is not adjusted")

                assertEquals(listOf("one", "two", "noise"), table.summary.inflation.map { it.trait })
                for (inflation in table.summary.inflation) {
                    // Eight of the nine markers vary. The median p of eight tests is the mean of the 4th and 5th.
                    val p = main.getValue(inflation.trait).filter { it.marker != "m8" }.map { it.p }.sorted()
                    assertEquals(8, inflation.tests, "$encoding ${inflation.trait}")
                    val expected = genomicInflation((p[3] + p[4]) / 2)
                    assertTrue(abs(inflation.lambda - expected) <= 1e-9 * expected, "$encoding $inflation, $expected")
                }
            }
        }
    }

    @Test
    fun aTraitWithOnlyExactFitsHasZerosAndAnInfiniteLambda() = runTest {
        for (correction in listOf(PValueCorrection.bh, PValueCorrection.bonferroni)) {
            val collector = AssociationCollector(correction = correction, traits = listOf("y"))
            val exact = List(3) {
                AssociationRecord("y", it, "m$it", "1", it, p = 0.0, log10P = Double.NEGATIVE_INFINITY)
            }
            val untested = AssociationRecord("y", 3, "m3", "1", 3)
            collector.accept(AssociationChunk(0, exact + untested))
            val table = collector.finish(AnalysisProvenance("glm", parameters = mapOf("report" to "modern")))
            assertEquals(listOf(0.0, 0.0, 0.0, Double.NaN), table.records.map { it.pAdjusted }.toList())
            assertEquals(listOf(GenomicInflation("y", 3, Double.POSITIVE_INFINITY)), table.summary.inflation)
            assertEquals(listOf("glm: y: lambda GC = Infinity over 3 markers"), table.notes)
            val lines = buildString { table.writeModernStatistics(this) }.lines()
            assertContains(lines, "##lambda_gc.y=Infinity")
            val cells = lines.first { "\tm0\t" in it }.split('\t')
            assertEquals("0.0", cells[MODERN_COLUMNS.indexOf("p_adjusted")])
            assertEquals("-Infinity", cells[MODERN_COLUMNS.indexOf("log10_p_adjusted")])
        }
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
