package net.maizegenetics.tassel.association

import kotlinx.coroutines.test.runTest
import net.maizegenetics.tassel.genotype.InMemoryGenotypeTable
import net.maizegenetics.tassel.genotype.Nucleotide
import net.maizegenetics.tassel.join.GenotypePhenotype
import net.maizegenetics.tassel.join.alignGenotypePhenotype
import net.maizegenetics.tassel.phenotype.AttributeType
import net.maizegenetics.tassel.phenotype.NumericAttribute
import net.maizegenetics.tassel.phenotype.PhenotypeAttribute
import net.maizegenetics.tassel.phenotype.PhenotypeTable
import net.maizegenetics.tassel.position.Chromosome
import net.maizegenetics.tassel.position.Position
import net.maizegenetics.tassel.position.PositionList
import net.maizegenetics.tassel.taxa.TaxaList
import kotlin.math.abs
import kotlin.random.Random
import kotlin.test.Test
import kotlin.test.assertEquals
import kotlin.test.assertTrue
import kotlin.time.Duration.Companion.minutes

/** Asserts that [record] is a tested pair whose marker fits its trait exactly (tassel-6#321). */
internal fun assertPerfectFit(record: AssociationRecord, case: String) {
    val where = "$case ${record.marker} ${record.trait}"
    assertEquals(AssociationStatus.Ok, record.status, where)
    assertEquals(1.0, record.rSquared, "$where: r2")
    assertEquals(Double.POSITIVE_INFINITY, record.statistic, "$where: F")
    assertEquals(0.0, record.p, "$where: p")
    assertEquals(Double.NEGATIVE_INFINITY, record.log10P, "$where: log10 p")
}

/**
 * `fast-association`'s rule for a marker that fits a trait exactly ([exactFitTolerance], tassel-6#321), in every
 * [FastKernel] and under both marker models, on designs whose answers are known: a perfect fit, `r2 = 1`,
 * `F = Infinity`, `p = 0`, where TASSEL 5 computes `F` and `p` from the rounding of `r2`. `FastAssociationParityTest`
 * covers more traits, `maxP`, and every split of a scan.
 */
class FastAssociationExactFitTest {
    private companion object {
        val ENCODINGS = listOf(MarkerEncoding.additive, MarkerEncoding.additiveDominance)
    }

    private fun join(sites: List<List<String>>, vararg attributes: PhenotypeAttribute): GenotypePhenotype {
        val taxa = List(sites.first().size) { "t$it" }
        val positions = PositionList(sites.indices.map { Position(Chromosome.of(1), (it + 1) * 100, "m$it") })
        val genotypes = InMemoryGenotypeTable.of(TaxaList.of(taxa), positions) { taxon, site ->
            Nucleotide.genotype(sites[site][taxon])
        }
        return alignGenotypePhenotype(genotypes, PhenotypeTable(listOf(PhenotypeTable.taxa(taxa)) + attributes))
    }

    private fun trait(name: String, values: FloatArray) = NumericAttribute(name, AttributeType.data, values)

    private fun randomCalls(random: Random, taxa: Int) = List(taxa) { listOf("AA", "AC", "CC")[random.nextInt(3)] }

    private fun copies(call: String) = call.count { it == 'A' }

    @Test
    fun theToleranceGrowsWithTheObservations() {
        assertEquals(1e-13, exactFitTolerance(3))
        assertEquals(1e-13, exactFitTolerance(450))
        assertTrue(exactFitTolerance(451) > 1e-13)
        assertEquals(20_000 * (1.0 / (1L shl 52)), exactFitTolerance(20_000))
    }

    /**
     * At 20,000 taxa the rounding of `r2` passes `1e-13`, so a tolerance that did not grow would leave some of these
     * pairs with a finite `F`. The traits are stored exactly: small multiples of a power of two.
     */
    @Test
    fun anExactFitIsFoundInALargePanel() = runTest(timeout = 5.minutes) {
        val random = Random(9)
        val sites = List(8) { randomCalls(random, 20_000) }
        val traits = sites.mapIndexed { i, calls ->
            trait("y$i", FloatArray(calls.size) { 7f + (i + 1) * 0.5f * copies(calls[it]) })
        }
        val input = FastAssociationData.of(join(sites, *traits.toTypedArray()))
        for (encoding in ENCODINGS) {
            for (kernel in FastKernel.entries) {
                val scan = fastScan(input, FastAssociationOptions(0.0, encoding), kernel)
                assertEquals(sites.indices.map { it to "y$it" }, scan.pairs, "$encoding $kernel")
                scan.records.forEach { assertPerfectFit(it, "$encoding $kernel") }
            }
        }
    }

    /**
     * The marker model decides what fits exactly. The heterozygote of `midpoint` is halfway between the homozygotes,
     * so the dosage alone fits it; that of `classes` is not, so only the 2-df model does; and `adjusted` is the dosage
     * once the covariate is fitted. `glm`, which has its own rule, agrees on every pair, perfect or not.
     */
    @Test
    fun theMarkerModelDecidesWhatFitsExactly() = runTest {
        val sites = listOf("AA AA CC CC AC AC AA CC AC AA", "AA CC AC CC AA AC AC AA CC CC").map { it.split(" ") }
        val c = floatArrayOf(1f, 4f, 2f, 7f, 5f, 3f, 8f, 6f, 1f, 2f)
        fun classes(aa: Float, ac: Float, cc: Float) = FloatArray(10) { listOf(cc, ac, aa)[copies(sites[0][it])] }
        val joined = join(
            sites,
            trait("midpoint", classes(1f, 2f, 3f)),
            trait("classes", classes(1f, 2.5f, 3f)),
            trait("adjusted", classes(1f, 2f, 3f).also { y -> for (i in y.indices) y[i] += 0.25f * c[i] }),
            NumericAttribute("c", AttributeType.covariate, c),
        )
        val perfect = mapOf(
            MarkerEncoding.additive to setOf(0 to "midpoint", 0 to "adjusted"),
            MarkerEncoding.additiveDominance to setOf(0 to "midpoint", 0 to "classes", 0 to "adjusted"),
        )
        for ((encoding, exact) in perfect) {
            val glm = glmTable(
                AssociationData.of(joined),
                GenotypeMarkerSource.of(joined),
                GlmOptions(marker = MarkerOptions(encoding = encoding)),
            ).records.toList().distinctBy { it.markerIndex to it.trait }.associateBy { it.markerIndex to it.trait }
            for (kernel in FastKernel.entries) {
                val case = "$encoding $kernel"
                val scan = fastScan(FastAssociationData.of(joined), FastAssociationOptions(1.0, encoding), kernel)
                assertEquals(6, scan.records.size, case)
                for (r in scan.records) {
                    val pair = r.markerIndex to r.trait
                    val reference = glm.getValue(pair)
                    if (pair in exact) {
                        assertPerfectFit(r, case)
                        assertEquals(Double.POSITIVE_INFINITY, reference.statistic, "$case glm $pair")
                        assertEquals(0.0, reference.p, "$case glm $pair")
                    } else {
                        assertTrue(r.rSquared < 1 && r.p > 0, "$case $pair: r2 ${r.rSquared}, p ${r.p}")
                        assertEquals(reference.statistic, r.statistic, 1e-10 * reference.statistic, "$case $pair: F")
                        assertEquals(reference.p, r.p, 1e-10, "$case $pair: p")
                    }
                }
                val none = fastScan(FastAssociationData.of(joined), FastAssociationOptions(0.0, encoding), kernel)
                assertEquals(exact, none.pairs.toSet(), "$case maxP 0")
            }
        }
    }

    /**
     * A residual the scan can resolve is not rounding. `100.1 + 0.3 x copies` is not exactly the dosage once stored as
     * a `float`: it leaves `1 - r2` of a few `1e-11`, and `F` is that of the residual, computed here from the
     * residuals themselves. TASSEL 5's `F` for such a pair is kept.
     */
    @Test
    fun aSmallResidualIsNotAnExactFit() = runTest {
        val calls = randomCalls(Random(9), 40)
        val n = calls.size
        val y = FloatArray(n) { (100.1 + 0.3 * copies(calls[it])).toFloat() }
        val input = FastAssociationData.of(join(listOf(calls), trait("y", y)))

        val meanX = calls.sumOf { copies(it) } / n.toDouble()
        val meanY = y.sumOf { it.toDouble() } / n
        val dx = DoubleArray(n) { copies(calls[it]) - meanX }
        val dy = DoubleArray(n) { y[it] - meanY }
        val slope = dx.indices.sumOf { dx[it] * dy[it] } / dx.sumOf { it * it }
        val left = dx.indices.sumOf { i -> (dy[i] - slope * dx[i]).let { it * it } } / dy.sumOf { it * it }
        assertTrue(left > 100 * exactFitTolerance(n) && left < 1e-9, "1 - r2 = $left")
        val f = (1 - left) / left * (n - 2)

        for (kernel in FastKernel.entries) {
            val record = fastScan(input, FastAssociationOptions(1e-12), kernel).records.single()
            assertTrue(record.rSquared < 1, "$kernel: r2 ${record.rSquared}")
            // The scan has 1 - r2 to its rounding, exactFitTolerance at most.
            val tolerance = 2 * exactFitTolerance(n) / left
            assertTrue(abs(record.statistic / f - 1) < tolerance, "$kernel: F ${record.statistic}, not $f")
            assertTrue(record.p > 0 && record.log10P.isFinite(), "$kernel: p ${record.p}, log10 p ${record.log10P}")
            assertEquals(emptyList(), fastScan(input, FastAssociationOptions(0.0), kernel).records, "$kernel maxP 0")
        }
    }

    /** The compact report prints a perfect fit as `r2` 1 and `p` 0, rounded as `-export` writes it and in full. */
    @Test
    fun theReportPrintsAPerfectFit() = runTest {
        val random = Random(9)
        val sites = List(12) { randomCalls(random, 40) }
        val traits = sites.mapIndexed { i, calls ->
            trait("y$i", FloatArray(calls.size) { 7f + 3 * copies(calls[it]) })
        }
        val input = FastAssociationData.of(join(sites, *traits.toTypedArray()))
        for ((form, r2, p) in listOf(Triple(NumberForm.Tassel, "1", "0"), Triple(NumberForm.Full, "1.0", "0.0"))) {
            val table = fastAssociationTable(input, FastAssociationOptions(0.0))
            val rows = buildString { table.writeFastAssociation(this, form) }.trimEnd().lines().drop(1)
            val expected = sites.indices.map { listOf("y$it", "m$it", "1", "${(it + 1) * 100}", "1", r2, p) }
            assertEquals(expected, rows.map { it.split('\t') }, "$form")
        }
    }
}
