package net.maizegenetics.tassel.association

import kotlinx.coroutines.test.runTest
import kotlinx.io.Buffer
import net.maizegenetics.tassel.genotype.InMemoryGenotypeTable
import net.maizegenetics.tassel.genotype.Nucleotide
import net.maizegenetics.tassel.io.HapMap
import net.maizegenetics.tassel.join.JoinType
import net.maizegenetics.tassel.join.alignGenotypePhenotype
import net.maizegenetics.tassel.phenotype.AttributeType
import net.maizegenetics.tassel.phenotype.NumericAttribute
import net.maizegenetics.tassel.phenotype.PhenotypeFiles
import net.maizegenetics.tassel.phenotype.PhenotypeTable
import net.maizegenetics.tassel.position.Chromosome
import net.maizegenetics.tassel.position.Position
import net.maizegenetics.tassel.position.PositionList
import net.maizegenetics.tassel.taxa.TaxaList
import net.maizegenetics.tassel.testing.TestData
import net.maizegenetics.tassel.testing.sha256
import kotlin.math.abs
import kotlin.math.nextDown
import kotlin.math.nextUp
import kotlin.math.ulp
import kotlin.random.Random
import kotlin.test.Test
import kotlin.test.assertEquals
import kotlin.test.assertNotEquals
import kotlin.test.assertTrue
import kotlin.test.fail
import kotlin.time.Duration.Companion.minutes

/**
 * The gate for FastAssociation kernels (tassel-6#283). Every [FastKernel] must make the decisions
 * [FastKernel.Reference] makes: the same pairs in the same order with the same df, counts, and thresholds, and `r2`,
 * `F`, and `p` within [FastAssociationParity]'s bounds. A new kernel is covered as soon as it is an entry of the enum.
 *
 * Kernels share the base model's QR, the marker coding, and the thresholds with the reference, so agreeing with it is
 * not enough: each is also held to [FastDesign]'s own fit of every pair, and in [FastAssociationTest] and
 * [FastAssociationDominanceTest] to the TASSEL 5 goldens and R's fits.
 */
class FastAssociationParityTest {
    private companion object {
        val HEAVY = 5.minutes
        val ENCODINGS = listOf(MarkerEncoding.additive, MarkerEncoding.additiveDominance)
        const val WHOLE = FastAssociationOptions.DEFAULT_CHUNK_RECORDS

        /** Workers, block size, and chunk records. The 43 markers divide evenly into none of the blocks or bands. */
        val SPLITS = listOf(
            Triple(3, 7, WHOLE),
            Triple(8, 1, WHOLE),
            Triple(2, 10_000, WHOLE),
            Triple(16, 5, WHOLE),
            Triple(64, 10_000, WHOLE),
            // Runs shorter than a block: one marker per worker, and a few markers for an uneven share of the workers.
            Triple(1, 10_000, 1),
            Triple(5, 17, 1),
            Triple(4, 17, 70),
        )
    }

    /** Every kernel gives the reference's result, and exactly the same records however the scan is split. */
    private suspend fun assertParity(input: FastAssociationData, options: FastAssociationOptions, case: String) {
        val reference = fastScan(input, options)
        for (kernel in FastKernel.entries) {
            val whole = fastScan(input, options, kernel)
            FastAssociationParity.assertAgree(reference, whole, "$case $kernel")
            for ((workers, blockSize, chunkRecords) in SPLITS) {
                val split = options.copy(blockSize = blockSize, chunkRecords = chunkRecords)
                val scan = fastScan(input, split, kernel, workers)
                val where = "$case $kernel workers $workers, block $blockSize, chunk $chunkRecords"
                FastAssociationParity.assertAgree(reference, scan, where)
                assertEquals(whole.records, scan.records, where)
            }
        }
    }

    /** Every kernel tests the pairs [design]'s own fit can test, with its df, and agrees on `r2`, `F`, and `p`. */
    private suspend fun assertMatchesOls(design: FastDesign, encoding: MarkerEncoding, join: JoinType) {
        val fits = design.fit(encoding, join)
        for (kernel in FastKernel.entries) {
            val scan = fastScan(design.input(join), FastAssociationOptions(1.0, encoding), kernel)
            val case = "$encoding $join $kernel"
            assertEquals(fits.records.map { it.marker to it.trait }, scan.pairs, "$case: tested pairs")
            assertEquals(fits.errorDf, scan.summary.errorDf, "$case: error df")
            assertEquals(fits.invariantMarkers, scan.summary.invariantMarkers, "$case: invariant markers")
            assertEquals(fits.oneDfMarkers, scan.summary.oneDfMarkers, "$case: 1-df markers")
            assertEquals(listOf("flat", "byLevel"), scan.summary.constantTraits, "$case: constant traits")
            fits.records.zip(scan.records) { fit, record ->
                val where = "$case ${record.marker} ${record.trait}"
                assertEquals(fit.df.toDouble(), record.numeratorDf, "$where: df")
                assertEquals(fit.errorDf.toDouble(), record.denominatorDf, "$where: error df")
                for ((name, ols, actual) in listOf(
                    Triple("r2", fit.r2, record.rSquared),
                    Triple("F", fit.f, record.statistic),
                    Triple("p", fit.p, record.p),
                )) {
                    if (!FastAssociationParity.near(ols, actual, fit.r2)) fail("$where $name: OLS $ols, scan $actual")
                }
            }
        }
    }

    /**
     * Scans with `maxP` at and next to the p-value of each of [records], where one bit of `r2` decides whether the pair
     * is reported. Every kernel must keep exactly the pairs of the unfiltered reference scan whose `r2` reaches the
     * threshold, so a kernel that rounds differently has to settle such pairs as the reference does. Returns how many
     * pairs fell within 4 ulps of the threshold on each side: below it, and at or above it.
     */
    private suspend fun assertThresholds(
        input: FastAssociationData,
        encoding: MarkerEncoding,
        records: (FastScan) -> List<AssociationRecord>,
    ): Pair<Int, Int> {
        val all = fastScan(input, FastAssociationOptions(1.0, encoding))
        var below = 0
        var reached = 0
        for (record in records(all)) {
            for (maxP in listOf(record.p.nextDown(), record.p, record.p.nextUp().coerceAtMost(1.0))) {
                val options = FastAssociationOptions(maxP, encoding)
                for (kernel in FastKernel.entries) {
                    val scan = fastScan(input, options, kernel, workers = 3)
                    val expected = FastScan(all.records.filter { it.rSquared >= scan.threshold(it) }, scan.summary)
                    FastAssociationParity.assertAgree(expected, scan, "$encoding $kernel maxP $maxP")
                    if (kernel == FastKernel.Reference) assertEquals(expected.records, scan.records)
                    val ulps = (record.rSquared - scan.threshold(record)) / record.rSquared.ulp
                    if (ulps in -4.0..<0.0) below++
                    if (ulps in 0.0..4.0) reached++
                }
                // The r2 threshold is maxP's, so past rounding the pairs kept are those with p <= maxP.
                val scan = fastScan(input, options)
                val clear = all.records.filter { abs(it.p - maxP) > 1e-9 * maxP }
                val kept = scan.pairs.toSet()
                for (r in clear) assertEquals(r.p <= maxP, (r.markerIndex to r.trait) in kept, "p ${r.p}, maxP $maxP")
            }
        }
        return below to reached
    }

    @Test
    fun everyKernelMatchesTheReferenceHoweverTheScanIsSplit() = runTest(timeout = HEAVY) {
        for (join in JoinType.entries) {
            val input = FastDesign(seed = 1).input(join)
            for (encoding in ENCODINGS) {
                for (maxP in listOf(1.0, 0.05, FastAssociationOptions.DEFAULT_MAX_P, 0.0)) {
                    assertParity(input, FastAssociationOptions(maxP, encoding), "$join $encoding maxP $maxP")
                }
            }
        }
    }

    @Test
    fun everyKernelMatchesTheReferenceOnTheSyntheticGoldenInputs() = runTest(timeout = HEAVY) {
        val traits = PhenotypeFiles.read(buffer("association/fast_synthetic_traits.txt")).table
        for (sites in listOf("association/glm_synthetic.hmp.txt", "association/fast_dominance_edges.hmp.txt")) {
            val genotypes = HapMap.read(buffer(sites))
            for (join in JoinType.entries) {
                val input = FastAssociationData.of(alignGenotypePhenotype(genotypes, traits, join))
                for (encoding in ENCODINGS) {
                    assertParity(input, FastAssociationOptions(1.0, encoding), "$sites $join $encoding")
                    assertThresholds(input, encoding) { it.records }
                }
            }
        }
    }

    /** Rank reduction, missing calls, invariant and all-missing markers, and constant traits against a separate fit. */
    @Test
    fun everyKernelMatchesAnIndependentFit() = runTest(timeout = HEAVY) {
        for (seed in 1..3) {
            for (join in JoinType.entries) {
                for (encoding in ENCODINGS) assertMatchesOls(FastDesign(seed), encoding, join)
            }
        }
        // The panel has what it is there to test: markers of each kind that are not tested, and of each df.
        val tested = FastDesign(1).fit(MarkerEncoding.additiveDominance, JoinType.intersect).records
            .associate { FastMarkerKind.entries[it.marker % FastMarkerKind.entries.size] to it.df }
        val df = mapOf(
            FastMarkerKind.Complete to 2,
            FastMarkerKind.SomeMissing to 2,
            FastMarkerKind.MostlyMissing to 2,
            FastMarkerKind.NoHets to 1,
            FastMarkerKind.TwoClasses to 1,
            FastMarkerKind.Multiallelic to 2,
            FastMarkerKind.HalfCalls to 2,
            FastMarkerKind.Singleton to 1,
        )
        assertEquals(df, tested)
    }

    /** More traits than markers and an error df of its own, unfiltered: a run is one marker per worker. */
    @Test
    fun everyKernelMatchesOnManyTraits() = runTest(timeout = HEAVY) {
        val design = FastDesign(seed = 4, traits = 131)
        val input = design.input(JoinType.union)
        for (encoding in ENCODINGS) {
            assertMatchesOls(design, encoding, JoinType.union)
            assertParity(input, FastAssociationOptions(1.0, encoding), "many traits $encoding")
            assertParity(input, FastAssociationOptions(0.01, encoding), "many traits $encoding maxP 0.01")
        }
    }

    @Test
    fun noKernelCrossesAThreshold() = runTest(timeout = HEAVY) {
        val input = FastDesign(seed = 2).input(JoinType.union)
        for (encoding in ENCODINGS) {
            val (below, reached) = assertThresholds(input, encoding) { scan ->
                // The strongest pairs, where thresholds are set in practice, and a spread of the others, of either df.
                val byP = scan.records.sortedBy { it.p }
                byP.take(40) + byP.drop(40).filterIndexed { i, _ -> i % 7 == 0 }
            }
            // The thresholds are where they are meant to be: a last-bit error in r2 would move some pair across.
            assertTrue(below > 10 && reached > 10, "$encoding: $below pairs just below, $reached at or just above")
        }
    }

    /**
     * Traits that are a marker's dosage: `r2` is 1 to rounding, on either side of it. Every kernel reports each as a
     * perfect fit at any `maxP`, and at `maxP = 0` nothing else (tassel-6#321).
     */
    @Test
    fun everyKernelKeepsExactFits() = runTest {
        val random = Random(9)
        val taxa = List(40) { "t$it" }
        val calls = List(30) { List(taxa.size) { listOf("AA", "AC", "CC")[random.nextInt(3)] } }
        val sites = PositionList(calls.indices.map { Position(Chromosome.of(1), it + 1, "m$it") })
        val genotypes = InMemoryGenotypeTable.of(TaxaList.of(taxa), sites) { taxon, site ->
            Nucleotide.genotype(calls[site][taxon])
        }
        val dosages = calls.mapIndexed { i, marker ->
            val y = FloatArray(taxa.size) { t -> 7f + 3 * marker[t].count { it == 'A' } }
            NumericAttribute("y$i", AttributeType.data, y)
        }
        val phenotype = PhenotypeTable(listOf(PhenotypeTable.taxa(taxa)) + dosages)
        val input = FastAssociationData.of(alignGenotypePhenotype(genotypes, phenotype))
        for (encoding in ENCODINGS) {
            for (maxP in listOf(1.0, 1e-12, 0.0)) {
                val options = FastAssociationOptions(maxP, encoding)
                assertParity(input, options, "exact fits $encoding maxP $maxP")
                for (kernel in FastKernel.entries) {
                    val case = "$encoding $kernel maxP $maxP"
                    val records = fastScan(input, options, kernel).records
                    val (exact, others) = records.partition { it.markerIndex == input.traits.indexOf(it.trait) }
                    assertEquals(input.traits, exact.map { it.trait }, case)
                    exact.forEach { assertPerfectFit(it, case) }
                    if (maxP == 0.0) assertEquals(emptyList(), others, case)
                    assertTrue(others.all { it.rSquared < 1 && it.statistic.isFinite() && it.p > 0 }, case)
                }
            }
        }
    }

    /** A covariate that is the sum of two others changes nothing: the base model's rank and df leave it out. */
    @Test
    fun aCollinearCovariateChangesNothing() = runTest {
        val design = FastDesign(seed = 3)
        val all = design.input(JoinType.intersect)
        val two = design.input(JoinType.intersect, AssociationSpec(covariates = listOf("c1", "c2")))
        assertEquals(listOf("c1", "c2", "c3"), all.covariates)
        for (encoding in ENCODINGS) {
            val options = FastAssociationOptions(1.0, encoding)
            for (kernel in FastKernel.entries) {
                val expected = fastScan(two, options, kernel)
                FastAssociationParity.assertAgree(expected, fastScan(all, options, kernel), "$encoding $kernel")
            }
        }
    }

    /**
     * The reference's `r2` and `F` bit for bit, which use only operations IEEE 754 defines exactly, so the hash is the
     * same on every platform. If a bug fix moves it, the failure prints the new hash; update it only after the golden
     * and oracle suites pass. It was taken on the scan as it was before tassel-6#283.
     */
    @Test
    fun theReferenceKeepsItsArithmetic() = runTest {
        val hashes = ENCODINGS.associateWith { encoding ->
            val scan = fastScan(FastDesign(seed = 1).input(JoinType.union), FastAssociationOptions(1.0, encoding))
            sha256(
                scan.records.joinToString("\n") { r ->
                    listOf(r.marker, r.trait, r.numeratorDf.toInt(), r.rSquared.toRawBits(), r.statistic.toRawBits())
                        .joinToString("\t")
                }.encodeToByteArray(),
            )
        }
        assertEquals(PINNED, hashes)
    }

    /** The comparison these tests rest on sees each kind of change a kernel could make. */
    @Test
    fun theComparisonFindsDifferences() = runTest {
        val input = FastDesign(seed = 1).input(JoinType.intersect)
        val scan = fastScan(input, FastAssociationOptions(1.0, MarkerEncoding.additiveDominance))
        fun differ(what: String, change: (MutableList<AssociationRecord>) -> Unit) {
            val changed = FastScan(scan.records.toMutableList().also(change), scan.summary)
            assertNotEquals(emptyList(), FastAssociationParity.differences(scan, changed), what)
        }
        assertEquals(emptyList(), FastAssociationParity.differences(scan, scan))
        val strong = scan.records.indexOf(scan.records.maxBy { it.rSquared })
        fun edit(records: MutableList<AssociationRecord>, change: (AssociationRecord) -> AssociationRecord) {
            records[strong] = change(records[strong])
        }
        differ("a pair lost") { it.removeAt(strong) }
        differ("a pair gained") { it.add(it.last().copy(trait = "other")) }
        differ("order") { it.reverse() }
        differ("r2") { records -> edit(records) { it.copy(rSquared = it.rSquared * (1 + 1e-9)) } }
        differ("F") { records -> edit(records) { it.copy(statistic = it.statistic * (1 + 1e-9)) } }
        differ("p") { records -> edit(records) { it.copy(p = it.p * (1 + 1e-9)) } }
        differ("df") { records -> edit(records) { it.copy(numeratorDf = 3 - it.numeratorDf) } }
        // An exact fit against what rounding used to make of one: r2 alone would pass.
        val perfect = scan.records[strong].copy(
            rSquared = 1.0,
            statistic = Double.POSITIVE_INFINITY,
            p = 0.0,
            log10P = Double.NEGATIVE_INFINITY,
        )
        fun fromPerfect(record: AssociationRecord) = FastAssociationParity.differences(
            FastScan(listOf(perfect), scan.summary),
            FastScan(listOf(record), scan.summary),
        )
        assertEquals(emptyList(), fromPerfect(perfect))
        assertEquals(emptyList(), fromPerfect(perfect.copy(rSquared = 1.0.nextDown())))
        assertEquals(1, fromPerfect(perfect.copy(statistic = 1.7e17)).size, "a finite F")
        assertEquals(1, fromPerfect(perfect.copy(p = 4.9e-299)).size, "a p above 0")
        assertEquals(1, fromPerfect(perfect.copy(log10P = -298.3)).size, "a finite log10 p")
        assertEquals(1, fromPerfect(perfect.copy(p = Double.NaN)).size, "no p")
        val other = fastScan(input, FastAssociationOptions(0.5, MarkerEncoding.additiveDominance)).summary
        assertNotEquals(emptyList(), FastAssociationParity.differences(scan, FastScan(scan.records, other)), "summary")
    }

    private fun buffer(path: String) = Buffer().also { it.write(TestData.readBytes(path)) }
}

private val PINNED = mapOf(
    MarkerEncoding.additive to "6759d9043774925b33a43ec28b06ae359b868c1f2171938cd0f310f9d133272a",
    MarkerEncoding.additiveDominance to "37ebfa896151e173049f4f7f8e4f2cb7b4fc740e1243a609ec7ac979e8ad1bdc",
)
