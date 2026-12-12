package net.maizegenetics.tassel.association.validation

import net.maizegenetics.tassel.association.AssociationData
import net.maizegenetics.tassel.association.AssociationRecord
import net.maizegenetics.tassel.association.AssociationSpec
import net.maizegenetics.tassel.association.AssociationTable
import net.maizegenetics.tassel.association.GenotypeMarkerSource
import net.maizegenetics.tassel.association.GlmKernel
import net.maizegenetics.tassel.association.GlmOptions
import net.maizegenetics.tassel.association.MlmOptions
import net.maizegenetics.tassel.association.glmTable
import net.maizegenetics.tassel.association.mlmTable
import net.maizegenetics.tassel.dataset.DataSet
import net.maizegenetics.tassel.distance.DistanceMatrix
import net.maizegenetics.tassel.genotype.GenotypeTable
import net.maizegenetics.tassel.genotype.InMemoryGenotypeTable
import net.maizegenetics.tassel.genotype.Nucleotide
import net.maizegenetics.tassel.phenotype.PhenotypeAttribute
import net.maizegenetics.tassel.phenotype.PhenotypeTable
import net.maizegenetics.tassel.position.Chromosome
import net.maizegenetics.tassel.position.Position
import net.maizegenetics.tassel.position.PositionList
import net.maizegenetics.tassel.taxa.TaxaList
import net.maizegenetics.tassel.testing.environmentVariable
import kotlin.math.abs
import kotlin.math.exp
import kotlin.math.ln
import kotlin.math.max
import kotlin.test.assertEquals
import kotlin.test.assertTrue

/**
 * Inputs, runs, and comparisons shared by the statistical validation suites (tassel-6#204, ADR-0029 kind 3).
 *
 * The long simulations run at their full size when Gradle is given `-Ptassel.longValidation=true`, which reaches every
 * test runtime as the [LONG_VALIDATION_ENV] environment variable (`tassel-core/build.gradle.kts`). Without it they run at
 * a size that keeps `./gradlew check` fast.
 */
internal object Validation {
    const val LONG_VALIDATION_ENV = "TASSEL_LONG_VALIDATION"

    /** Whether this run is the long validation run. */
    val long: Boolean by lazy { environmentVariable(LONG_VALIDATION_ENV) == "true" }

    /**
     * A genotype table from IUPAC-free two-letter calls, one string per site with calls separated by spaces, for
     * [taxa]. Site `i` is `m<i>` on chromosome 1 at position `100 (i + 1)`.
     */
    fun genotypes(sites: List<String>, taxa: List<String>): InMemoryGenotypeTable {
        val calls = sites.map { site -> site.split(" ").map { Nucleotide.genotype(it) } }
        calls.forEach { require(it.size == taxa.size) { "a site has ${it.size} calls for ${taxa.size} taxa" } }
        return InMemoryGenotypeTable.of(
            TaxaList.of(taxa),
            PositionList(sites.indices.map { Position(Chromosome.of(1), (it + 1) * 100, "m$it") }),
        ) { taxon, site -> calls[site][taxon] }
    }

    /** [table] with its taxa in the order [order] gives (indices into [table]'s taxa), sharing its calls. */
    fun reorderTaxa(table: GenotypeTable, order: List<Int>): GenotypeTable = InMemoryGenotypeTable.of(
        TaxaList.of(order.map { table.taxa.names[it] }),
        table.positions,
    ) { taxon, site -> table.genotype(order[taxon], site) }

    /** The sites [range] of [table], sharing its calls. */
    fun sites(table: GenotypeTable, range: IntRange): GenotypeTable = InMemoryGenotypeTable.of(
        table.taxa,
        PositionList(range.map { table.positions[it] }),
    ) { taxon, site -> table.genotype(taxon, range.first + site) }

    /** [table] with the calls of [rows] (taxon indices) at [site] set to missing. */
    fun withMissingCalls(table: GenotypeTable, site: Int, rows: Set<Int>): GenotypeTable =
        InMemoryGenotypeTable.of(table.taxa, table.positions) { taxon, s ->
            if (s == site && taxon in rows) Nucleotide.genotype("NN") else table.genotype(taxon, s)
        }

    fun phenotype(taxa: List<String>, vararg attributes: PhenotypeAttribute): PhenotypeTable =
        PhenotypeTable(listOf<PhenotypeAttribute>(PhenotypeTable.taxa(taxa)) + attributes)

    /** [table]'s rows in the order [rows] gives (row indices), every attribute kept. */
    fun selectRows(table: PhenotypeTable, rows: List<Int>): PhenotypeTable = table.selectRows(rows.toIntArray())

    suspend fun data(
        genotypes: GenotypeTable,
        phenotype: PhenotypeTable,
        spec: AssociationSpec = AssociationSpec(),
    ): AssociationData = AssociationData.of(DataSet.of(genotypes, phenotype), spec)

    suspend fun glm(
        data: AssociationData,
        options: GlmOptions = GlmOptions(),
        kernel: GlmKernel = GlmKernel.Fast,
        workers: Int = 1,
    ): AssociationTable =
        glmTable(data, GenotypeMarkerSource.of(data.data), options, kernel = kernel, workers = workers)

    suspend fun mlm(
        data: AssociationData,
        kinship: DistanceMatrix,
        options: MlmOptions = MlmOptions(),
        workers: Int = 1,
    ): AssociationTable = mlmTable(data, kinship, GenotypeMarkerSource.of(data.data), options, workers = workers)

    /** The records of [table] for [trait], in table order. */
    fun AssociationTable.recordsOf(trait: String): List<AssociationRecord> =
        records.filter { it.trait == trait }.toList()

    /** The records of [table] at [markerIndex], in table order. */
    fun AssociationTable.recordsAt(markerIndex: Int): List<AssociationRecord> =
        records.filter { it.markerIndex == markerIndex }.toList()

    /**
     * Asserts that two runs agree: identity, status, test, counts, and degrees of freedom exactly; statistics,
     * estimates, and variance components to [relative] (ADR-0029's starting `rel 1e-8` for GLM unless a test says
     * otherwise); `log10 p` to [relative] or to `abs 1e-8` when it is beyond `-1`. `NaN` agrees only with `NaN`.
     * [message] is a free-text field and is compared only when [compareMessages].
     */
    fun assertRecordsAgree(
        expected: List<AssociationRecord>,
        actual: List<AssociationRecord>,
        what: String,
        relative: Double = 1e-8,
        compareMessages: Boolean = true,
    ) {
        assertEquals(expected.size, actual.size, "$what: record count")
        for (i in expected.indices) {
            val e = expected[i]
            val a = actual[i]
            val where = "$what: ${e.trait} ${e.marker} ${e.test}"
            assertEquals(identity(e), identity(a), "$where: identity")
            assertEquals(e.status, a.status, "$where: status")
            assertEquals(e.skipReason, a.skipReason, "$where: skip reason")
            assertEquals(e.observations, a.observations, "$where: observations")
            assertEquals(e.taxa, a.taxa, "$where: taxa")
            assertEquals(e.minorObs, a.minorObs, "$where: minorObs")
            assertEquals(e.alleleCount, a.alleleCount, "$where: allele count")
            assertEquals(e.minorAlleleCount, a.minorAlleleCount, "$where: minor allele count")
            assertEquals(e.effectAllele, a.effectAllele, "$where: effect allele")
            assertEquals(e.comparisonAllele, a.comparisonAllele, "$where: comparison allele")
            assertEquals(e.flags, a.flags, "$where: flags")
            if (compareMessages) assertEquals(e.message, a.message, "$where: message")
            assertSame(e.numeratorDf, a.numeratorDf, "$where: numerator df")
            assertSame(e.denominatorDf, a.denominatorDf, "$where: denominator df")
            assertSame(e.modelDf, a.modelDf, "$where: model df")
            val numbers = listOf(
                "statistic" to (e.statistic to a.statistic),
                "p" to (e.p to a.p),
                "effect" to (e.effect to a.effect),
                "standard error" to (e.standardError to a.standardError),
                "R2" to (e.rSquared to a.rSquared),
                "marker MS" to (e.markerMeanSquare to a.markerMeanSquare),
                "error MS" to (e.errorMeanSquare to a.errorMeanSquare),
                "genetic variance" to (e.geneticVariance to a.geneticVariance),
                "residual variance" to (e.residualVariance to a.residualVariance),
                "heritability" to (e.heritability to a.heritability),
                "log likelihood" to (e.logLikelihood to a.logLikelihood),
            )
            for ((name, pair) in numbers) assertClose(pair.first, pair.second, relative, "$where: $name")
            assertLog10Close(e.log10P, a.log10P, relative, "$where: log10 p")
        }
    }

    private fun identity(r: AssociationRecord) =
        listOf(r.trait, r.markerIndex, r.marker, r.chromosome, r.position, r.model, r.test, r.encoding)

    private fun assertSame(expected: Double, actual: Double, what: String) {
        if (expected.isNaN() && actual.isNaN()) return
        assertEquals(expected, actual, what)
    }

    /** Relative agreement, with `NaN` equal only to `NaN` and an infinity only to itself. */
    fun assertClose(expected: Double, actual: Double, relative: Double, what: String) {
        if (expected.isNaN() || actual.isNaN()) {
            assertTrue(expected.isNaN() && actual.isNaN(), "$what: expected $expected, got $actual")
            return
        }
        if (expected.isInfinite() || actual.isInfinite()) {
            assertEquals(expected, actual, what)
            return
        }
        val scale = max(abs(expected), 1e-300)
        assertTrue(abs(expected - actual) <= relative * scale, "$what: expected $expected, got $actual")
    }

    /** `log10 p` agrees relatively near 0 and to `abs 1e-8` once it is past `-1` (ADR-0029's absolute rule). */
    fun assertLog10Close(expected: Double, actual: Double, relative: Double, what: String) {
        if (expected.isNaN() || actual.isNaN() || expected.isInfinite() || actual.isInfinite() || expected > -1.0) {
            assertClose(expected, actual, relative, what)
        } else {
            assertTrue(abs(expected - actual) <= 1e-8, "$what: expected $expected, got $actual")
        }
    }

    /**
     * The exact two-sided acceptance region `[lower, upper]` of a binomial count with [trials] and success probability
     * [p] at level [alpha]: `lower` is the largest `k` with `P(X < k) <= alpha / 2`, `upper` the smallest with
     * `P(X > upper) <= alpha / 2`. Computed from log probabilities, so it works for millions of trials.
     */
    fun binomialAcceptance(trials: Int, p: Double, alpha: Double): IntRange {
        require(trials > 0 && p > 0.0 && p < 1.0 && alpha > 0.0 && alpha < 1.0)
        val logP = ln(p)
        val logQ = ln(1.0 - p)
        val pmf = DoubleArray(trials + 1)
        // log C(n, k) by the recurrence C(n, k) = C(n, k - 1) (n - k + 1) / k.
        var logChoose = 0.0
        for (k in 0..trials) {
            if (k > 0) logChoose += ln((trials - k + 1).toDouble()) - ln(k.toDouble())
            pmf[k] = exp(logChoose + k * logP + (trials - k) * logQ)
        }
        var lower = 0
        var below = 0.0
        while (lower < trials && below + pmf[lower] <= alpha / 2) below += pmf[lower++]
        var upper = trials
        var above = 0.0
        while (upper > 0 && above + pmf[upper] <= alpha / 2) above += pmf[upper--]
        return lower..upper
    }
}
