package net.maizegenetics.tassel.association

import net.maizegenetics.tassel.genotype.InMemoryGenotypeTable
import net.maizegenetics.tassel.genotype.Nucleotide
import net.maizegenetics.tassel.join.JoinType
import net.maizegenetics.tassel.join.alignGenotypePhenotype
import net.maizegenetics.tassel.phenotype.AttributeType
import net.maizegenetics.tassel.phenotype.FactorAttribute
import net.maizegenetics.tassel.phenotype.NumericAttribute
import net.maizegenetics.tassel.phenotype.PhenotypeTable
import net.maizegenetics.tassel.position.Chromosome
import net.maizegenetics.tassel.position.Position
import net.maizegenetics.tassel.position.PositionList
import net.maizegenetics.tassel.stats.fTestPValue
import net.maizegenetics.tassel.taxa.TaxaList
import net.maizegenetics.tassel.testing.OracleManifest
import net.maizegenetics.tassel.testing.Tolerance
import kotlin.math.abs
import kotlin.math.max
import kotlin.math.sqrt
import kotlin.random.Random
import kotlin.test.assertEquals
import kotlin.test.fail

/** What one scan sent to its sink, in chunk order, and what it returned. */
internal class FastScan(val records: List<AssociationRecord>, val summary: FastAssociationSummary) {
    /** The (marker, trait) pairs, in order. */
    val pairs: List<Pair<Int, String>> get() = records.map { it.markerIndex to it.trait }

    /** The partial R^2 [record]'s test had to reach. */
    fun threshold(record: AssociationRecord): Double =
        if (record.numeratorDf == 2.0) summary.minR2TwoDf else summary.minR2
}

/** Scans [input] with [kernel], checking that the chunks are numbered 0, 1, 2, and so on. */
internal suspend fun fastScan(
    input: FastAssociationData,
    options: FastAssociationOptions,
    kernel: FastKernel = FastKernel.Reference,
    workers: Int = 1,
): FastScan {
    val chunks = ArrayList<AssociationChunk>()
    val sink = object : AssociationSink {
        override suspend fun accept(chunk: AssociationChunk) {
            chunks += chunk
        }
    }
    val summary = fastAssociation(input, options, sink, workers = workers, kernel = kernel)
    chunks.sortBy { it.sequence }
    assertEquals(chunks.indices.toList(), chunks.map { it.sequence }, "chunk sequence numbers")
    return FastScan(chunks.flatMap { it.records }, summary)
}

/**
 * How far two FastAssociation results may differ (tassel-6#283). Pairs, order, df, counts, alleles, and the summary's
 * counts and thresholds must be equal. `r2`, `F`, `p`, and `log10 p` agree to the tolerance `testdata/oracle/MANIFEST`
 * declares for the independent OLS fits. An `r2` is the square of an inner product of unit vectors, whose rounding
 * error does not shrink with it, so near zero that inner product, `sqrt(r2)`, is held to [ROOT_ROUNDING] instead. `F`
 * divides by `1 - r2`, so within [NEAR_FIT] of a perfect fit `F` and `p` are held to what [ROOT_ROUNDING] makes of
 * them. An exact fit has no rounding left (tassel-6#321): its `r2`, `F`, `p`, and `log10 p` must be equal.
 */
internal object FastAssociationParity {
    val RELATIVE: Double =
        (OracleManifest.load().tolerance("oracle/models/fast-association.tests.tsv") as Tolerance.Relative).value

    /** A bound on the error of `sqrt(r2)`: a few times `n` eps for the few hundred observations of these tests. */
    const val ROOT_ROUNDING = 1e-13

    /** `1 - r2` at or below this has too few digits left for [RELATIVE]. */
    private const val NEAR_FIT = 1e-9

    private fun identity(r: AssociationRecord) = listOf(
        r.trait, r.markerIndex, r.marker, r.chromosome, r.position, r.model, r.test, r.encoding, r.effectAllele,
        r.comparisonAllele, r.observations, r.taxa, r.alleleCount, r.alleleFrequency, r.minorAlleleCount, r.numeratorDf,
        r.denominatorDf, r.status, r.skipReason, r.message,
    )

    private fun counts(s: FastAssociationSummary) =
        listOf(s.errorDf, s.minR2, s.minR2TwoDf, s.invariantMarkers, s.oneDfMarkers, s.constantTraits)

    /** Whether [a] and [b], a statistic of a pair with this [r2], agree to the tolerance, or to [slack] if larger. */
    fun near(a: Double, b: Double, r2: Double, slack: Double = 0.0): Boolean {
        if (a.isNaN() || b.isNaN()) return a.isNaN() && b.isNaN()
        if (a == b) return true
        // Any number is within a fraction of infinity of it.
        if (a.isInfinite() || b.isInfinite()) return false
        return abs(a - b) <= maxOf(RELATIVE, 4 * ROOT_ROUNDING / sqrt(r2), slack) * max(abs(a), abs(b))
    }

    /** What differs between [reference] and [actual], a line each; empty when they agree. */
    fun differences(reference: FastScan, actual: FastScan): List<String> = buildList {
        if (counts(reference.summary) != counts(actual.summary)) {
            add("summary: ${counts(reference.summary)} vs ${counts(actual.summary)}")
        }
        val expected = reference.pairs
        val found = actual.pairs
        if (expected != found) {
            val lost = expected - found.toSet()
            val gained = found - expected.toSet()
            add("pairs: ${lost.size} lost ${lost.take(5)}, ${gained.size} gained ${gained.take(5)}, or reordered")
            return@buildList
        }
        reference.records.zip(actual.records) { r, a ->
            val where = "${r.marker} ${r.trait}"
            if (identity(r) != identity(a)) add("$where: ${identity(r)} vs ${identity(a)}")
            val r2 = max(r.rSquared, a.rSquared)
            if (!near(r.rSquared, a.rSquared, r2)) add("$where r2: ${r.rSquared} vs ${a.rSquared}")
            val left = 1 - r2
            val slack = if (left > 0 && left <= NEAR_FIT) 4 * ROOT_ROUNDING / left else 0.0
            if (!near(r.statistic, a.statistic, r2, slack)) add("$where F: ${r.statistic} vs ${a.statistic}")
            // So near 1, p goes as (1 - r2)^(error df / 2).
            if (!near(r.p, a.p, r2, slack * r.denominatorDf / 2)) add("$where p: ${r.p} vs ${a.p}")
            if (!near(r.log10P, a.log10P, r2, slack)) add("$where log10 p: ${r.log10P} vs ${a.log10P}")
        }
    }

    fun assertAgree(reference: FastScan, actual: FastScan, case: String) {
        val problems = differences(reference, actual)
        if (problems.isNotEmpty()) fail("$case: ${problems.size} differences:\n" + problems.take(20).joinToString("\n"))
    }
}

/** What a marker of a [FastDesign] is there to test. */
internal enum class FastMarkerKind {
    Complete,
    SomeMissing,
    MostlyMissing,

    /** Every call missing. */
    AllMissing,
    Monomorphic,
    MonomorphicWithMissing,

    /** Every call heterozygous or missing: both alleles at 1/2, so no dosage varies. */
    HetOnly,

    /** Homozygous for one allele in one level of the factor and for the other elsewhere: a column of the base model. */
    InTheBaseModel,

    /** No heterozygote, so the heterozygote indicator is constant. */
    NoHets,

    /** Heterozygotes and one homozygote, so the indicator is the dosage. */
    TwoClasses,
    Multiallelic,

    /** Calls with one allele missing, such as `A/N`. */
    HalfCalls,

    /** One heterozygote; every other call is the major homozygote. */
    Singleton,
}

/**
 * A panel for FastAssociation and a fit of it that shares only the F distribution's tail with the scan (tassel-6#283):
 * the calls are kept as text and coded here, and each marker's whole design `[1 | f | c1 | c2 | c1 + c2 | marker]` is
 * orthonormalized from the start.
 *
 * [markers] markers go through [FastMarkerKind] in turn. Of [taxa] taxa, the last two have a phenotype and no genotype
 * and three more have a genotype and no phenotype, so a union join has observations with no call and allele frequencies
 * from taxa that are not tested. The base model has a factor and three covariates, the third the sum of the others, and
 * is rank deficient by one. Two of the traits, `flat` and `byLevel`, are constant given the base model. Every value is
 * a multiple of 1/64, so sums are exact as stored and the inputs are the same bits on every platform.
 */
internal class FastDesign(seed: Int, taxa: Int = 61, private val markers: Int = 43, traits: Int = 11) {
    private val random = Random(seed)
    private val genotyped = taxa - 2 + 3
    private val names = List(taxa + 3) { "t$it" }
    private val rows = List(genotyped) { if (it < taxa - 2) it else it + 2 }
    private val level = IntArray(taxa) { if (it < 3) it else random.nextInt(3) }
    private val kinds = List(markers) { FastMarkerKind.entries[it % FastMarkerKind.entries.size] }

    /** `calls[marker][name index]`: two characters, or null with no genotype row. */
    private val calls: List<Array<String?>> = kinds.map { kind ->
        val byRow = markerCalls(kind)
        Array<String?>(names.size) { null }.also { all -> rows.forEachIndexed { i, name -> all[name] = byRow[i] } }
    }
    private val covariates: List<FloatArray> = run {
        val c1 = FloatArray(taxa) { sixtyFourths(200) }
        val c2 = FloatArray(taxa) { sixtyFourths(500) }
        listOf(c1, c2, FloatArray(taxa) { c1[it] + c2[it] })
    }
    private val values: Map<String, FloatArray> = buildMap {
        for (t in 0 until traits) {
            // From no signal to a strong one, on scales a factor of 64 apart.
            val causal = calls[(t * 5) % markers]
            val scale = if (t % 3 == 0) 1f else 64f
            put(
                "y$t",
                FloatArray(taxa) {
                    val copies = causal[it]?.count { c -> c == 'A' } ?: 0
                    scale * (100 + 2 * covariates[0][it] + level[it] + (t % 4) * copies + sixtyFourths(150))
                },
            )
            if (t == traits / 2) put("flat", FloatArray(taxa) { 1_000_000f })
        }
        put("byLevel", FloatArray(taxa) { 5f - 3 * level[it] })
    }
    private val phenotype = PhenotypeTable(
        listOf(PhenotypeTable.taxa(names.take(taxa))) +
            values.map { (name, y) -> NumericAttribute(name, AttributeType.data, y) } +
            FactorAttribute("f", level, listOf("a", "b", "c")) +
            covariates.mapIndexed { i, c -> NumericAttribute("c${i + 1}", AttributeType.covariate, c) },
    )
    private val genotypes = InMemoryGenotypeTable.of(
        TaxaList.of(rows.map { names[it] }),
        PositionList(List(markers) { Position(Chromosome.of(1 + it / 20), 100 * (it + 1), "m$it") }),
    ) { taxon, site -> Nucleotide.genotype(checkNotNull(calls[site][rows[taxon]])) }

    fun input(join: JoinType, spec: AssociationSpec = AssociationSpec()): FastAssociationData =
        FastAssociationData.of(alignGenotypePhenotype(genotypes, phenotype, join), spec)

    private fun sixtyFourths(bound: Int): Float = random.nextInt(-bound, bound + 1) / 64f

    private fun markerCalls(kind: FastMarkerKind): List<String> {
        val frequency = random.nextDouble(0.3, 0.7)
        fun allele() = if (random.nextDouble() < frequency) 'A' else 'C'
        fun call() = "${allele()}${allele()}"
        fun missing(rate: Double, call: String) = if (random.nextDouble() < rate) "NN" else call
        val one = random.nextInt(0, genotyped - 3)
        return List(genotyped) { row ->
            when (kind) {
                FastMarkerKind.Complete -> call()
                FastMarkerKind.SomeMissing -> missing(0.1, call())
                FastMarkerKind.MostlyMissing -> missing(0.6, call())
                FastMarkerKind.AllMissing -> "NN"
                FastMarkerKind.Monomorphic -> "GG"
                FastMarkerKind.MonomorphicWithMissing -> missing(0.3, "GG")
                FastMarkerKind.HetOnly -> missing(0.3, "AC")
                // Taxa with no phenotype have no level; their calls only move the frequency.
                FastMarkerKind.InTheBaseModel -> if (level.getOrNull(rows[row]) == 1) "AA" else "TT"
                FastMarkerKind.NoHets -> allele().let { "$it$it" }
                FastMarkerKind.TwoClasses -> if (random.nextDouble() < frequency) "AC" else "AA"
                FastMarkerKind.Multiallelic -> "ACG".let { "${it[random.nextInt(3)]}${it[random.nextInt(3)]}" }
                FastMarkerKind.HalfCalls -> listOf(call(), "AN", "NC", call(), "NN", call())[random.nextInt(6)]
                FastMarkerKind.Singleton -> if (row == one) "AC" else "CC"
            }
        }
    }

    /** The tested (marker, trait) pairs with their fit, in report order, and the counts of what was not tested. */
    class Fits(val records: List<Fit>, val errorDf: Int, val invariantMarkers: Int, val oneDfMarkers: Int)

    class Fit(val marker: Int, val trait: String, val df: Int, val errorDf: Int, val r2: Double) {
        val f: Double = r2 / df / ((1 - r2) / errorDf)
        val p: Double = fTestPValue(f, df.toDouble(), errorDf.toDouble())
    }

    /** Fits every trait but the constant ones at every marker by least squares, coding calls as TASSEL 5 does. */
    fun fit(encoding: MarkerEncoding, join: JoinType): Fits {
        val phenotyped = values.getValue("flat").indices
        val observations = if (join == JoinType.union) phenotyped.toList() else phenotyped.filter { it in rows }
        val counted = if (join == JoinType.union) rows else rows.filter { it in phenotyped }
        val base = listOf(DoubleArray(observations.size) { 1.0 }) +
            (1..2).map { l -> DoubleArray(observations.size) { if (level[observations[it]] == l) 1.0 else 0.0 } } +
            covariates.map { c -> DoubleArray(observations.size) { c[observations[it]].toDouble() } }
        val fits = ArrayList<Fit>()
        var invariant = 0
        var oneDf = 0
        var errorDf = 0
        for (marker in 0 until markers) {
            val (dosage, het) = columns(marker, observations, counted, encoding)
            val basis = Orthonormal()
            base.forEach { basis.add(it) }
            val rank = basis.size
            errorDf = observations.size - rank - 1
            if (!basis.add(dosage)) {
                invariant++
                continue
            }
            if (het != null && !basis.add(het)) oneDf++
            for ((trait, column) in values) {
                if (trait == "flat" || trait == "byLevel") continue
                val y = DoubleArray(observations.size) { column[observations[it]].toDouble() }
                val squares = basis.sumsOfSquares(y)
                val markerSquares = squares.subList(rank, basis.size).sum()
                val df = basis.size - rank
                val r2 = markerSquares / (markerSquares + squares.last())
                fits += Fit(marker, trait, df, observations.size - rank - df, r2)
            }
        }
        return Fits(fits, errorDf, invariant, oneDf)
    }

    /** The dosage column and, under `additiveDominance`, the heterozygote indicator, from the text of the calls. */
    private fun columns(
        marker: Int,
        observations: List<Int>,
        counted: List<Int>,
        encoding: MarkerEncoding,
    ): Pair<DoubleArray, DoubleArray?> {
        val alleles = counted.joinToString("") { calls[marker][it].orEmpty() }.filter { it != 'N' }
        val major = "ACGT".maxByOrNull { a -> alleles.count { it == a } } ?: 'A'
        val frequency = if (alleles.isEmpty()) 0.0 else alleles.count { it == major } / alleles.length.toDouble()
        val called = observations.map { taxon -> calls[marker][taxon].takeIf { it != "NN" } }
        val dosages = called.map { call -> call?.let { it.count { c -> c == major } / 2.0 } }
        val additive = encoding == MarkerEncoding.additive
        val imputed = if (additive) frequency else dosages.filterNotNull().ifEmpty { listOf(0.0) }.average()
        val dosage = DoubleArray(called.size) { dosages[it] ?: imputed }
        if (additive) return dosage to null
        return dosage to DoubleArray(called.size) { i -> if (called[i]?.let { it[0] != it[1] } == true) 1.0 else 0.0 }
    }

    /** Columns orthonormalized in order by Gram-Schmidt, applied twice; one with nothing left is not added. */
    private class Orthonormal {
        private val columns = ArrayList<DoubleArray>()
        val size: Int get() = columns.size

        private fun dot(a: DoubleArray, b: DoubleArray): Double = a.indices.sumOf { a[it] * b[it] }

        private fun residual(column: DoubleArray): DoubleArray {
            val left = column.copyOf()
            repeat(2) {
                for (q in columns) {
                    val along = dot(q, left)
                    for (i in left.indices) left[i] -= along * q[i]
                }
            }
            return left
        }

        fun add(column: DoubleArray): Boolean {
            val left = residual(column)
            val norm = sqrt(dot(left, left))
            if (norm <= 1e-9 * sqrt(dot(column, column))) return false
            columns += DoubleArray(left.size) { left[it] / norm }
            return true
        }

        /** The sequential sum of squares of [y] for each column, and then what the columns leave. */
        fun sumsOfSquares(y: DoubleArray): List<Double> {
            // About its mean, the first column, so the squares below keep their digits.
            val mean = y.average()
            val centered = DoubleArray(y.size) { y[it] - mean }
            val left = residual(centered)
            return columns.map { q -> dot(q, centered).let { it * it } } + dot(left, left)
        }
    }
}
