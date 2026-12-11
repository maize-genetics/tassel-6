package net.maizegenetics.tassel.association

import net.maizegenetics.tassel.dataset.DataSet
import net.maizegenetics.tassel.genotype.AlleleStats
import net.maizegenetics.tassel.genotype.Genotype
import net.maizegenetics.tassel.genotype.Nucleotide
import net.maizegenetics.tassel.genotype.SiteBlock
import net.maizegenetics.tassel.join.GenotypePhenotype
import net.maizegenetics.tassel.math.DenseMatrix
import net.maizegenetics.tassel.math.HouseholderQr
import net.maizegenetics.tassel.ops.ProgressReporter
import net.maizegenetics.tassel.ops.report
import net.maizegenetics.tassel.phenotype.NumericAttribute
import net.maizegenetics.tassel.phenotype.TaxaAttribute
import net.maizegenetics.tassel.stats.FDistribution
import net.maizegenetics.tassel.stats.model.Contrast
import net.maizegenetics.tassel.stats.model.DesignMatrix
import net.maizegenetics.tassel.stats.model.ModelSpec
import net.maizegenetics.tassel.stats.model.ModelTerm
import kotlin.math.sqrt

/** The operation id FastAssociation results and messages carry. */
internal const val FAST_ASSOCIATION = "fast-association"

/**
 * Settings of [fastAssociation], TASSEL 5's `FastMultithreadedAssociationPlugin` parameters.
 *
 * @property maxP TASSEL 5's `MaxPValue`. A (trait, marker) pair is reported when its `r2` reaches the partial R^2 whose
 *   p-value is [maxP], so `1.0` reports every tested pair. The default is TASSEL 5's.
 * @property missingGenotypes How a missing call enters the test (ADR-0026). The scan adjusts each marker once for every
 *   trait, so it cannot drop a marker's missing observations; [MissingGenotypes.imputeMean], the only policy, codes a
 *   missing call at the marker's mean, as TASSEL 5 does. It is named here so the configuration and the provenance say so.
 * @property blockSize Markers per site block: one progress step.
 * @property chunkRecords The most records a chunk of results holds when each worker has at most one marker
 *   (tassel-6#246). A block is scanned in runs of `chunkRecords / traits` markers, and never fewer than one marker per
 *   worker, each run sent as one chunk. A chunk therefore holds at most `max(chunkRecords, workers x traits)` records,
 *   however many pairs the scan reports, and a streamed report buffers no more than that.
 */
internal data class FastAssociationOptions(
    val maxP: Double = DEFAULT_MAX_P,
    val missingGenotypes: MissingGenotypes = MissingGenotypes.imputeMean,
    val blockSize: Int = MarkerSource.DEFAULT_MARKER_BLOCK_SIZE,
    val chunkRecords: Int = DEFAULT_CHUNK_RECORDS,
) {
    init {
        require(maxP in 0.0..1.0) { "maxP must be between 0 and 1: $maxP" }
        require(missingGenotypes == MissingGenotypes.imputeMean) {
            "$FAST_ASSOCIATION imputes missing genotypes at the marker mean (missingGenotypes = imputeMean): it " +
                "adjusts each marker once for every trait, so it cannot drop observations per marker. For " +
                "missingGenotypes = ${missingGenotypes.name}, use glm with encoding = additive"
        }
        require(blockSize > 0) { "blockSize must be positive: $blockSize" }
        require(chunkRecords > 0) { "chunkRecords must be positive: $chunkRecords" }
    }

    companion object {
        /** TASSEL 5's default `MaxPValue`. */
        const val DEFAULT_MAX_P = 0.001

        /** A whole block of the default 4,096 markers for up to 16 traits. */
        const val DEFAULT_CHUNK_RECORDS = 65_536
    }
}

/**
 * The inputs of a FastAssociation scan: the genotypes aligned with the phenotype, the traits and fixed effects, and the
 * observations every trait is tested on.
 *
 * Every trait shares one observation set, which is what lets the scan adjust the traits once. It is every observation
 * except those with no phenotype value at all: the rows a union join adds for genotype-only taxa (ADR-0024), which TASSEL
 * 5's union never has. On the observations left, the selected traits, covariates, and factors must be complete, as in
 * TASSEL 5; a missing value is refused before the scan with TASSEL 5's message, factors checked first, then covariates,
 * then traits, each in model order. An observation with no genotype row (a phenotype-only taxon in a union) stays in the
 * set: TASSEL 5 reads it as a missing call at every marker.
 *
 * @property data The aligned genotypes and phenotype. Its genotyped taxa, `genotypeTaxonIndices()`, are the taxa each
 *   marker's major allele and frequency come from: the taxa TASSEL 5's joined genotype table holds, which are the
 *   phenotyped ones after an intersect and every genotyped taxon after a union.
 * @property observations The observations tested, ascending.
 * @property excludedObservations Observations left out, by reason: `phenotype` for those with no phenotype value.
 * @see net.maizegenetics.analysis.association.FastMultithreadedAssociationPlugin
 */
internal class FastAssociationData private constructor(
    val data: GenotypePhenotype,
    val traits: List<String>,
    val covariates: List<String>,
    val factors: List<String>,
    val observations: IntArray,
    val excludedObservations: Map<String, Int>,
) {
    /** The base model of every trait, in TASSEL 5's order: the mean, the factors, the covariates. */
    fun baseSpec(): ModelSpec = ModelSpec(
        traits.first(),
        buildList {
            add(ModelTerm.Intercept)
            factors.forEach { add(ModelTerm.Factor(it, Contrast.treatment)) }
            covariates.forEach { add(ModelTerm.Covariate(it)) }
        },
    )

    companion object {
        /** Reads [dataSet] as an association analysis does ([AssociationData.of]) and selects by [spec]. */
        suspend fun of(
            dataSet: DataSet,
            spec: AssociationSpec = AssociationSpec(),
            progress: ProgressReporter = ProgressReporter.None,
        ): FastAssociationData = of(AssociationData.align(dataSet, progress), spec)

        /**
         * Selects traits and fixed effects of [data] by [spec] and checks that they are complete.
         *
         * @throws IllegalArgumentException naming the first incomplete factor, covariate, or trait.
         */
        fun of(data: GenotypePhenotype, spec: AssociationSpec = AssociationSpec()): FastAssociationData {
            val phenotype = data.phenotype
            val (traits, covariates, factors) = resolveRoles(phenotype, spec, FAST_ASSOCIATION)
            val values = phenotype.attributes.filter { it !is TaxaAttribute }
            val observations = (0 until data.numberOfObservations)
                .filter { row -> values.any { !it.isMissing(row) } }
                .toIntArray()
            // TASSEL 5's testMissingDataInTheBaseModel: factors, covariates, then the traits it calls phenotypes.
            for ((role, names) in listOf("factor" to factors, "covariate" to covariates, "phenotype" to traits)) {
                for (name in names) {
                    val attribute = phenotype.attribute(name)
                    val missing = observations.filter { attribute.isMissing(it) }
                    require(missing.isEmpty()) {
                        "There is missing data in the $role $name (${missing.size} of ${observations.size} " +
                            "observations, the first for taxon '${phenotype.taxon(missing.first())}'). " +
                            "$FAST_ASSOCIATION adjusts every trait for the fixed effects once, so they must be " +
                            "complete; glm leaves out each trait's missing values instead"
                    }
                }
            }
            val left = data.numberOfObservations - observations.size
            val excluded = if (left > 0) mapOf("phenotype" to left) else emptyMap()
            return FastAssociationData(data, traits, covariates, factors, observations, excluded)
        }
    }
}

/** What a scan found besides its records, for the provenance and for tests. */
internal class FastAssociationSummary(
    /** TASSEL 5's `errdf`: observations less the base model's rank less the marker. */
    val errorDf: Int,
    /** The partial R^2 a pair must reach to be reported. */
    val minR2: Double,
    /** Markers with nothing left once the base model is projected out (TASSEL 5: "probably invariant"). */
    val invariantMarkers: Int,
)

/**
 * TASSEL 5's FastAssociation (tassel-6#245): the 1-df additive test of the major-allele dosage of every marker against
 * every trait, on observations where the traits and fixed effects are complete and a missing call is imputed at the
 * marker's mean. Results go to [sink] as [AssociationRecord]s, one chunk per site block, marker by marker and traits in
 * their order within a marker; only pairs whose `r2` reaches [FastAssociationSummary.minR2] get a record.
 *
 * - The base model (the mean, the factors, the covariates) is factored once ([DesignMatrix], with the GLM's aliasing
 *   rule), and each trait is rotated by `Q'` once and kept as its unit-length residual: TASSEL 5 centers each trait,
 *   projects out the base, and scales it.
 * - A marker is coded once per observation as `x = (copies of the major allele) / 2 - (major-allele frequency)`, with
 *   `0` for a fully missing call `N/N`, so the call is imputed at the frequency; the major allele and its frequency
 *   ([AlleleStats], TASSEL 5's order) are counted over the genotyped taxa of [FastAssociationData.data], whether or not
 *   each has a tested observation. `x` is rotated by `Q'` once. If its residual norm is below `1e-10` the marker is
 *   skipped, as TASSEL 5 skips it; otherwise `r2` is its squared inner product with each unit trait residual.
 * - `F = r2 / (1 - r2) * errorDf` and `p` are TASSEL 5's, with `errorDf = n - rank - 1`, and are only computed for a
 *   pair that is reported.
 *
 * A block is scanned in runs of markers small enough that a chunk stays within [FastAssociationOptions.chunkRecords]
 * records, one chunk per run. The markers of a run are split into up to [workers] contiguous bands, each scanned by its
 * own worker from the shared, read-only site block ([runBands]); a marker's records depend on nothing another marker
 * does, and bands are joined in marker order, so any [workers] gives the same records in the same order. Progress is
 * per block and cancellation per run.
 *
 * @throws IllegalArgumentException when no error degree of freedom is left, or a trait has no variation outside the
 *   base model (TASSEL 5 fails on a null trait).
 * @see net.maizegenetics.analysis.association.FastMultithreadedAssociationPlugin
 * @see net.maizegenetics.stats.linearmodels.SolveByOrthogonalizing
 */
internal suspend fun fastAssociation(
    input: FastAssociationData,
    options: FastAssociationOptions,
    sink: AssociationSink,
    progress: ProgressReporter = ProgressReporter.None,
    workers: Int = associationWorkerCount(),
): FastAssociationSummary {
    require(workers > 0) { "workers must be positive: $workers" }
    val plan = FastPlan(input, options)
    val genotypes = input.data.genotypes
    val states = Array(workers) { FastWorker(plan) }
    val total = genotypes.numberOfSites.toLong()
    // At most chunkRecords records per chunk, unless one marker per worker is already more.
    val runLength = maxOf(options.chunkRecords / plan.traits.size, workers).coerceAtMost(options.blockSize)
    var done = 0L
    var sequence = 0
    progress.report(0L, total, FAST_ASSOCIATION)
    for (block in genotypes.siteBlocks(options.blockSize, plan.genotyped)) {
        val first = block.sites.first
        val count = block.sites.last - first + 1
        var start = 0
        while (start < count) {
            val length = minOf(runLength, count - start)
            val offset = first + start
            val bands = bands(length, workers)
            val outputs = Array(bands.size) { ArrayList<AssociationRecord>() }
            runBands(bands) { w, band -> states[w].scan(block, offset, band, outputs[w]) }
            val records = ArrayList<AssociationRecord>(outputs.sumOf { it.size })
            outputs.forEach { records.addAll(it) }
            sink.accept(AssociationChunk(sequence++, records))
            start += length
        }
        done += count
        progress.report(done, total, FAST_ASSOCIATION)
    }
    return FastAssociationSummary(plan.errorDf, plan.minR2, states.sumOf { it.invariant })
}

/**
 * [fastAssociation] into an [AssociationTable] with its provenance (ADR-0027). With [files], the report goes to a file
 * as each chunk arrives ([FastAssociationReportStream], tassel-6#246) and the table keeps the counts and the provenance
 * but no records; the file is deleted if the run fails.
 */
internal suspend fun fastAssociationTable(
    input: FastAssociationData,
    options: FastAssociationOptions = FastAssociationOptions(),
    parameters: Map<String, String> = emptyMap(),
    progress: ProgressReporter = ProgressReporter.None,
    workers: Int = associationWorkerCount(),
    files: FastAssociationFiles? = null,
): AssociationTable {
    // The scan reports by the R^2 threshold itself, so the collector keeps every record it is sent.
    val stream = files?.let { FastAssociationReportStream.open(it) }
    val collector = AssociationCollector(1.0, MaxPRule.Glm, input.traits, stream)
    var summary: FastAssociationSummary? = null
    return collector.collect(
        scan = { summary = fastAssociation(input, options, collector, progress, workers) },
        finish = {
            val scan = checkNotNull(summary)
            val excludedMarkers = mapOf(SkipReason.NotEstimable.name to scan.invariantMarkers).filterValues { it > 0 }
            finish(
                AnalysisProvenance(
                    operation = FAST_ASSOCIATION,
                    parameters = mapOf(
                        "maxP" to options.maxP.toString(),
                        "missingGenotypes" to options.missingGenotypes.name,
                    ) + parameters,
                    inputs = listOf(
                        AnalysisInput(
                            name = input.data.phenotype.name,
                            taxa = input.data.genotypeTaxonIndices().size,
                            markers = input.data.genotypes.numberOfSites,
                            observations = input.data.numberOfObservations,
                        ),
                    ),
                    model = describeFastModel(input, options, scan),
                    excludedObservations = input.excludedObservations,
                    excludedMarkers = excludedMarkers,
                ),
            )
        },
    )
}

private fun describeFastModel(
    input: FastAssociationData,
    options: FastAssociationOptions,
    scan: FastAssociationSummary,
) = buildString {
    append("trait ~ 1")
    input.factors.forEach { append(" + factor(").append(it).append(')') }
    input.covariates.forEach { append(" + ").append(it) }
    append(" + marker[additive: major-allele dosage]")
    append("; missingGenotypes=").append(options.missingGenotypes.name)
    append(" (at the major-allele frequency of ").append(input.data.genotypeTaxonIndices().size)
    append(" genotyped taxa)")
    append("; error_df=").append(scan.errorDf)
    append("; min_r2=").append(scan.minR2)
    append("; traits=").append(input.traits.joinToString(","))
}

/**
 * Below this norm a centered and projected vector is treated as zero: TASSEL 5's `SolveByOrthogonalizing.tol`, an
 * absolute bound on the norm.
 */
private const val INVARIANT_NORM = 1e-10

/** The base model factored once and every trait adjusted for it, shared read-only by the workers. */
private class FastPlan(input: FastAssociationData, options: FastAssociationOptions) {
    val data = input.data
    val traits = input.traits
    val observations = input.observations
    val n = observations.size

    /** The taxa the major allele and its frequency come from, as `siteBlocks` takes them. */
    val genotyped: IntArray = data.genotypeTaxonIndices()

    /** For each observation, its taxon's position among [genotyped], or `-1` when it has no genotype. */
    val blockTaxon: IntArray

    /** The base design's QR: `Q'` rotates a vector so that its entries from [rank] on are its residual coordinates. */
    val qr: HouseholderQr

    /** The base design's rank, the mean included: TASSEL 5's `baseDf`. */
    val rank: Int
    val errorDf: Int
    val minR2: Double

    /** Each trait's unit-length residual coordinates, `(n - rank) x traits`. */
    val residuals: DenseMatrix

    /** Distinct taxa among the observations. */
    val taxa: Int = observations.map { data.phenotype.taxon(it) }.toSet().size

    init {
        val position = IntArray(data.genotypes.numberOfTaxa) { -1 }
        genotyped.forEachIndexed { index, row -> position[row] = index }
        blockTaxon =
            IntArray(n) { data.genotypeRow(observations[it]).let { row -> if (row < 0) -1 else position[row] } }

        val design = DesignMatrix.build(input.baseSpec(), data.phenotype, observations, GLM_RANK_TOLERANCE)
        rank = design.decomposition.rank
        errorDf = n - rank - 1
        require(errorDf > 0) {
            "$FAST_ASSOCIATION needs at least one error degree of freedom: $n observations, a base model of rank " +
                "$rank, and the marker leave $errorDf"
        }
        // The intercept is a nonzero column, so with an error degree of freedom there is a factor.
        qr = checkNotNull(design.decomposition.qr)
        minR2 = minimumR2(options.maxP, errorDf)

        val length = n - rank
        residuals = DenseMatrix(length, traits.size)
        val y = DoubleArray(n)
        traits.forEachIndexed { t, name ->
            val values = data.phenotype.attribute(name) as NumericAttribute
            for (i in 0 until n) y[i] = values.value(observations[i])
            qr.applyQt(y)
            var sum = 0.0
            for (i in rank until n) sum += y[i] * y[i]
            val norm = sqrt(sum)
            require(norm >= INVARIANT_NORM) {
                "The trait $name has no variation left once the mean, factors, and covariates are fitted, so " +
                    "$FAST_ASSOCIATION cannot test it; leave it out of traits"
            }
            val offset = t * length
            for (i in 0 until length) residuals.data[offset + i] = y[rank + i] / norm
        }
    }

    /**
     * TASSEL 5's `calculateR2Fromp`: the `r2` at which `p = maxP`, from the F quantile `f` as `f / (errorDf + f)`. A
     * `maxP` of 1 gives 0, which every pair reaches; a `maxP` of 0 gives 1, which only a perfect fit reaches.
     */
    private fun minimumR2(maxP: Double, errorDf: Int): Double {
        val f = FDistribution(1.0, errorDf.toDouble()).inverseSf(maxP)
        return if (f.isInfinite()) 1.0 else f / (errorDf + f)
    }
}

/** One worker's buffers and counts. Scans a band of a block's markers into its own list of records. */
private class FastWorker(private val plan: FastPlan) {
    private val site = ByteArray(plan.genotyped.size)
    private val x = DoubleArray(plan.n)
    var invariant = 0
        private set

    fun scan(block: SiteBlock, first: Int, band: IntRange, out: MutableList<AssociationRecord>) {
        for (i in band) scanMarker(block, first + i, out)
    }

    private fun scanMarker(block: SiteBlock, marker: Int, out: MutableList<AssociationRecord>) {
        block.copySiteGenotypes(marker, site)
        val stats = AlleleStats.of(site)
        val major = stats.majorAllele
        val frequency = stats.majorAlleleFrequency
        val n = plan.n
        for (i in 0 until n) {
            val taxon = plan.blockTaxon[i]
            val genotype = if (taxon < 0) Genotype.UNKNOWN else site[taxon]
            var value = 0.0
            if (genotype != Genotype.UNKNOWN) {
                value = -frequency
                if (Genotype.firstAllele(genotype) == major) value += 0.5
                if (Genotype.secondAllele(genotype) == major) value += 0.5
            }
            x[i] = value
        }
        plan.qr.applyQt(x)
        val rank = plan.rank
        var sum = 0.0
        for (i in rank until n) sum += x[i] * x[i]
        val norm = sqrt(sum)
        if (norm < INVARIANT_NORM) {
            invariant++
            return
        }
        val scale = 1.0 / norm
        val length = n - rank
        val residuals = plan.residuals.data
        var shared: MarkerRecords? = null
        for (t in plan.traits.indices) {
            val offset = t * length
            var dot = 0.0
            for (i in 0 until length) dot += x[rank + i] * residuals[offset + i]
            val r = dot * scale
            val r2 = r * r
            if (!(r2 >= plan.minR2)) continue
            val at = shared ?: MarkerRecords(plan, marker, stats).also { shared = it }
            out += at.record(plan.traits[t], r2)
        }
    }
}

/**
 * What every record of one marker shares. The allele counts and the frequency are over the genotyped taxa the frequency
 * comes from (TASSEL 5's joined genotype table), not over the observations; the effect allele is the major allele.
 */
private class MarkerRecords(private val plan: FastPlan, private val marker: Int, stats: AlleleStats) {
    private val site = plan.data.genotypes.positions[marker]
    private val majorAllele = Nucleotide.alleleString(stats.majorAllele)
    private val comparison = if (stats.alleles.size == 2) Nucleotide.alleleString(stats.minorAllele) else ""
    private val majorCount = stats.majorAlleleCount
    private val otherCount = stats.allMinorAlleleCount
    private val frequency = stats.majorAlleleFrequency

    fun record(trait: String, r2: Double): AssociationRecord {
        val test = Fstat.of(r2 / (1.0 - r2) * plan.errorDf, 1, plan.errorDf)
        return AssociationRecord(
            trait = trait,
            markerIndex = marker,
            marker = site.name,
            chromosome = site.chromosome.name,
            position = site.position,
            test = AssociationTestKind.Additive,
            encoding = MarkerEncoding.additive,
            effectAllele = majorAllele,
            comparisonAllele = comparison,
            observations = plan.n,
            taxa = plan.taxa,
            alleleCount = majorCount,
            alleleFrequency = frequency,
            minorAlleleCount = otherCount,
            statistic = test.f,
            numeratorDf = 1.0,
            denominatorDf = plan.errorDf.toDouble(),
            p = test.p,
            log10P = test.log10P,
            rSquared = r2,
        )
    }
}
