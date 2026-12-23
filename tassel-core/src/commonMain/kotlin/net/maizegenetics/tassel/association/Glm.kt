package net.maizegenetics.tassel.association

import kotlinx.coroutines.currentCoroutineContext
import net.maizegenetics.tassel.genotype.Allele
import net.maizegenetics.tassel.genotype.Nucleotide
import net.maizegenetics.tassel.math.DenseMatrix
import net.maizegenetics.tassel.ops.ProgressReporter
import net.maizegenetics.tassel.ops.report
import net.maizegenetics.tassel.position.Position
import net.maizegenetics.tassel.stats.PValueCorrection
import net.maizegenetics.tassel.stats.StudentTDistribution
import net.maizegenetics.tassel.stats.fTestLog10PValue
import net.maizegenetics.tassel.stats.fTestPValue
import net.maizegenetics.tassel.stats.model.DesignColumn
import net.maizegenetics.tassel.stats.model.DesignMatrix
import net.maizegenetics.tassel.stats.model.LinearModelFit
import net.maizegenetics.tassel.stats.model.ModelSpec
import net.maizegenetics.tassel.stats.model.ModelTerm
import kotlin.math.abs

/**
 * Settings of a GLM run beyond the model: marker encoding and filters, `appendAddDom`, `maxP`, and the site block size.
 *
 * @property appendAddDom TASSEL 5's `appendAddDom`: put the additive and dominance effects in the `effect` of the
 * additive and dominance records of a biallelic marker (written as `addEffect` and `domEffect` by the compatible report).
 * @property maxP Keep a marker iff `maxP == 1.0 || p <= maxP`, as TASSEL 5's GLM does.
 */
internal data class GlmOptions(
    val marker: MarkerOptions = MarkerOptions(),
    val appendAddDom: Boolean = false,
    val maxP: Double = 1.0,
    val blockSize: Int = MarkerSource.DEFAULT_MARKER_BLOCK_SIZE,
    /** The multiple-testing correction of each trait's p-values (tassel-6#207). */
    val correction: PValueCorrection = PValueCorrection.none,
) {
    init {
        require(maxP in 0.0..1.0) { "maxP must be between 0 and 1: $maxP" }
        require(blockSize > 0) { "blockSize must be positive: $blockSize" }
    }
}

/**
 * How close to a combination of earlier columns a GLM column must be to count as aliased: `sqrt(1e-13)`, TASSEL 5's
 * sweep tolerance (`SweepFast.TOL`, a bound on the residual sum of squares) as a bound on the residual norm. TASSEL 5
 * reads phenotype values as `float`, and so does this port (ADR-0023), so a covariate that is the exact sum of two others
 * in the file is the sum only to about `1e-7` once stored, and still has to be recognized as dependent.
 */
internal const val GLM_RANK_TOLERANCE = 3.1622776601683794E-7

/**
 * How small a GLM residual sum of squares must be, as a fraction of the sum of squares of the observations fitted
 * (`Σy²`, not centered), to count as zero (tassel-6#253): `1e-13`, the square of [GLM_RANK_TOLERANCE]. So a response
 * within [GLM_RANK_TOLERANCE] of the fixed effects' columns is fit by them exactly, as a column that close is aliased.
 * The scale is the response's own size, which is what rounding is relative to: a constant trait's centered sum of
 * squares is itself rounding, so it could not be the scale.
 *
 * The phenotype-only GLM, [phenotypeLm] (`blues`), uses the same rule for its taxa test (tassel-6#261): a trait the
 * fixed effects fit exactly has no test, and one the taxa fit exactly is a perfect fit. `fast-association` counts
 * `1 - r2` as zero by a rule of its own that starts from this value, [exactFitTolerance] (tassel-6#321).
 *
 * TASSEL 5 has no such rule (its sweep tolerance only decides which columns are swept), so it reports rounding as an
 * F statistic; these are ADR-0029 departures (D7 for GLM, D8 for `blues`) that no TASSEL 5 golden reaches.
 */
internal const val GLM_ZERO_RESIDUAL = 1e-13

/**
 * The message of the `Failed` records of a trait the fixed effects fit exactly at a marker (tassel-6#253), as MLM fails
 * such a trait (`NullModelFailure.ZeroResidualVariance`). It holds no number, so it is the same on every platform.
 */
internal const val GLM_EXACT_FIT = "the fixed effects fit the trait exactly"

/** What a replicated GLM tests the marker against, named in the `message` of its records. */
internal const val TAXA_WITHIN_MARKER = "error term: taxa within marker"

/** Which GLM kernel [glmTable] runs. Both give the same results to rounding (ADR-0025, ADR-0029). */
internal enum class GlmKernel {
    /** [glm]: residualization against cached null-model QRs, traits batched by observation set, markers on workers. */
    Fast,

    /** [glmReference]: one QR of the whole design per trait and marker, kept for differential tests (tassel-6#192). */
    Reference,
}

/**
 * The GLM reference kernel (tassel-6#191): for every trait and every marker of [source], fits TASSEL 5's fixed-effect model and sends
 * one chunk per site block to [sink], records in marker order with each marker's traits together, omnibus test first
 * (ADR-0027). The model is the mean, the factors, the covariates, and then the marker, so the marker's sum of squares
 * is sequential: what it adds after everything else.
 *
 * Every marker is fitted from scratch on its own observations (those with a call and a trait), from a Householder QR
 * of the design, and nothing is inverted (ADR-0025). The sums of squares are read from `Q'y` and so are never a
 * difference of two residual sums. This is the reference path the fast path [glm] is checked against (tassel-6#192), as
 * `centeredIbsTassel5Order` is for kinship: it does not reuse work between markers, and it stays internal.
 *
 * - `genotype` is TASSEL 5's omnibus test of the genotype classes, with `add_F` and `dom_F` for biallelic sites
 *   (`DiscreteSitesFELM`). A monomorphic marker is reported, as TASSEL 5 does, with no marker degrees of freedom and
 *   `NaN` statistics, as a `Skipped(Monomorphic)` record.
 * - `dosage` is `ReferenceProbabilityFELM`: one numeric column per marker.
 * - `additive` is the 1-df allele-count test with a named effect allele, and `additiveDominance` adds the
 *   heterozygote indicator; both report a signed effect with its standard error and confidence interval.
 * - With replicated taxa, which TASSEL 5 refuses, the model adds taxa nested within the marker and the marker is tested
 *   against that term's mean square ([TAXA_WITHIN_MARKER]), per decision Q1 and ADR-0026. Allele effects come from the
 *   model without the taxa term.
 * - A marker with nothing to test, under any encoding, because none of its columns is estimable after the fixed effects
 *   or no error degree of freedom is left, is reported with the statistics TASSEL 5 writes for it (`NaN`, on marker df
 *   0 or error df 0) as `Skipped(NotEstimable)` (ADR-0027), as MLM reports it (tassel-6#254). An `add_F` test that
 *   keeps degrees of freedom and an error df of its own is still `Ok`.
 *
 * Reports progress after each site block, which is also where an engine cancels the run.
 *
 * @see net.maizegenetics.analysis.association.AbstractFixedEffectLM
 * @see net.maizegenetics.analysis.association.DiscreteSitesFELM
 * @see net.maizegenetics.analysis.association.ReferenceProbabilityFELM
 */
internal suspend fun glmReference(
    data: AssociationData,
    source: MarkerSource,
    options: GlmOptions,
    sink: AssociationSink,
    progress: ProgressReporter = ProgressReporter.None,
) {
    val fitter = ReferenceGlm(data, options)
    val capacity = data.observationSets.maxOfOrNull { it.size } ?: 0
    val columns = MarkerColumns(capacity)
    val total = source.numberOfMarkers.toLong()
    var done = 0L
    var sequence = 0
    progress.report(0L, total, "glm")
    for (block in source.scan(data.observationSets, options.marker, options.blockSize)) {
        val records = ArrayList<AssociationRecord>()
        val effects = ArrayList<AssociationEffect>()
        for (marker in block.markers) {
            val position = source.position(marker)
            for (trait in data.traits.indices) {
                val loaded = block.load(marker, trait, columns)
                fitter.analyze(trait, marker, position, columns, loaded, records, effects)
            }
        }
        sink.accept(AssociationChunk(sequence++, records, effects))
        done += block.markers.last - block.markers.first + 1
        progress.report(done, total, "glm")
    }
}

/**
 * Runs [glm] (or with [kernel] `Reference`, [glmReference]) into an in-memory table with the `maxP` filter, the counts of
 * what was tested or skipped, and provenance. [parameters] are recorded as given. [workers] does not change the result.
 *
 * With [permutation], first runs [glmPermutationNull] and puts `perm_p` on every marker's omnibus record, and the seed and
 * each trait's experiment-wise thresholds in the provenance.
 *
 * With [files] (`saveToFile`, tassel-6#209), the reports go to files as each site block is analyzed ([GlmReportStream])
 * and the table keeps none of their rows. TASSEL 5 writes each row before it permutes, so its streamed `perm_p` cells are
 * empty; here the null distribution comes first, so the streamed statistics have `perm_p`.
 */
internal suspend fun glmTable(
    data: AssociationData,
    source: MarkerSource,
    options: GlmOptions = GlmOptions(),
    parameters: Map<String, String> = emptyMap(),
    progress: ProgressReporter = ProgressReporter.None,
    kernel: GlmKernel = GlmKernel.Fast,
    workers: Int = associationWorkerCount(),
    permutation: PermutationOptions? = null,
    files: GlmFiles? = null,
): AssociationTable {
    // The permutations come first: a marker's perm_p needs every marker's minimum, so the observed scan that follows
    // reads it off the finished null distribution. Both kernels share the one null scan, which is fast-kernel code.
    val nullDistribution = permutation?.let { glmPermutationNull(data, source, options, it, progress, workers) }
    val excluded = LinkedHashMap<String, Int>()
    data.traits.forEachIndexed { index, trait ->
        for ((reason, count) in data.excludedObservations[index]) excluded["$trait.$reason"] = count
    }
    // Everything the provenance holds is known before the observed scan, so streamed modern reports start with it.
    val provenance = AnalysisProvenance(
        operation = "glm",
        parameters = parameters,
        inputs = listOf(
            AnalysisInput(
                name = data.data.phenotype.name,
                taxa = data.data.genotypeTaxonIndices().size,
                markers = source.numberOfMarkers,
                observations = data.numberOfObservations,
            ),
        ),
        model = describeModel(data, options),
        seed = permutation?.seed,
        permutations = nullDistribution?.summary(),
        excludedObservations = excluded,
    )
    val dosage = options.marker.encoding == MarkerEncoding.dosage
    val layout = if (dosage) GlmLayout.ReferenceProbability else GlmLayout.Genotype
    val profile = currentCoroutineContext()[AssociationProfile]
    val writer = files?.let { reportWriter(StreamingAnalysis.Glm) }
    val stream = files?.let { given ->
        profile.openReports(writer) { rename, reportProfile ->
            GlmReportStream.open(
                data.traits,
                GlmFiles(given.siteFile?.let(rename), given.alleleFile?.let(rename), given.report),
                layout,
                permutations = nullDistribution != null,
                appendAddDom = options.appendAddDom,
                provenance = provenance,
                correction = options.correction,
                profile = reportProfile,
            )
        }
    }
    val collector = AssociationCollector(
        options.maxP,
        MaxPRule.Glm,
        data.traits,
        stream,
        options.correction,
        profile = profile,
        writer = writer,
    )
    val sink = if (nullDistribution == null) collector else PermutationPSink(nullDistribution, collector)
    return collector.collect(
        scan = {
            when (kernel) {
                GlmKernel.Fast -> glm(data, source, options, sink, progress, workers)
                GlmKernel.Reference -> glmReference(data, source, options, sink, progress)
            }
        },
        finish = { finish(provenance) },
    )
}

private fun describeModel(data: AssociationData, options: GlmOptions): String = buildString {
    append("trait ~ 1")
    data.factors.forEach { append(" + factor(").append(it).append(')') }
    data.covariates.forEach { append(" + ").append(it) }
    append(" + marker[").append(options.marker.encoding.name).append(']')
    append("; traits=").append(data.traits.joinToString(","))
}

/** The trait and marker a GLM record is about. */
internal class GlmMarkerId(
    val trait: String,
    val marker: Int,
    val name: String,
    val chromosome: String,
    val position: Int,
) {
    constructor(trait: String, marker: Int, position: Position) :
        this(trait, marker, position.name, position.chromosome.name, position.position)
}

/** The blocks of marker columns a GLM test adds after the base model ([blockColumns]). */
internal enum class GlmBlock {
    /**
     * The marker test: the class indicators of `genotype` (every class but the last), the `dosage` column, the allele
     * columns of `additive`, or the additive and dominance columns of `additiveDominance`. Its coefficients are the
     * reported effects.
     */
    Marker,

    /** TASSEL 5's `add_F` model: the allele-copy columns of `genotype`, or the additive column of `additiveDominance`. */
    Additive,
}

/** The columns of [block] for the marker in [columns], each holding at least `columns.size` values. Do not change them. */
internal fun blockColumns(encoding: MarkerEncoding, block: GlmBlock, columns: MarkerColumns): List<DoubleArray> =
    when (block) {
        GlmBlock.Marker -> when (encoding) {
            MarkerEncoding.genotype -> (0 until columns.numberOfClasses - 1).map { cls ->
                DoubleArray(columns.size) { if (columns.classIndex[it] == cls) 1.0 else 0.0 }
            }
            MarkerEncoding.dosage -> listOf(columns.column(0))
            MarkerEncoding.additive -> (0 until columns.columnCount).map { columns.column(it) }
            MarkerEncoding.additiveDominance -> listOf(columns.column(0), columns.column(1))
        }
        GlmBlock.Additive -> when (encoding) {
            MarkerEncoding.genotype -> (0 until columns.columnCount).map { columns.column(it) }
            MarkerEncoding.additiveDominance -> listOf(columns.column(0))
            else -> error("The $encoding encoding has no additive block")
        }
    }

/**
 * One block's fit after the base model: its sequential sum of squares and degrees of freedom, the error term it is
 * tested against, the model and corrected total sums of squares, and (on first use) the block's own estimates.
 *
 * [squares] is `Σy²` of the observations fitted and [baseResidualSs] the residual sum of squares of the base model
 * alone; with [GLM_ZERO_RESIDUAL] they decide whether the base model fits the response exactly ([baseFitsExactly]) and
 * whether the error term is zero (tassel-6#253).
 */
internal class GlmBlockFit(
    val ss: Double,
    val df: Int,
    errorSs: Double,
    val errorDf: Int,
    val modelSs: Double,
    val modelDf: Int,
    val totalSs: Double,
    squares: Double,
    baseResidualSs: Double,
    estimate: () -> GlmEstimates,
) {
    /** A sum of squares at most this is rounding: [GLM_ZERO_RESIDUAL] `Σy²`. */
    val zero: Double = GLM_ZERO_RESIDUAL * squares

    /** Whether the base model fits the response exactly, so nothing is left for a marker to explain. */
    val baseFitsExactly: Boolean = baseResidualSs <= zero

    /** The error sum of squares, `0` when it is at most [zero]: then the model fits exactly, a perfect fit. */
    val errorSs: Double = if (errorSs <= zero) 0.0 else errorSs

    /** Only the marker block's are reported, so they are computed when asked for. */
    val estimates: GlmEstimates by lazy(LazyThreadSafetyMode.NONE, estimate)
}

/** Coefficients and standard errors of a block's columns (`NaN` where aliased), and the residual df behind them. */
internal class GlmEstimates(val coefficients: DoubleArray, val standardErrors: DoubleArray, val residualDf: Int)

/** Fits one trait's blocks at one marker; each block is asked for at most once. */
internal fun interface GlmBlockFits {
    fun fit(block: GlmBlock): GlmBlockFit
}

/**
 * Turns one trait's block fits at one marker into records and effects, as TASSEL 5's GLM reports them. Both kernels
 * use it, so they differ only in how the fits are computed.
 */
internal class GlmRecords(private val options: GlmOptions) {
    private val encoding: MarkerEncoding get() = options.marker.encoding

    /**
     * Whether a marker is tested: it is encoded, or it is a monomorphic `genotype` marker, which TASSEL 5 reports with
     * no marker degrees of freedom and `NaN` statistics.
     */
    fun isTested(columns: MarkerColumns, loaded: Boolean): Boolean = loaded ||
        (columns.skip == SkipReason.Monomorphic && encoding == MarkerEncoding.genotype && columns.size > 0)

    fun skipped(id: GlmMarkerId, columns: MarkerColumns) = AssociationRecord(
        trait = id.trait,
        markerIndex = id.marker,
        marker = id.name,
        chromosome = id.chromosome,
        position = id.position,
        encoding = encoding,
        minorObs = columns.minorObs,
        status = AssociationStatus.Skipped,
        skipReason = columns.skip,
    )

    /**
     * The records of a marker [isTested] says is tested. [taxa] counts the distinct taxa among its observations.
     *
     * A marker with nothing to test, because none of its columns is estimable after the fixed effects or because no
     * error degree of freedom is left, keeps the statistics TASSEL 5 reports for it (marker df 0, or error df 0, and
     * `NaN` statistics), but its omnibus record is `Skipped(NotEstimable)` (ADR-0027), as MLM records it. So is each of
     * its other tests, except one that has degrees of freedom and an error df of its own ([Context.skipOf]).
     *
     * When the base model fits the trait exactly over the marker's observations ([GlmBlockFit.baseFitsExactly]), what
     * is left for the marker is rounding, so no record of the marker is tested: each is `Failed` with [GLM_EXACT_FIT],
     * as MLM fails such a trait, whatever skip it would otherwise have. The records keep their degrees of freedom and
     * the model's mean square, so TASSEL 5's compatible report keeps their rows, but every statistic computed from the
     * residual (`F`, `p`, `log10 p`, marker `R²`, marker and error mean squares) is `NaN` (tassel-6#253).
     */
    fun tested(
        id: GlmMarkerId,
        columns: MarkerColumns,
        loaded: Boolean,
        taxa: Int,
        message: String,
        fits: GlmBlockFits,
        records: MutableList<AssociationRecord>,
        effects: MutableList<AssociationEffect>,
    ) {
        val marker = fits.fit(GlmBlock.Marker)
        val skip = when {
            !loaded -> SkipReason.Monomorphic
            marker.df < 1 || marker.errorDf < 1 -> SkipReason.NotEstimable
            else -> null
        }
        val context = Context(id, columns, taxa, message, marker, fits, skip)
        val first = records.size
        when (encoding) {
            MarkerEncoding.genotype -> genotype(context, records, effects)
            MarkerEncoding.dosage -> dosage(context, records, effects)
            MarkerEncoding.additive -> additive(context, records)
            MarkerEncoding.additiveDominance -> additiveDominance(context, records)
        }
        if (marker.baseFitsExactly) {
            for (i in first until records.size) records[i] = records[i].fitExactly()
        }
    }

    private fun AssociationRecord.fitExactly(): AssociationRecord = copy(
        status = AssociationStatus.Failed,
        skipReason = null,
        message = GLM_EXACT_FIT,
        statistic = Double.NaN,
        p = Double.NaN,
        log10P = Double.NaN,
        rSquared = Double.NaN,
        markerMeanSquare = Double.NaN,
        errorMeanSquare = Double.NaN,
    )

    /**
     * The dominance test: what the full model adds to the additive one, against the full model's error. When the full
     * model fits exactly, an addition of at most [GlmBlockFit.zero] is none: there is nothing to test (`NaN`), rather
     * than rounding over a zero error.
     */
    private fun dominance(full: GlmBlockFit, additive: GlmBlockFit): Fstat {
        val ss = full.ss - additive.ss
        if (full.errorSs == 0.0 && ss <= full.zero) return Fstat.NONE
        return Fstat.of(ss, full.df - additive.df, full.errorSs, full.errorDf)
    }

    private class Context(
        val id: GlmMarkerId,
        val columns: MarkerColumns,
        val taxa: Int,
        val message: String,
        /** The fit of the [GlmBlock.Marker] block, which [fits] must not be asked for again. */
        val marker: GlmBlockFit,
        /** Fits of the other blocks. */
        val fits: GlmBlockFits,
        /** Why the marker's omnibus record is skipped, or null when it is tested. */
        val skip: SkipReason?,
    ) {
        val n: Int get() = columns.size

        /**
         * The skip reason of the marker's record of a test on [df] and [errorDf] degrees of freedom. A marker with
         * nothing to test can still have a test with both: `add_F`, on the additive model's own error, when the full
         * model leaves no error df (three taxa in three classes). That test is `Ok`; the others have the marker's
         * [skip].
         */
        fun skipOf(df: Int, errorDf: Int): SkipReason? =
            if (skip == SkipReason.NotEstimable && df >= 1 && errorDf >= 1) null else skip
    }

    private fun statusOf(skip: SkipReason?): AssociationStatus =
        if (skip == null) AssociationStatus.Ok else AssociationStatus.Skipped

    // --- genotype -------------------------------------------------------------------------------------------------

    private fun genotype(c: Context, records: MutableList<AssociationRecord>, effects: MutableList<AssociationEffect>) {
        val k = c.columns.numberOfClasses
        val full = c.marker
        val test = full.test()

        // add_F and dom_F: the base model plus a copy count per allele but the last (DiscreteSitesFELM).
        val withAlleles = c.columns.columnCount > 0
        var additive: GlmBlockFit? = null
        var addTest = Fstat.NONE
        var domTest = Fstat.NONE
        if (withAlleles) {
            additive = c.fits.fit(GlmBlock.Additive)
            // TASSEL 5 turns a non-finite add or dom statistic, and its p-value, into NaN.
            addTest = additive.test().strict()
            domTest = dominance(full, additive).strict()
        }

        var addEffect = Double.NaN
        var domEffect = Double.NaN
        if (options.appendAddDom && withAlleles && c.columns.columnCount == 1) {
            // Q6: TASSEL 5 indexes the marker's coefficients by the number of effects, not columns, which is wrong
            // when a factor has other than two levels; these are the marker's own coefficients.
            val b0 = coefficient(full.estimates, 0)
            val b1 = coefficient(full.estimates, 1)
            if (k == 2) {
                addEffect = abs(b0 / 2)
            } else if (k == 3) {
                addEffect = abs((b0 - b1) / 2)
                domEffect = -(b0 + b1) / 2
            }
        }

        val main = AssociationRecord(
            trait = c.id.trait,
            markerIndex = c.id.marker,
            marker = c.id.name,
            chromosome = c.id.chromosome,
            position = c.id.position,
            test = AssociationTestKind.Genotype,
            encoding = MarkerEncoding.genotype,
            observations = c.n,
            taxa = c.taxa,
            minorObs = c.columns.minorObs,
            statistic = test.f,
            numeratorDf = full.df.toDouble(),
            denominatorDf = full.errorDf.toDouble(),
            p = test.p,
            log10P = test.log10P,
            rSquared = full.ss / full.totalSs,
            markerMeanSquare = full.ss / full.df,
            errorMeanSquare = full.errorSs / full.errorDf,
            modelDf = full.modelDf.toDouble(),
            modelMeanSquare = full.modelSs / full.modelDf,
            status = statusOf(c.skip),
            skipReason = c.skip,
            message = c.message,
        )
        records += main
        if (additive != null) {
            val addSkip = c.skipOf(additive.df, additive.errorDf)
            val domSkip = c.skipOf(full.df - additive.df, full.errorDf)
            records += main.copy(
                test = AssociationTestKind.Additive,
                statistic = addTest.f,
                numeratorDf = additive.df.toDouble(),
                denominatorDf = additive.errorDf.toDouble(),
                status = statusOf(addSkip),
                skipReason = addSkip,
                p = addTest.p,
                log10P = addTest.log10P,
                effect = addEffect,
                rSquared = Double.NaN,
                markerMeanSquare = Double.NaN,
                errorMeanSquare = Double.NaN,
                modelDf = Double.NaN,
                modelMeanSquare = Double.NaN,
            )
            records += main.copy(
                test = AssociationTestKind.Dominance,
                statistic = domTest.f,
                numeratorDf = (full.df - additive.df).toDouble(),
                denominatorDf = full.errorDf.toDouble(),
                status = statusOf(domSkip),
                skipReason = domSkip,
                p = domTest.p,
                log10P = domTest.log10P,
                effect = domEffect,
                rSquared = Double.NaN,
                markerMeanSquare = Double.NaN,
                errorMeanSquare = Double.NaN,
                modelDf = Double.NaN,
                modelMeanSquare = Double.NaN,
            )
        }
        if (withAlleles) {
            val estimates = full.estimates
            for (cls in 0 until k) {
                val last = cls == k - 1
                effects += AssociationEffect(
                    trait = c.id.trait,
                    markerIndex = c.id.marker,
                    marker = c.id.name,
                    chromosome = c.id.chromosome,
                    position = c.id.position,
                    allele = c.columns.classLabels[cls],
                    observations = c.columns.classCounts[cls],
                    estimate = if (last) 0.0 else coefficient(estimates, cls),
                    standardError = if (last) Double.NaN else estimates.standardErrors[cls],
                )
            }
        }
    }

    /** TASSEL 5 writes 0 for a coefficient it swept out; an aliased column here is `NaN`. */
    private fun coefficient(estimates: GlmEstimates, column: Int): Double = if (column < estimates.coefficients.size) {
        estimates.coefficients[column].let { if (it.isNaN()) 0.0 else it }
    } else {
        0.0
    }

    // --- dosage ---------------------------------------------------------------------------------------------------

    private fun dosage(c: Context, records: MutableList<AssociationRecord>, effects: MutableList<AssociationEffect>) {
        val block = c.marker
        val estimates = block.estimates
        val test = block.test()
        records += AssociationRecord(
            trait = c.id.trait,
            markerIndex = c.id.marker,
            marker = c.id.name,
            chromosome = c.id.chromosome,
            position = c.id.position,
            test = AssociationTestKind.Dosage,
            encoding = MarkerEncoding.dosage,
            observations = c.n,
            taxa = c.taxa,
            effect = estimates.coefficients[0],
            standardError = estimates.standardErrors[0],
            statistic = test.f,
            numeratorDf = block.df.toDouble(),
            denominatorDf = block.errorDf.toDouble(),
            p = test.p,
            log10P = test.log10P,
            rSquared = block.ss / block.totalSs,
            markerMeanSquare = block.ss / block.df,
            errorMeanSquare = block.errorSs / block.errorDf,
            modelDf = block.modelDf.toDouble(),
            modelMeanSquare = block.modelSs / block.modelDf,
            status = statusOf(c.skip),
            skipReason = c.skip,
            message = c.message,
        )
        effects += AssociationEffect(
            trait = c.id.trait,
            markerIndex = c.id.marker,
            marker = c.id.name,
            chromosome = c.id.chromosome,
            position = c.id.position,
            estimate = coefficient(estimates, 0),
            standardError = estimates.standardErrors[0],
        )
    }

    // --- additive and additive-dominance ----------------------------------------------------------------------------

    private fun additive(c: Context, records: MutableList<AssociationRecord>) {
        val labels = c.columns.columnLabels
        val block = c.marker
        val single = labels.size == 1
        records += encodedRecord(
            c,
            block,
            block.test(),
            AssociationTestKind.Additive,
            block,
            effectColumn = if (single) 0 else -1,
            effectAllele = labels.joinToString(","),
            singleAllele = single,
        )
    }

    private fun additiveDominance(c: Context, records: MutableList<AssociationRecord>) {
        val labels = c.columns.columnLabels
        val full = c.marker
        val additive = c.fits.fit(GlmBlock.Additive)
        // As TASSEL 5: add against the additive model's own error, dom against the full model's. Effects are the full
        // model's coefficients.
        records += encodedRecord(
            c,
            full,
            full.test(),
            AssociationTestKind.Genotype,
            full,
            -1,
            labels.joinToString(","),
            true,
        )
        records += encodedRecord(c, additive, additive.test(), AssociationTestKind.Additive, full, 0, labels[0], true)
        val domTest = dominance(full, additive)
        records += encodedRecord(c, full, domTest, AssociationTestKind.Dominance, full, 1, labels[1], true)
            .copy(numeratorDf = (full.df - additive.df).toDouble(), comparisonAllele = "")
    }

    /** A record of [block]'s [test], with the effect of column [effectColumn] of [estimated] (none when negative). */
    private fun encodedRecord(
        c: Context,
        block: GlmBlockFit,
        test: Fstat,
        kind: AssociationTestKind,
        estimated: GlmBlockFit,
        effectColumn: Int,
        effectAllele: String,
        singleAllele: Boolean,
    ): AssociationRecord {
        // The dominance record's block is the full model: when it has nothing to test, neither has the dominance test.
        val skip = c.skipOf(block.df, block.errorDf)
        val copies = if (singleAllele) c.columns.column(0).sumOfFirst(c.n) else Double.NaN
        val alleles = 2.0 * c.n
        val comparison = c.columns.comparisonAllele
        var effect = Double.NaN
        var standardError = Double.NaN
        var lower = Double.NaN
        var upper = Double.NaN
        if (effectColumn >= 0) {
            val estimates = estimated.estimates
            effect = estimates.coefficients[effectColumn]
            standardError = estimates.standardErrors[effectColumn]
            if (!standardError.isNaN() && estimates.residualDf > 0) {
                val t = StudentTDistribution(estimates.residualDf.toDouble()).quantile(0.975)
                lower = effect - t * standardError
                upper = effect + t * standardError
            }
        }
        return AssociationRecord(
            trait = c.id.trait,
            markerIndex = c.id.marker,
            marker = c.id.name,
            chromosome = c.id.chromosome,
            position = c.id.position,
            test = kind,
            encoding = encoding,
            effectAllele = effectAllele,
            comparisonAllele = if (comparison == Allele.UNKNOWN) "" else Nucleotide.alleleString(comparison),
            observations = c.n,
            taxa = c.taxa,
            alleleCount = if (singleAllele) copies.toInt() else -1,
            alleleFrequency = if (singleAllele) copies / alleles else Double.NaN,
            minorAlleleCount = if (singleAllele) minOf(copies, alleles - copies).toInt() else -1,
            minorObs = c.columns.minorObs,
            effect = effect,
            standardError = standardError,
            ciLower = lower,
            ciUpper = upper,
            statistic = test.f,
            numeratorDf = block.df.toDouble(),
            denominatorDf = block.errorDf.toDouble(),
            p = test.p,
            log10P = test.log10P,
            rSquared = block.ss / block.totalSs,
            markerMeanSquare = block.ss / block.df,
            errorMeanSquare = block.errorSs / block.errorDf,
            modelDf = block.modelDf.toDouble(),
            modelMeanSquare = block.modelSs / block.modelDf,
            status = statusOf(skip),
            skipReason = skip,
            message = c.message,
        )
    }

    private fun DoubleArray.sumOfFirst(count: Int): Double {
        var sum = 0.0
        for (i in 0 until count) sum += this[i]
        return sum
    }
}

private fun GlmBlockFit.test(): Fstat = Fstat.of(ss, df, errorSs, errorDf)

/** An F statistic and its p-values, computed as TASSEL 5 does: `((SS / df) / errorSS) * errorDf`. */
internal class Fstat(val f: Double, val p: Double, val log10P: Double) {
    fun strict(): Fstat = if (f.isFinite()) this else NONE

    companion object {
        val NONE = Fstat(Double.NaN, Double.NaN, Double.NaN)

        fun of(ss: Double, df: Int, errorSs: Double, errorDf: Int): Fstat = of(ss / df / errorSs * errorDf, df, errorDf)

        /** The p-values of a statistic [f] on [df] and [errorDf] degrees of freedom, with the rules of the other [of]. */
        fun of(f: Double, df: Int, errorDf: Int): Fstat {
            if (!f.isFinite()) {
                // TASSEL 5 turns a non-finite statistic into NaN for add and dom, and its p into NaN throughout;
                // an infinite F with a positive error df is a perfect fit, which has p = 0.
                if (f == Double.POSITIVE_INFINITY &&
                    df > 0 &&
                    errorDf > 0
                ) {
                    return Fstat(f, 0.0, Double.NEGATIVE_INFINITY)
                }
                return Fstat(f, Double.NaN, Double.NaN)
            }
            val p = try {
                fTestPValue(f, df.toDouble(), errorDf.toDouble())
            } catch (e: IllegalArgumentException) {
                Double.NaN
            }
            val log10P = try {
                fTestLog10PValue(f, df.toDouble(), errorDf.toDouble())
            } catch (e: IllegalArgumentException) {
                Double.NaN
            }
            return Fstat(f, p, log10P)
        }

        /** Just the p-value of [of], for the permutations, which need nothing else and compute millions of them. */
        fun pValue(ss: Double, df: Int, errorSs: Double, errorDf: Int): Double {
            val f = ss / df / errorSs * errorDf
            if (!f.isFinite()) return if (f == Double.POSITIVE_INFINITY && df > 0 && errorDf > 0) 0.0 else Double.NaN
            return try {
                fTestPValue(f, df.toDouble(), errorDf.toDouble())
            } catch (e: IllegalArgumentException) {
                Double.NaN
            }
        }
    }
}

/**
 * The reference fits: each trait's model at each marker from one QR of the whole design. Holds each trait's base design
 * so it is built once. Not thread safe; the fast kernel gives each worker its own for replicated traits.
 */
internal class ReferenceGlm(private val data: AssociationData, private val options: GlmOptions) {
    private class Trait(val spec: ModelSpec, val observations: IntArray, val replicated: Boolean) {
        var base: DesignMatrix? = null
    }

    private val traits = data.traits.indices.map {
        Trait(data.baseSpec(it), data.observations(it), data.hasReplicates(it))
    }

    private val builder = GlmRecords(options)

    /** Adds the records of trait [traitIndex] at [marker], whose columns for that trait's observations are [columns]. */
    fun analyze(
        traitIndex: Int,
        marker: Int,
        position: Position,
        columns: MarkerColumns,
        loaded: Boolean,
        records: MutableList<AssociationRecord>,
        effects: MutableList<AssociationEffect>,
    ) {
        val trait = traits[traitIndex]
        val id = GlmMarkerId(data.traits[traitIndex], marker, position)
        if (!builder.isTested(columns, loaded)) {
            records += builder.skipped(id, columns)
            return
        }
        val n = columns.size
        val base = baseDesign(trait, columns)
        val taxonOf = if (trait.replicated) {
            IntArray(n) { data.taxonIds[trait.observations[columns.observation[it]]] }
        } else {
            null
        }
        val message = if (trait.replicated) TAXA_WITHIN_MARKER else ""
        val taxa = taxonOf?.toSet()?.size ?: n
        val encoding = options.marker.encoding
        val fits = GlmBlockFits { block -> fitBlock(base, blockColumns(encoding, block, columns), taxonOf) }
        builder.tested(id, columns, loaded, taxa, message, fits, records, effects)
    }

    private fun baseDesign(trait: Trait, columns: MarkerColumns): DesignMatrix {
        val n = columns.size
        if (n == trait.observations.size) {
            return trait.base
                ?: DesignMatrix.build(trait.spec, data.data.phenotype, trait.observations, GLM_RANK_TOLERANCE)
                    .also { trait.base = it }
        }
        return DesignMatrix.build(
            trait.spec,
            data.data.phenotype,
            IntArray(n) { trait.observations[columns.observation[it]] },
            GLM_RANK_TOLERANCE,
        )
    }

    /**
     * Fits `[base | block]`, plus taxa nested in the block when [taxonOf] is given, and reads the block's sequential sum
     * of squares from `Q'y`. The error term is the residual, or with replicated taxa the taxa term added after the block.
     * The estimates are those of `[base | block]`, without the taxa.
     */
    private fun fitBlock(base: DesignMatrix, block: List<DoubleArray>, taxonOf: IntArray?): GlmBlockFit {
        val p0 = base.columnCount
        val withBlock = extend(base, ModelTerm.MarkerTerm(BLOCK_LABEL), block.map { BLOCK_LABEL to it })
        val p1 = p0 + block.size
        val n = base.rows
        val estimate = {
            val fit = LinearModelFit.of(withBlock)
            GlmEstimates(
                fit.coefficients.copyOfRange(p0, p1),
                fit.standardErrors.copyOfRange(p0, p1),
                fit.residualDf,
            )
        }
        val squares = sumOfSquares(base.response, n)
        if (taxonOf == null) {
            val sums = SequentialSums(withBlock)
            val r0 = sums.rankThrough(p0)
            val r1 = sums.rankThrough(p1)
            return GlmBlockFit(
                sums.ss(r0, r1),
                r1 - r0,
                sums.ss(sums.rank, n),
                n - sums.rank,
                sums.ss(1, sums.rank),
                sums.rank - 1,
                sums.ss(1, n),
                squares,
                sums.ss(r0, n),
                estimate,
            )
        }
        val withTaxa = extend(withBlock, ModelTerm.Factor(TAXON_LABEL), taxonColumns(taxonOf))
        val sums = SequentialSums(withTaxa)
        val r0 = sums.rankThrough(p0)
        val r1 = sums.rankThrough(p1)
        val r2 = sums.rank
        return GlmBlockFit(
            sums.ss(r0, r1),
            r1 - r0,
            sums.ss(r1, r2),
            r2 - r1,
            sums.ss(1, r2),
            r2 - 1,
            sums.ss(1, n),
            squares,
            sums.ss(r0, n),
            estimate,
        )
    }

    private fun sumOfSquares(values: DoubleArray, count: Int): Double {
        var sum = 0.0
        for (i in 0 until count) sum += values[i] * values[i]
        return sum
    }

    /** `base` with [columns] appended as one term. Each array holds at least `base.rows` values. */
    private fun extend(base: DesignMatrix, term: ModelTerm, columns: List<Pair<String, DoubleArray>>): DesignMatrix {
        val n = base.rows
        val p = base.columnCount
        val matrix = DenseMatrix(n, p + columns.size)
        base.matrix.data.copyInto(matrix.data, 0, 0, n * p)
        columns.forEachIndexed { j, (_, values) -> values.copyInto(matrix.data, (p + j) * n, 0, n) }
        val termIndex = base.spec.terms.size
        return DesignMatrix(
            ModelSpec(base.spec.response, base.spec.terms + term),
            base.observations,
            matrix,
            base.response,
            base.columns + columns.map { DesignColumn(it.first, termIndex) },
            base.rankTolerance,
        )
    }

    /** One indicator column per taxon but the last present, as a restricted factor (TASSEL 5's `taxaEffect`). */
    private fun taxonColumns(taxonOf: IntArray): List<Pair<String, DoubleArray>> {
        val present = taxonOf.distinct().sorted()
        return present.dropLast(1).map { id ->
            "$TAXON_LABEL=$id" to DoubleArray(taxonOf.size) { if (taxonOf[it] == id) 1.0 else 0.0 }
        }
    }

    private companion object {
        const val BLOCK_LABEL = "(marker)"
        const val TAXON_LABEL = "(taxon)"
    }
}

/** `Q'y` of a design's QR: the sequential sums of squares are sums of its squared entries. */
internal class SequentialSums(design: DesignMatrix) {
    private val decomposition = design.decomposition
    private val qty = design.response.copyOf().also { decomposition.qr?.applyQt(it) }

    /** The design's rank. */
    val rank: Int get() = decomposition.rank

    /** The rank of the columns before [columnEnd]: how many of them are not aliased. */
    fun rankThrough(columnEnd: Int): Int = decomposition.kept.count { it < columnEnd }

    /** The sum of squares added by the rank positions [from] until [to]. */
    fun ss(from: Int, to: Int): Double {
        var sum = 0.0
        for (i in from until minOf(to, qty.size)) sum += qty[i] * qty[i]
        return sum
    }
}
