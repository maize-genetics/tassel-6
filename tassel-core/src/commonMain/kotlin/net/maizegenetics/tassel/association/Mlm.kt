package net.maizegenetics.tassel.association

import kotlinx.coroutines.currentCoroutineContext
import net.maizegenetics.tassel.distance.DistanceMatrix
import net.maizegenetics.tassel.genotype.Allele
import net.maizegenetics.tassel.genotype.Nucleotide
import net.maizegenetics.tassel.math.Cholesky
import net.maizegenetics.tassel.math.CholeskyResult
import net.maizegenetics.tassel.math.DenseMatrix
import net.maizegenetics.tassel.math.HouseholderQr
import net.maizegenetics.tassel.math.SymmetricEigenDecomposition
import net.maizegenetics.tassel.math.Triangular
import net.maizegenetics.tassel.ops.ProgressReporter
import net.maizegenetics.tassel.ops.report
import net.maizegenetics.tassel.position.Position
import net.maizegenetics.tassel.stats.PValueCorrection
import net.maizegenetics.tassel.stats.StudentTDistribution
import net.maizegenetics.tassel.stats.mixed.KinshipIncidence
import net.maizegenetics.tassel.stats.mixed.MixedModelFlag
import net.maizegenetics.tassel.stats.mixed.MixedModelRotation
import net.maizegenetics.tassel.stats.mixed.NullMixedModel
import net.maizegenetics.tassel.stats.mixed.NullModelFailure
import net.maizegenetics.tassel.stats.mixed.NullModelFit
import net.maizegenetics.tassel.stats.mixed.NullModelOptions
import net.maizegenetics.tassel.stats.mixed.RemlEstimate
import net.maizegenetics.tassel.stats.mixed.RestrictedLikelihood
import net.maizegenetics.tassel.stats.model.AliasAwareQr
import net.maizegenetics.tassel.stats.model.DesignMatrix
import net.maizegenetics.tassel.table.doubleToString
import kotlin.math.sqrt

/**
 * How close to a combination of earlier columns an MLM column must be to count as aliased, after whitening: GLM's
 * tolerance ([GLM_RANK_TOLERANCE]) on the residual norm of a unit-length column. TASSEL 5 refuses an aliased fixed
 * design and inverts whatever a marker gives it; ADR-0025 reports both instead.
 */
internal const val MLM_RANK_TOLERANCE = GLM_RANK_TOLERANCE

/**
 * Settings of an MLM run beyond the model. Genotype classes follow TASSEL 5's MLM order ([ClassOrder.Mlm]) unless
 * [marker] says otherwise.
 *
 * @property nullModel the REML search and the kinship tolerance (TASSEL 5's tutorial kinship needs about `1e-2`); the
 *   same search re-estimates the variance components at each marker under [VarianceEstimation.EachMarker]
 * @property varianceEstimation TASSEL 5's `mlmVarCompEst`: [VarianceEstimation.P3d] (the null model's variance
 *   components for every marker) or [VarianceEstimation.EachMarker] (REML again with each marker in the model)
 * @property compression TASSEL 5's `mlmCompressionLevel` and `mlmCustomCompression`: the random effect over the taxa
 *   ([MlmCompression.None], the default), or over groups of taxa clustered on the kinship ([compressedNullModel])
 * @property maxP TASSEL 5's `mlmMaxP`: drop a marker iff `p > maxP`, so markers with no p are kept ([MaxPRule.Mlm])
 */
internal data class MlmOptions(
    val marker: MarkerOptions = MarkerOptions(classOrder = ClassOrder.Mlm),
    val nullModel: NullModelOptions = NullModelOptions(),
    val varianceEstimation: VarianceEstimation = VarianceEstimation.P3d,
    val compression: MlmCompression = MlmCompression.None,
    val maxP: Double = 1.0,
    val blockSize: Int = MarkerSource.DEFAULT_MARKER_BLOCK_SIZE,
    /** The multiple-testing correction of each trait's p-values (tassel-6#207). */
    val correction: PValueCorrection = PValueCorrection.none,
) {
    init {
        require(maxP in 0.0..1.0) { "maxP must be between 0 and 1: $maxP" }
        require(blockSize > 0) { "blockSize must be positive: $blockSize" }
        require(marker.encoding != MarkerEncoding.dosage) { "mlm does not test dosages yet" }
        require(varianceEstimation != VarianceEstimation.None) {
            "mlm estimates variance components: P3d or EachMarker"
        }
    }
}

/** How [mlm] fits a marker that drops observations of its trait (missing calls). Every choice gives the same results to rounding. */
internal enum class MlmDroppedRows {
    /**
     * [Indicators] or [PatternDecomposition] by expected cost, from the number of dropped rows alone. Under P3D the
     * indicators win unless more rows are dropped than kept. Under EachMarker each REML evaluation pays for every
     * indicator column, so a kept-row decomposition wins once its one-off `O(m^3)` is below the indicators' cost over
     * the search ([eachMarkerPrefersPattern]).
     */
    Auto,

    /** One rotated indicator column per dropped row on the trait's eigenbasis (ADR-0028). */
    Indicators,

    /**
     * The kept rows on their own: a Cholesky factor of their `Z K Z' + delta I` for a test at a known `delta`, and (for
     * EachMarker's search) an eigendecomposition of their `Z K Z'`, cached by pattern.
     */
    PatternDecomposition,
}

/**
 * Settings of [mlm] that change how it works, not what it computes.
 *
 * @property patternCacheDoubles doubles each kind of missingness-pattern cache may hold, per trait, across all workers
 *   (P3D bases, and the kept rows' eigendecompositions of EachMarker)
 * @property rotationDoubles doubles one batch of rotated marker columns may hold: a site block is rotated in batches
 * @property clusterOrder for parity tests of compression: the order a trait's taxa (named in its kinship order) are
 *   clustered in, which decides UPGMA ties. Null, the default, keeps the kinship order. TASSEL 5 clusters in a
 *   `HashSet`'s order, which a test reproduces to compare every compression level with TASSEL 5's
 */
internal data class MlmTuning(
    val droppedRows: MlmDroppedRows = MlmDroppedRows.Auto,
    val patternCacheDoubles: Long = 4_000_000L,
    val rotationDoubles: Long = 4_000_000L,
    val clusterOrder: ((List<String>) -> List<String>)? = null,
) {
    init {
        require(patternCacheDoubles >= 0 && rotationDoubles > 0) { "budgets must be positive" }
    }
}

/**
 * How [mlm] fitted each tested (trait, marker), for tests: on the whole set, with indicators, or on a decomposition;
 * and, under EachMarker, how many REML searches ran on a kept-row eigendecomposition and how many decompositions that took.
 */
internal class MlmStats {
    var fullSet = 0L
    var indicators = 0L
    var patterns = 0L
    var reestimated = 0L
    var reestimatedOnPattern = 0L
    var patternSpectra = 0L

    fun add(other: MlmStats) {
        fullSet += other.fullSet
        indicators += other.indicators
        patterns += other.patterns
        reestimated += other.reestimated
        reestimatedOnPattern += other.reestimatedOnPattern
        patternSpectra += other.patternSpectra
    }
}

/**
 * The null model of one trait in an MLM result (ADR-0028), or why it failed: what TASSEL 5's `None` row and residuals
 * report, and the flags and kinship scale the modern report adds.
 *
 * @property observations the trait's observations with a kinship row, `n`
 * @property rank `q`, the estimable fixed-effect columns; `-1` when the fit failed before it was known
 * @property notInKinship observations of the trait left out because their taxon has no kinship row
 * @property failure why the fit failed, or null
 * @property residualTaxa the taxon of each residual, in observation order
 * @property residuals `y - X b - Z u` at the REML estimates (TASSEL 5's residuals report), or empty
 * @property groups the groups of taxa the random effect is over when the kinship was compressed, else 0
 * @property compressionLevels the levels [MlmCompression.Optimum] tried, in order (TASSEL 5's compression report)
 * @property failedCompressionLevels levels [MlmCompression.Optimum] could not fit, which have no row
 */
internal class MixedModelSummary(
    val trait: String,
    val observations: Int,
    val taxa: Int,
    val rank: Int,
    val notInKinship: Int,
    val delta: Double = Double.NaN,
    val geneticVariance: Double = Double.NaN,
    val residualVariance: Double = Double.NaN,
    val logLikelihood: Double = Double.NaN,
    val tassel5MinusTwoLogLikelihood: Double = Double.NaN,
    val flags: List<String> = emptyList(),
    val kinshipMeanDiagonal: Double = Double.NaN,
    val failure: String? = null,
    val residualTaxa: List<String> = emptyList(),
    val residuals: DoubleArray = DoubleArray(0),
    val groups: Int = 0,
    val compressionLevels: List<CompressionLevel> = emptyList(),
    val failedCompressionLevels: Int = 0,
) {
    /** `n - q`, the residual degrees of freedom of the null model. */
    val residualDf: Int get() = if (rank < 0) -1 else observations - rank

    val heritability: Double get() = 1.0 / (1.0 + delta)

    val flagText: String get() = flags.joinToString(",")
}

/**
 * TASSEL 5's MLM for every trait and marker (tassel-6#197, #198): per trait, the REML null model of [NullMixedModel] on
 * the observations with a kinship row, then every marker of [source] tested with the variance components fixed at the
 * null model's (P3D) or re-estimated with the marker in the model ([MlmOptions.varianceEstimation]). Sends one chunk per
 * (trait, site block) to [sink], trait by trait in marker order, and returns each trait's [MixedModelSummary].
 *
 * The test is TASSEL 5's Wald F, `(M b)' (M (X' V^-1 X)^-1 M')^-1 (M b) / df` with `V = sigma_g^2 (Z K Z' + delta I)`
 * against `F(df, n - p)`, computed without an inverse (ADR-0025, ADR-0028): the response, the base design, and the
 * marker columns are whitened in the eigenbasis of `Z K Z'` (`diag(1 / sqrt(lambda + delta)) U'`, a site block's
 * columns rotated by one matrix product), so the GLS fit is an ordinary fit and the Wald quadratic form is the marker's
 * Frisch-Waugh-Lovell sum of squares divided by `sigma_g^2`. A marker that drops rows (missing calls) gets one rotated
 * indicator column per dropped row, which gives exactly TASSEL 5's fit of the kept rows; with more rows dropped than
 * kept it is fitted on a Cholesky factor of the kept rows' own covariance instead ([MlmDroppedRows]), and either base is
 * cached by missingness pattern.
 *
 * Per marker, as `CompressedMLMusingDoubleMatrix.testMarkerUsingP3D`: `MarkerR2` by Buse (1973), the marker's sum of
 * squares over `(y - mean)' V^-1 (y - mean)` with the arithmetic mean of the kept rows; and for a `genotype` marker whose
 * classes are exactly hom, hom, het, the additive and dominance contrasts `(b1 - b2) / 2` and `-(b1 + b2) / 2` with their
 * 1-df Wald F. A monomorphic `genotype` marker is reported with 0 df and `MarkerR2` 0, as TASSEL 5 reports it; under
 * the additive encodings it has no allele-count contrast and is `Skipped(Monomorphic)` with no fit, as in GLM. Degrees
 * of freedom are ranks, not column counts, so an aliased marker column is left out and a marker with none left is
 * `NotEstimable`.
 *
 * Under EachMarker (TASSEL 5's `EMMAforDoubleMatrix` per marker, ADR-0028) the null model's eigenbasis is reused: the
 * marker's kept columns and its dropped rows' indicators join `X` in the rotated REML function, so TASSEL 5's search
 * ([net.maizegenetics.tassel.stats.mixed.RemlSearch]) runs on the likelihood of the marker's kept rows without a new
 * decomposition (TASSEL 5 makes two per marker). The test is then the P3D test above at the marker's own `delta` and
 * `sigma_g^2`, which is `EMMAforDoubleMatrix.getMarkerFp`: the Wald F over `sigma_g^2 df` against `F(df, n - q)`, the
 * contrasts, and Buse's `MarkerR2` in that `H^-1`. Which columns are aliased is decided once, at the null model's
 * `delta`, so P3D and EachMarker leave out the same columns; a marker whose columns are all aliased is `NotEstimable`
 * (TASSEL 5 drops it without a row, which the compatible report also does). A monomorphic marker is re-estimated on
 * its kept rows with no marker column. Records carry the marker's variance components, log-likelihood, and flags.
 *
 * With [MlmOptions.compression] the random effect is over groups of taxa clustered on the kinship, at the level
 * [compressedNullModel] picks, and everything after the null model (the residuals, every marker test, the variance
 * components and likelihood records carry) uses that compressed model, as TASSEL 5 does.
 *
 * A trait whose null model fails (an invalid kinship, no residual degrees of freedom, no finite likelihood) gets a
 * `Failed` record with the reason for every marker. MLM never falls back to GLM (ADR-0028).
 *
 * Each site block is split into up to [workers] contiguous runs of markers, each encoded through its own loader,
 * rotated, and fitted on a coroutine that inherits the caller's dispatcher, with a pattern cache of its own. A marker
 * is fitted by one worker from inputs no other marker changes, by a path that depends on its missingness pattern alone,
 * and results go back in table order, so any [workers] gives the same bytes (ADR-0020, ADR-0025).
 *
 * Progress is reported per site block, which is where an engine cancels; the eigendecomposition reports its own.
 *
 * @see net.maizegenetics.analysis.association.CompressedMLMusingDoubleMatrix
 * @see net.maizegenetics.analysis.association.MLMPlugin
 * @see net.maizegenetics.stats.EMMA.EMMAforDoubleMatrix
 */
internal suspend fun mlm(
    data: AssociationData,
    kinship: DistanceMatrix,
    source: MarkerSource,
    options: MlmOptions,
    sink: AssociationSink,
    progress: ProgressReporter = ProgressReporter.None,
    tuning: MlmTuning = MlmTuning(),
    stats: MlmStats? = null,
    workers: Int = associationWorkerCount(),
): List<MixedModelSummary> {
    require(workers > 0) { "workers must be positive: $workers" }
    val phenotype = data.data.phenotype
    val total = data.traits.size.toLong() * source.numberOfMarkers
    var done = 0L
    var sequence = 0
    val summaries = ArrayList<MixedModelSummary>(data.traits.size)
    for (trait in data.traits.indices) {
        val name = data.traits[trait]
        val base = data.observations(trait)
        val observations = base.filter { kinship.taxa.indexOf(phenotype.taxon(it)) >= 0 }.toIntArray()
        val notInKinship = base.size - observations.size
        val design = if (observations.isEmpty()) {
            null
        } else {
            DesignMatrix.build(data.baseSpec(trait), phenotype, observations, MLM_RANK_TOLERANCE)
        }
        val compressed = design?.let {
            val incidence = KinshipIncidence.of(kinship, observations.map { phenotype.taxon(it) })
            compressedNullModel(it, incidence, options.compression, options.nullModel, progress, tuning.clusterOrder)
        }
        val fit = compressed?.fit ?: NullModelFit.Failure(NullModelFailure.NoResidualDegreesOfFreedom(0, 0), 0, 0)
        when (fit) {
            is NullModelFit.Failure -> {
                val reason = "null model failed: " + fit.reason.message
                val summary = MixedModelSummary(name, fit.observations, fit.taxa, -1, notInKinship, failure = reason)
                summaries += summary
                sink.accept(AssociationChunk(sequence++, emptyList(), mixedModel = summary))
                for (first in 0 until source.numberOfMarkers step options.blockSize) {
                    val last = minOf(first + options.blockSize, source.numberOfMarkers)
                    val records = (first until last).map { marker ->
                        val position = source.position(marker)
                        AssociationRecord(
                            trait = name,
                            markerIndex = marker,
                            marker = position.name,
                            chromosome = position.chromosome.name,
                            position = position.position,
                            model = AssociationModel.Mlm,
                            encoding = options.marker.encoding,
                            varianceEstimation = options.varianceEstimation,
                            status = AssociationStatus.Failed,
                            message = reason,
                        )
                    }
                    sink.accept(AssociationChunk(sequence++, records))
                    done += last - first
                    progress.report(done, total, "mlm")
                }
            }
            is NullModelFit.Success -> {
                val model = fit.model
                val incidence = compressed!!.incidence
                val summary =
                    summarize(name, notInKinship, model, design!!, observations.map { phenotype.taxon(it) }, compressed)
                summaries += summary
                sink.accept(AssociationChunk(sequence++, emptyList(), mixedModel = summary))
                val scan = MlmScan.of(name, design, incidence, model, options, tuning)
                val states = Array(workers) { MlmWorker(scan, tuning.patternCacheDoubles / workers) }
                for (block in source.scan(listOf(observations), options.marker, options.blockSize)) {
                    val first = block.markers.first
                    val count = block.markers.last - first + 1
                    val positions = Array(count) { source.position(first + it) }
                    runBands(block, count, states) { state, loader, band ->
                        state.analyze(loader, IntArray(band.count()) { first + band.first + it }, positions, first)
                    }
                    val records = ArrayList<AssociationRecord>()
                    val effects = ArrayList<AssociationEffect>()
                    for (state in states) state.drainInto(records, effects)
                    sink.accept(AssociationChunk(sequence++, records, effects))
                    done += count
                    progress.report(done, total, "mlm")
                }
                stats?.let { all -> states.forEach { all.add(it.stats) } }
            }
        }
    }
    return summaries
}

/**
 * Runs [mlm] into an in-memory table with TASSEL 5's MLM `maxP` rule, the counts, each trait's null model, and
 * provenance (the kinship's size and scale, observations excluded by reason). [parameters] are recorded as given.
 *
 * With [files] (`outputFile`, TASSEL 5's `-mlmOutputFile`, tassel-6#209), every report goes to a file as each site block
 * is analyzed ([MlmReportStream]) and the table keeps no records or effects, only the null models.
 */
internal suspend fun mlmTable(
    data: AssociationData,
    kinship: DistanceMatrix,
    source: MarkerSource,
    options: MlmOptions = MlmOptions(),
    parameters: Map<String, String> = emptyMap(),
    progress: ProgressReporter = ProgressReporter.None,
    tuning: MlmTuning = MlmTuning(),
    workers: Int = associationWorkerCount(),
    files: MlmFiles? = null,
): AssociationTable {
    val profile = currentCoroutineContext()[AssociationProfile]
    val writer = files?.let { reportWriter(StreamingAnalysis.Mlm) }
    val stream = files?.let { given ->
        profile.openReports(writer) { rename, reportProfile ->
            MlmReportStream.open(
                MlmFiles(rename(given.base), given.report),
                compression = options.compression != MlmCompression.None,
                options.correction,
                reportProfile,
            )
        }
    }
    val collector = AssociationCollector(
        options.maxP,
        MaxPRule.Mlm,
        data.traits,
        stream,
        options.correction,
        profile = profile,
        writer = writer,
    )
    var summaries: List<MixedModelSummary> = emptyList()
    return collector.collect(
        scan = { summaries = mlm(data, kinship, source, options, collector, progress, tuning, workers = workers) },
        finish = { finish(mlmProvenance(data, kinship, source, options, parameters, summaries), summaries) },
    )
}

/** The provenance of an [mlmTable] run, which needs every trait's null model. */
private fun mlmProvenance(
    data: AssociationData,
    kinship: DistanceMatrix,
    source: MarkerSource,
    options: MlmOptions,
    parameters: Map<String, String>,
    summaries: List<MixedModelSummary>,
): AnalysisProvenance {
    val excluded = LinkedHashMap<String, Int>()
    data.traits.forEachIndexed { index, trait ->
        for ((reason, count) in data.excludedObservations[index]) excluded["$trait.$reason"] = count
        summaries[index].notInKinship.takeIf { it > 0 }?.let { excluded["$trait.kinship"] = it }
    }
    var diagonal = 0.0
    for (t in 0 until kinship.numberOfTaxa) diagonal += kinship.distance(t, t).toDouble()
    return AnalysisProvenance(
        operation = "mlm",
        parameters = parameters,
        inputs = listOf(
            AnalysisInput(
                name = data.data.phenotype.name,
                taxa = data.data.genotypeTaxonIndices().size,
                markers = source.numberOfMarkers,
                observations = data.numberOfObservations,
            ),
            AnalysisInput(name = "kinship", taxa = kinship.numberOfTaxa),
        ),
        model = buildString {
            append("trait ~ 1")
            data.factors.forEach { append(" + factor(").append(it).append(')') }
            data.covariates.forEach { append(" + ").append(it) }
            append(" + marker[").append(options.marker.encoding.name).append("] + (1 | taxon, K)")
            append("; variance=").append(options.varianceEstimation.name.lowercase())
            when (val compression = options.compression) {
                MlmCompression.None -> {}
                MlmCompression.Optimum -> append("; compression=optimum")
                is MlmCompression.Custom ->
                    append("; compression=custom:").append(doubleToString(compression.taxaPerGroup))
            }
            append("; traits=").append(data.traits.joinToString(","))
        },
        kinship = buildString {
            append("taxa=").append(kinship.numberOfTaxa)
            append(" mean_diagonal=").append(doubleToString(diagonal / kinship.numberOfTaxa))
            for (summary in summaries) {
                if (summary.kinshipMeanDiagonal.isNaN()) continue
                append("; ").append(summary.trait)
                append(" observed_mean_diagonal=").append(doubleToString(summary.kinshipMeanDiagonal))
                if (summary.groups > 0) append(" groups=").append(summary.groups)
            }
        },
        excludedObservations = excluded,
    )
}

/**
 * The summary of a fitted null model, with TASSEL 5's residuals `delta H^-1 (y - X b)`, which equal `y - X b - Z u`,
 * and the groups and levels of its [compression].
 */
private fun summarize(
    trait: String,
    notInKinship: Int,
    model: NullMixedModel,
    design: DesignMatrix,
    taxa: List<String>,
    compression: CompressedNullModel,
): MixedModelSummary {
    val n = design.rows
    val residual = design.response.copyOf()
    for (column in 0 until design.columnCount) {
        val b = model.fixedEffects[column]
        if (b.isNaN()) continue
        for (i in 0 until n) residual[i] -= design.matrix[i, column] * b
    }
    val rotated = model.rotation.rotate(residual)
    for (i in 0 until n) rotated[i] /= model.rotation.eigenvalue(i) + model.delta
    val solved = model.rotation.unrotate(rotated)
    return MixedModelSummary(
        trait = trait,
        observations = model.observations,
        taxa = model.taxa,
        rank = model.rank,
        notInKinship = notInKinship,
        delta = model.delta,
        geneticVariance = model.geneticVariance,
        residualVariance = model.residualVariance,
        logLikelihood = model.logLikelihood,
        tassel5MinusTwoLogLikelihood = model.tassel5MinusTwoLogLikelihood,
        flags = model.flags.map { it.label },
        kinshipMeanDiagonal = model.kinship.meanDiagonal,
        residualTaxa = taxa,
        residuals = DoubleArray(n) { model.delta * solved[it] },
        groups = if (compression.incidence.isCompressed) compression.incidence.groups else 0,
        compressionLevels = compression.levels,
        failedCompressionLevels = compression.failedLevels,
    )
}

/** Under EachMarker, every REML search evaluates the likelihood about this many times (TASSEL 5's grid, then Newton). */
private const val REML_EVALUATIONS_PER_SEARCH = 150

/**
 * [MlmDroppedRows.Auto] under EachMarker: whether a marker that drops [dropped] of [n] rows costs less on its kept rows'
 * own eigendecomposition than with [dropped] indicator columns on the trait's eigenbasis, for a base of rank
 * [baseRank] and a marker of two columns. A likelihood evaluation costs about `6 rows columns^2` and a decomposition of
 * `m` rows about `10 m^3`. Only the pattern decides, so the choice cannot depend on a cache or the worker count.
 */
internal fun eachMarkerPrefersPattern(n: Int, dropped: Int, baseRank: Int): Boolean {
    val kept = (n - dropped).toDouble()
    val search = 6.0 * REML_EVALUATIONS_PER_SEARCH
    val viaIndicators = search * n * (baseRank + dropped + 2.0).let { it * it }
    val viaPattern = 10.0 * kept * kept * kept + search * kept * (baseRank + 2.0).let { it * it }
    return viaPattern < viaIndicators
}

/**
 * The base a marker's columns are residualized against: the trait's whitened fixed effects over the marker's kept rows,
 * factored, with the whitened response's residual and Buse's denominator over the same rows, at one `delta`.
 *
 * In the eigenbasis ([lower] null) the system has [length] `= n` rows and the first `rank - baseRank` columns are the
 * dropped rows' indicators; on a pattern decomposition ([lower] the Cholesky factor of the kept rows' `H`) it has one
 * row per kept observation and no indicators. [baseKept] are the base columns that are not aliased on the kept rows.
 */
private class MlmBasis(
    val qr: HouseholderQr,
    val length: Int,
    val rank: Int,
    val baseRank: Int,
    val baseKept: IntArray,
    val residual: DoubleArray,
    val denominator: Double,
    val lower: DenseMatrix?,
) {
    /** The rows left for the marker and the error: kept observations minus the base rank. */
    val dimension: Int get() = length - rank

    val doubles: Long get() = length.toLong() * rank + residual.size + (lower?.data?.size ?: 0)
}

/** A cache entry: null when the kept rows have no usable base. */
private class BasisHolder(val basis: MlmBasis?)

/** A cache entry: the eigenbasis of the kept rows' own `Z K Z'`, for EachMarker's search on a pattern. */
private class SpectrumHolder(val rotation: MixedModelRotation) {
    val doubles: Long get() = rotation.size.toLong() * (rotation.size + 1)
}

/** One marker's encoded columns, copied out of the loader's reused buffers. */
private class EncodedMarker(
    val marker: Int,
    val position: Position,
    /**
     * Whether the marker is fitted: it is encoded, or it is a monomorphic `genotype` marker, which TASSEL 5 reports with
     * no marker degrees of freedom. Any other marker is recorded as skipped for [skip], with no fit.
     */
    val tested: Boolean,
    /**
     * Null when encoded. Otherwise why the marker is not tested: for a [tested] marker, [SkipReason.Monomorphic] with
     * [kept] set; for any other, the marker source's reason, with [kept] empty.
     */
    val skip: SkipReason?,
    /** Kept observations, as positions in the trait's set. */
    val kept: IntArray,
    val minorObs: Int,
    val classLabels: List<String>,
    val classAlleleLabels: List<String>,
    val classCounts: IntArray,
    /** The marker block over [kept]. */
    val columns: List<DoubleArray>,
    val columnLabels: List<String>,
    val comparisonAllele: Byte,
    /** Whether [columns] are fitted in the eigenbasis, and so rotated with the site block. */
    val rotated: Boolean,
) {
    /** First column of this marker in its batch's rotated matrix. */
    var offset = -1
}

/** A marker block's fit after the base: Wald sum of squares, ranks, and the estimates of its columns. */
private class MlmBlockFit(
    val ss: Double,
    val df: Int,
    val errorDf: Int,
    val coefficients: DoubleArray,
    val standardErrors: DoubleArray,
    /** Kept columns, as indices into the block, and the `R` of their QR (unit-scaled columns). */
    val kept: IntArray,
    val r: DenseMatrix?,
    val unit: DoubleArray,
)

/** The variance components, log-likelihood, and flags a record carries: the null model's (P3D) or the marker's own. */
private class MlmComponents(
    val genetic: Double,
    val residual: Double,
    val heritability: Double,
    val logLikelihood: Double,
    val flags: String,
) {
    fun applyTo(record: AssociationRecord): AssociationRecord = record.copy(
        geneticVariance = genetic,
        residualVariance = residual,
        heritability = heritability,
        logLikelihood = logLikelihood,
        flags = flags,
    )

    companion object {
        fun of(model: NullMixedModel) = MlmComponents(
            model.geneticVariance,
            model.residualVariance,
            model.heritability,
            model.logLikelihood,
            model.flags.joinToString(",") { it.label },
        )

        fun of(estimate: RemlEstimate) = MlmComponents(
            estimate.geneticVariance,
            estimate.residualVariance,
            estimate.heritability,
            estimate.logLikelihood,
            estimate.flags.joinToString(",") { it.label },
        )
    }
}

/**
 * What one trait's marker scan shares, read-only, across its workers: the null model and its eigenbasis, the response
 * and base design rotated by `U'` once, and the whitening at the null model's `delta`.
 */
private class MlmScan private constructor(
    val trait: String,
    val incidence: KinshipIncidence,
    val model: NullMixedModel,
    val options: MlmOptions,
    val tuning: MlmTuning,
    val y: DoubleArray,
    /** The null model's estimable fixed-effect columns, unwhitened. */
    val baseColumns: DenseMatrix,
    /** `U' X0`, `U' y`, and `U' 1`. */
    val rotatedBase: DenseMatrix,
    val rotatedY: DoubleArray,
    val rotatedOne: DoubleArray,
) {
    val n = y.size
    val encoding = options.marker.encoding
    val reestimate = options.varianceEstimation == VarianceEstimation.EachMarker
    val rotation = model.rotation
    val lambda = rotation.eigenvalues()
    val indefinite = MixedModelFlag.IndefiniteKinship in model.flags

    /** P3D's whitening, and the one every marker's aliased columns are decided in. */
    val nullWhitening = MlmWhitening(this, model.delta, model.geneticVariance)
    val nullComponents = MlmComponents.of(model)

    /** Where a marker that drops [dropped] rows is fitted; [MlmDroppedRows.Auto] is never returned. */
    fun pathFor(dropped: Int): MlmDroppedRows = when {
        dropped == 0 -> MlmDroppedRows.Indicators
        tuning.droppedRows != MlmDroppedRows.Auto -> tuning.droppedRows
        reestimate ->
            if (eachMarkerPrefersPattern(n, dropped, baseColumns.columns)) {
                MlmDroppedRows.PatternDecomposition
            } else {
                MlmDroppedRows.Indicators
            }
        2 * dropped > n -> MlmDroppedRows.PatternDecomposition
        else -> MlmDroppedRows.Indicators
    }

    /** The arithmetic mean of the response over [kept], as TASSEL 5's `calculateRsquare` takes it. */
    fun meanOf(kept: IntArray): Double {
        var sum = 0.0
        for (i in kept) sum += y[i]
        return sum / kept.size
    }

    /** Distinct taxa among the [kept] observations (replicates share one). */
    fun taxa(kept: IntArray): Int {
        if (!incidence.isReplicated) return kept.size
        var count = 0
        val seen = BooleanArray(incidence.taxa)
        for (position in kept) {
            val taxon = incidence.taxonOf(position)
            if (!seen[taxon]) {
                seen[taxon] = true
                count++
            }
        }
        return count
    }

    companion object {
        suspend fun of(
            trait: String,
            design: DesignMatrix,
            incidence: KinshipIncidence,
            model: NullMixedModel,
            options: MlmOptions,
            tuning: MlmTuning,
        ): MlmScan {
            val n = design.rows
            val aliased = model.aliasedColumns.toSet()
            val kept = (0 until design.columnCount).filter { it !in aliased }
            val base = DenseMatrix(n, kept.size)
            kept.forEachIndexed { target, source ->
                design.matrix.data.copyInto(base.data, target * n, source * n, source * n + n)
            }
            val rotation = model.rotation
            return MlmScan(
                trait,
                incidence,
                model,
                options,
                tuning,
                design.response,
                base,
                rotation.rotate(base),
                rotation.rotate(design.response),
                rotation.rotate(DoubleArray(n) { 1.0 }),
            )
        }
    }
}

/**
 * The whitened system at one `delta` with `sigma_g^2` [sigma2]: the rows scaled by `1 / sqrt(lambda + delta)` after the
 * rotation by `U'`, so GLS is OLS. P3D uses one, at the null model's estimates; EachMarker makes one per marker, at the
 * marker's own.
 */
private class MlmWhitening(private val scan: MlmScan, val delta: Double, val sigma2: Double) {
    private val n = scan.n
    private val sigma = sqrt(sigma2)
    private val scale = DoubleArray(n) { 1.0 / sqrt(scan.lambda[it] + delta) }
    private val whitenedBase = DenseMatrix(n, scan.rotatedBase.columns).also { m ->
        for (j in 0 until m.columns) {
            for (i in 0 until n) m.data[j * n + i] = scale[i] * scan.rotatedBase.data[j * n + i]
        }
    }
    private val whitenedY = DoubleArray(n) { scale[it] * scan.rotatedY[it] }
    private val whitenedOne = DoubleArray(n) { scale[it] * scan.rotatedOne[it] }

    /** The base over every observation. */
    val full: MlmBasis by lazy { checkNotNull(eigenBasis(IntArray(0), IntArray(n) { it })) }

    /**
     * The base over [kept], by the path [MlmScan.pathFor] gives the [dropped] rows: with indicators, unless one comes
     * out aliased (then the kept rows need a decomposition of their own), or on the kept rows alone. Null when the kept
     * rows' covariance is not positive definite.
     */
    fun basis(dropped: IntArray, kept: IntArray): MlmBasis? {
        if (dropped.isEmpty()) return full
        val indicators = scan.pathFor(dropped.size) == MlmDroppedRows.Indicators
        return (if (indicators) eigenBasis(dropped, kept) else null) ?: patternBasis(kept)
    }

    /**
     * The base in the eigenbasis: `[W E | W X0]` for the [dropped] rows' indicators `E`, factored in that order, or null
     * if an indicator came out aliased.
     */
    private fun eigenBasis(dropped: IntArray, kept: IntArray): MlmBasis? {
        val r = dropped.size
        val q = whitenedBase.columns
        val a = DenseMatrix(n, r + q)
        val u = scan.rotation.vectors.data
        for (j in 0 until r) {
            val row = dropped[j]
            // W e_row = diag(scale) U' e_row, and U' e_row is row `row` of U.
            for (i in 0 until n) a.data[j * n + i] = scale[i] * u[i * n + row]
        }
        whitenedBase.data.copyInto(a.data, r * n)
        val alias = AliasAwareQr.of(a, MLM_RANK_TOLERANCE)
        if (alias.rank < r || (0 until r).any { alias.kept[it] != it }) return null
        val qr = alias.qr ?: return null
        val z = whitenedY.copyOf()
        qr.applyQt(z)
        val mean = scan.meanOf(kept)
        val centered = DoubleArray(n) { whitenedY[it] - mean * whitenedOne[it] }
        qr.applyQt(centered)
        // The first r reflectors are the indicators', and the later ones mix only rows past r, so this is the squared
        // norm of the centered response with the indicators projected out: (y - mean)' H_kept^-1 (y - mean).
        var denominator = 0.0
        for (i in r until n) denominator += centered[i] * centered[i]
        val baseKept = IntArray(alias.rank - r) { alias.kept[r + it] - r }
        return MlmBasis(qr, n, alias.rank, alias.rank - r, baseKept, z.copyOfRange(alias.rank, n), denominator, null)
    }

    /** The base on the [kept] rows alone, whitened by the Cholesky factor of their `Z K Z' + delta I`. */
    private fun patternBasis(kept: IntArray): MlmBasis? {
        val m = kept.size
        val h = DenseMatrix(m, m)
        for (b in 0 until m) {
            for (a in b until m) {
                h.data[b * m + a] = scan.incidence.covariance(kept[a], kept[b]) + if (a == b) delta else 0.0
            }
        }
        val lower = (Cholesky.of(h) as? CholeskyResult.Success)?.factor?.lower() ?: return null
        val baseColumns = scan.baseColumns
        val base = DenseMatrix(m, baseColumns.columns)
        for (j in 0 until baseColumns.columns) {
            val column = DoubleArray(m) { baseColumns[kept[it], j] }
            Triangular.solveLower(lower, m, column)
            column.copyInto(base.data, j * m)
        }
        val alias = AliasAwareQr.of(base, MLM_RANK_TOLERANCE)
        val qr = alias.qr ?: return null
        val z = DoubleArray(m) { scan.y[kept[it]] }
        Triangular.solveLower(lower, m, z)
        qr.applyQt(z)
        val mean = scan.meanOf(kept)
        val centered = DoubleArray(m) { scan.y[kept[it]] - mean }
        Triangular.solveLower(lower, m, centered)
        var denominator = 0.0
        for (v in centered) denominator += v * v
        return MlmBasis(qr, m, alias.rank, alias.rank, alias.kept, z.copyOfRange(alias.rank, m), denominator, lower)
    }

    /** The block's columns whitened in [basis]'s system, before the base is projected out. */
    fun whitened(e: EncodedMarker, basis: MlmBasis, rotated: DenseMatrix?): DenseMatrix {
        val k = e.columns.size
        val result = DenseMatrix(basis.length, k)
        val lower = basis.lower
        if (lower == null) {
            val source = checkNotNull(rotated).data
            for (j in 0 until k) {
                val from = (e.offset + j) * n
                for (i in 0 until n) result.data[j * n + i] = scale[i] * source[from + i]
            }
        } else {
            for (j in 0 until k) {
                val column = e.columns[j].copyOf()
                Triangular.solveLower(lower, basis.length, column)
                column.copyInto(result.data, j * basis.length)
            }
        }
        return result
    }

    /**
     * Fits the block columns [subset] of [whitened] after [basis]: each column scaled to unit length, the base projected
     * out, aliased columns left out in order. Null when none is left or no error degree of freedom remains.
     */
    fun fitBlock(basis: MlmBasis, whitened: DenseMatrix, subset: IntArray): MlmBlockFit? {
        val length = basis.length
        val unit = DoubleArray(whitened.columns)
        val candidates = ArrayList<Int>()
        for (j in subset) {
            val norm = AliasAwareQr.columnNorm(whitened.data, j * length, length)
            if (norm > 0.0 && norm.isFinite()) {
                unit[j] = 1.0 / norm
                candidates += j
            }
        }
        if (candidates.isEmpty()) return null
        val scaled = DenseMatrix(length, candidates.size)
        candidates.forEachIndexed { target, j ->
            for (i in 0 until length) scaled.data[target * length + i] = whitened.data[j * length + i] * unit[j]
        }
        basis.qr.applyQt(scaled)
        val dimension = basis.dimension
        val residualized = DenseMatrix(dimension, candidates.size)
        for (j in candidates.indices) {
            scaled.data.copyInto(residualized.data, j * dimension, j * length + basis.rank, (j + 1) * length)
        }
        val factored = factorInOrder(residualized, IntArray(candidates.size) { it }, MLM_RANK_TOLERANCE, dimension)
        val qr = factored.qr ?: return null
        val df = factored.rank
        val errorDf = dimension - df
        if (errorDf < 1) return null
        val z = basis.residual.copyOf()
        qr.applyQt(z)
        var ss = 0.0
        for (i in 0 until df) ss += z[i] * z[i]
        val solved = qr.solveRotated(z)
        val norms = qr.rInverseRowNorms()
        val coefficients = DoubleArray(whitened.columns) { Double.NaN }
        val standardErrors = DoubleArray(whitened.columns) { Double.NaN }
        val kept = IntArray(df) { candidates[factored.kept[it]] }
        kept.forEachIndexed { index, j ->
            coefficients[j] = solved[index] * unit[j]
            standardErrors[j] = sigma * norms[index] * unit[j]
        }
        return MlmBlockFit(ss, df, errorDf, coefficients, standardErrors, kept, qr.r(), unit)
    }

    /** A linear combination `c' b` of a fit's coefficients and its variance, from `sigma_g^2 c' (R'R)^-1 c`. */
    fun contrast(fit: MlmBlockFit, c: DoubleArray): Pair<Double, Double> {
        var estimate = 0.0
        val w = DoubleArray(fit.kept.size)
        fit.kept.forEachIndexed { index, j ->
            estimate += c[j] * fit.coefficients[j]
            w[index] = c[j] * fit.unit[j]
        }
        Triangular.solveUpperTransposed(checkNotNull(fit.r), w.size, w)
        var sum = 0.0
        for (v in w) sum += v * v
        return estimate to sigma2 * sum
    }
}

/**
 * One worker of a trait's scan: its loader buffer, its pattern caches, and the records of the run of markers it fitted,
 * drained in worker order ([drainInto]). Caches hold values that depend on the pattern alone, so a hit and a miss give
 * the same bits.
 */
private class MlmWorker(private val scan: MlmScan, cacheDoubles: Long) {
    private val n = scan.n
    private val encoding = scan.encoding
    private val columns = MarkerColumns(n)
    private val bases = PatternCache<BasisHolder>(cacheDoubles)
    private val spectra = PatternCache<SpectrumHolder>(cacheDoubles)
    private val records = ArrayList<AssociationRecord>()
    private val effects = ArrayList<AssociationEffect>()
    val stats = MlmStats()

    fun drainInto(records: MutableList<AssociationRecord>, effects: MutableList<AssociationEffect>) {
        records += this.records
        effects += this.effects
        this.records.clear()
        this.effects.clear()
    }

    /** Fits [markers] (consecutive, in order) of [block]; [positions] hold the block's positions from marker [first]. */
    suspend fun analyze(block: MarkerBlock, markers: IntArray, positions: Array<Position>, first: Int) {
        val encoded = markers.map { encode(it, positions[it - first], block.load(it, 0, columns)) }
        var start = 0
        while (start < encoded.size) {
            var end = start
            var width = 0
            while (end < encoded.size) {
                val more = if (encoded[end].rotated) encoded[end].columns.size else 0
                if (end > start && (width + more).toLong() * n > scan.tuning.rotationDoubles) break
                if (more > 0) encoded[end].offset = width
                width += more
                end++
            }
            val rotated = if (width == 0) null else rotateBatch(encoded, start, end, width)
            for (i in start until end) fit(encoded[i], rotated)
            start = end
        }
    }

    private fun encode(marker: Int, position: Position, loaded: Boolean): EncodedMarker {
        val c = columns
        val tested = loaded || (c.skip == SkipReason.Monomorphic && encoding == MarkerEncoding.genotype && c.size > 0)
        val kept = if (tested) c.observation.copyOf(c.size) else IntArray(0)
        val block = when {
            !loaded -> emptyList()
            else -> blockColumns(encoding, GlmBlock.Marker, c).map { it.copyOf(c.size) }
        }
        val rotated = block.isNotEmpty() && scan.pathFor(n - kept.size) != MlmDroppedRows.PatternDecomposition
        return EncodedMarker(
            marker,
            position,
            tested,
            if (tested) (if (loaded) null else SkipReason.Monomorphic) else c.skip,
            kept,
            c.minorObs,
            c.classLabels,
            c.classAlleleLabels,
            c.classCounts.copyOf(),
            block,
            c.columnLabels,
            c.comparisonAllele,
            rotated,
        )
    }

    /** `U'` times the columns of markers [start] until [end] that are fitted in the eigenbasis, zero on dropped rows. */
    private suspend fun rotateBatch(encoded: List<EncodedMarker>, start: Int, end: Int, width: Int): DenseMatrix {
        val g = DenseMatrix(n, width)
        for (i in start until end) {
            val e = encoded[i]
            if (!e.rotated) continue
            e.columns.forEachIndexed { j, column ->
                val offset = (e.offset + j) * n
                for (a in e.kept.indices) g.data[offset + e.kept[a]] = column[a]
            }
        }
        return scan.rotation.rotate(g)
    }

    /** The trait's observations that [kept] leaves out, in order. */
    private fun droppedRows(kept: IntArray): IntArray {
        val dropped = IntArray(n - kept.size)
        var next = 0
        var d = 0
        for (position in 0 until n) {
            if (next < kept.size && kept[next] == position) next++ else dropped[d++] = position
        }
        return dropped
    }

    /** The base at the null model's `delta` over [e]'s kept rows, cached by pattern. */
    private fun basisFor(e: EncodedMarker, dropped: IntArray): MlmBasis? {
        val whitening = scan.nullWhitening
        if (dropped.isEmpty()) {
            stats.fullSet++
            return whitening.full
        }
        val holder = bases.getOrPut(0, dropped, { it.basis?.doubles ?: 1L }) {
            BasisHolder(whitening.basis(dropped, e.kept))
        }
        val basis = holder.basis ?: return null
        if (basis.lower == null) stats.indicators++ else stats.patterns++
        return basis
    }

    /** The eigenbasis of the kept rows' own `Z K Z'`, cached by pattern. */
    private fun spectrumFor(dropped: IntArray, kept: IntArray): MixedModelRotation =
        spectra.getOrPut(0, dropped, { it.doubles }) {
            stats.patternSpectra++
            val eigen = SymmetricEigenDecomposition.of(kept.size) { a, b ->
                scan.incidence.covariance(kept[a], kept[b])
            }
            SpectrumHolder(MixedModelRotation(eigen))
        }.rotation

    private fun fit(e: EncodedMarker, rotated: DenseMatrix?) {
        val unestimated = AssociationRecord(
            trait = scan.trait,
            markerIndex = e.marker,
            marker = e.position.name,
            chromosome = e.position.chromosome.name,
            position = e.position.position,
            model = AssociationModel.Mlm,
            encoding = encoding,
            minorObs = e.minorObs,
            varianceEstimation = scan.options.varianceEstimation,
        )
        // P3D's variance components hold for every marker; EachMarker's exist only once the marker's REML has run.
        val record = if (scan.reestimate) unestimated else scan.nullComponents.applyTo(unestimated)
        // A marker that is not tested is skipped for the marker source's reason. That includes a monomorphic marker
        // under the additive encodings, which has no allele-count contrast and no kept rows to fit (tassel-6#255).
        if (!e.tested) {
            records += record.copy(status = AssociationStatus.Skipped, skipReason = e.skip)
            return
        }
        val dropped = droppedRows(e.kept)
        val basis = basisFor(e, dropped)
        if (basis == null) {
            records +=
                record.copy(status = AssociationStatus.Failed, message = notPositiveDefinite(e, scan.model.delta))
            return
        }
        val counted = record.copy(observations = e.kept.size, taxa = scan.taxa(e.kept))
        if (scan.reestimate) {
            reestimate(e, dropped, basis, rotated, counted)
        } else {
            test(e, scan.nullWhitening, basis, rotated, counted, null)
        }
    }

    private fun notPositiveDefinite(e: EncodedMarker, delta: Double) =
        "the covariance of the ${e.kept.size} observations with a call is not positive definite at delta = " +
            doubleToString(delta)

    /**
     * EachMarker: REML with the marker's columns that are not aliased at the null model's `delta` in `X`, then the test
     * at the `delta` and `sigma_g^2` it found, with exactly those columns (TASSEL 5's `testMarkerUsingEMMA`).
     */
    private fun reestimate(
        e: EncodedMarker,
        dropped: IntArray,
        basis: MlmBasis,
        rotated: DenseMatrix?,
        counted: AssociationRecord,
    ) {
        val notEstimable = counted.copy(status = AssociationStatus.Skipped, skipReason = SkipReason.NotEstimable)
        val monomorphic = e.skip == SkipReason.Monomorphic
        val kept = if (monomorphic) {
            IntArray(0)
        } else {
            val whitening = scan.nullWhitening
            val all = IntArray(e.columns.size) { it }
            whitening.fitBlock(basis, whitening.whitened(e, basis, rotated), all)?.kept
        }
        if (kept == null || basis.dimension - kept.size < 1) {
            records += notEstimable
            return
        }
        val estimate = reml(e, dropped, basis, kept, rotated)
        if (!estimate.logLikelihood.isFinite()) {
            records += counted.copy(
                status = AssociationStatus.Failed,
                message = "the REML likelihood of the marker's model is not finite anywhere in the search interval " +
                    "(search ended at delta = ${doubleToString(estimate.delta)})",
            )
            return
        }
        val estimated = MlmComponents.of(estimate).applyTo(counted)
        if (monomorphic) {
            test(e, scan.nullWhitening, basis, rotated, estimated, kept)
            return
        }
        val whitening = MlmWhitening(scan, estimate.delta, estimate.geneticVariance)
        val at = whitening.basis(dropped, e.kept)
        if (at == null) {
            records +=
                estimated.copy(status = AssociationStatus.Failed, message = notPositiveDefinite(e, estimate.delta))
            return
        }
        if (at.rank != basis.rank || !at.baseKept.contentEquals(basis.baseKept)) {
            records += notEstimable
            return
        }
        test(e, whitening, at, rotated, estimated, kept)
    }

    /**
     * The REML estimate of [e]'s model: the base columns not aliased on its kept rows, then its [kept] columns, in the
     * trait's eigenbasis with one indicator column per [dropped] row, or on the kept rows' own eigenbasis when [basis] is
     * a pattern decomposition.
     */
    private fun reml(
        e: EncodedMarker,
        dropped: IntArray,
        basis: MlmBasis,
        kept: IntArray,
        rotated: DenseMatrix?,
    ): RemlEstimate {
        stats.reestimated++
        val baseKept = basis.baseKept
        val q = baseKept.size
        val likelihood = if (basis.lower == null) {
            val r = dropped.size
            val x = DenseMatrix(n, q + r + kept.size)
            baseKept.forEachIndexed { t, j -> scan.rotatedBase.data.copyInto(x.data, t * n, j * n, (j + 1) * n) }
            val u = scan.rotation.vectors.data
            for (t in 0 until r) {
                val row = dropped[t]
                val offset = (q + t) * n
                for (i in 0 until n) x.data[offset + i] = u[i * n + row]
            }
            kept.forEachIndexed { t, j ->
                val from = (e.offset + j) * n
                checkNotNull(rotated).data.copyInto(x.data, (q + r + t) * n, from, from + n)
            }
            RestrictedLikelihood(scan.lambda, scan.rotatedY, x)
        } else {
            stats.reestimatedOnPattern++
            val spectrum = spectrumFor(dropped, e.kept)
            val m = e.kept.size
            val x = DenseMatrix(m, q + kept.size)
            baseKept.forEachIndexed { t, j ->
                spectrum.rotate(DoubleArray(m) { scan.baseColumns[e.kept[it], j] }).copyInto(x.data, t * m)
            }
            kept.forEachIndexed { t, j -> spectrum.rotate(e.columns[j]).copyInto(x.data, (q + t) * m) }
            RestrictedLikelihood(spectrum.eigenvalues(), spectrum.rotate(DoubleArray(m) { scan.y[e.kept[it]] }), x)
        }
        return RemlEstimate.of(likelihood, scan.options.nullModel.search, scan.indefinite)
    }

    /**
     * The test of [e] in [whitening] against [basis]. With [columns], exactly those block columns are fitted, and a
     * marker for which fewer come out estimable is `NotEstimable`.
     */
    private fun test(
        e: EncodedMarker,
        whitening: MlmWhitening,
        basis: MlmBasis,
        rotated: DenseMatrix?,
        counted: AssociationRecord,
        columns: IntArray?,
    ) {
        if (e.skip == SkipReason.Monomorphic) {
            // TASSEL 5 reports a monomorphic marker with 0 df, F and p NaN, and MarkerR2 0.
            records += counted.copy(
                numeratorDf = 0.0,
                denominatorDf = basis.dimension.toDouble(),
                rSquared = 0.0,
                status = AssociationStatus.Skipped,
                skipReason = SkipReason.Monomorphic,
            )
            return
        }
        val whitened = whitening.whitened(e, basis, rotated)
        val full = whitening.fitBlock(basis, whitened, columns ?: IntArray(e.columns.size) { it })
        if (full == null || (columns != null && full.df != columns.size)) {
            records += counted.copy(status = AssociationStatus.Skipped, skipReason = SkipReason.NotEstimable)
            return
        }
        val additiveOnly = encoding == MarkerEncoding.additive
        val kind = if (additiveOnly) AssociationTestKind.Additive else AssociationTestKind.Genotype
        val main = counted.copy(test = kind).withTest(whitening, full.ss, full.df, full.errorDf)
            .copy(rSquared = full.ss / basis.denominator)
        when (encoding) {
            MarkerEncoding.genotype -> genotype(e, whitening, full, main)
            MarkerEncoding.additive -> additive(e, full, main)
            MarkerEncoding.additiveDominance -> {
                val additive = whitening.fitBlock(basis, whitened, intArrayOf(0))
                additiveDominance(e, full, additive, main, whitening)
            }
            MarkerEncoding.dosage -> error("mlm does not test dosages")
        }
    }

    /** [ss] on [df] and [errorDf] as TASSEL 5's Wald F, `ss / (df sigma_g^2)`, at [whitening]'s `sigma_g^2`. */
    private fun AssociationRecord.withTest(
        whitening: MlmWhitening,
        ss: Double,
        df: Int,
        errorDf: Int,
    ): AssociationRecord {
        val test = Fstat.of(ss / (df * whitening.sigma2), df, errorDf)
        return copy(
            statistic = test.f,
            numeratorDf = df.toDouble(),
            denominatorDf = errorDf.toDouble(),
            p = test.p,
            log10P = test.log10P,
        )
    }

    /** A 1-df record of [estimate] with [variance], its Wald F, and a 95% interval on [errorDf]. */
    private fun AssociationRecord.withEstimate(
        kind: AssociationTestKind,
        estimate: Double,
        variance: Double,
        errorDf: Int,
    ): AssociationRecord {
        val test = Fstat.of(estimate * estimate / variance, 1, errorDf).strict()
        val se = sqrt(variance)
        val t = StudentTDistribution(errorDf.toDouble()).quantile(0.975)
        return copy(
            test = kind,
            effect = estimate,
            standardError = se,
            ciLower = estimate - t * se,
            ciUpper = estimate + t * se,
            statistic = test.f,
            numeratorDf = 1.0,
            denominatorDf = errorDf.toDouble(),
            p = test.p,
            log10P = test.log10P,
            rSquared = Double.NaN,
        )
    }

    private fun genotype(e: EncodedMarker, whitening: MlmWhitening, full: MlmBlockFit, main: AssociationRecord) {
        records += main
        val k = e.classLabels.size
        // TASSEL 5 tests additive and dominance contrasts only when the classes are exactly hom, hom, het.
        val homHomHet = k == 3 &&
            !heterozygous(e.classAlleleLabels[0]) &&
            !heterozygous(e.classAlleleLabels[1]) &&
            heterozygous(e.classAlleleLabels[2])
        if (homHomHet && full.df == 2) {
            val (add, addVariance) = whitening.contrast(full, doubleArrayOf(0.5, -0.5))
            val (dom, domVariance) = whitening.contrast(full, doubleArrayOf(-0.5, -0.5))
            records += main.withEstimate(AssociationTestKind.Additive, add, addVariance, full.errorDf)
            records += main.withEstimate(AssociationTestKind.Dominance, dom, domVariance, full.errorDf)
        }
        for (cls in 0 until k) {
            val last = cls == k - 1
            effects += effect(e, e.classLabels[cls], e.classCounts[cls]).copy(
                estimate = if (last) 0.0 else full.coefficients[cls],
                standardError = if (last) Double.NaN else full.standardErrors[cls],
            )
        }
    }

    private fun additive(e: EncodedMarker, full: MlmBlockFit, main: AssociationRecord) {
        val single = e.columnLabels.size == 1
        var record = main.withAlleles(e, e.columnLabels.joinToString(","), single)
        if (single) {
            record = record.copy(effect = full.coefficients[0], standardError = full.standardErrors[0])
                .withInterval(full.errorDf)
        }
        records += record
        e.columnLabels.forEachIndexed { j, label ->
            effects += effect(e, label, e.kept.size).copy(
                estimate = full.coefficients[j],
                standardError = full.standardErrors[j],
            )
        }
    }

    private fun additiveDominance(
        e: EncodedMarker,
        full: MlmBlockFit,
        additive: MlmBlockFit?,
        main: AssociationRecord,
        whitening: MlmWhitening,
    ) {
        val labels = e.columnLabels
        records += main.withAlleles(e, labels.joinToString(","), true)
        if (additive != null) {
            // As GLM: add from the model with the additive column alone, dom as what the dominance column adds after
            // it; effects are the full model's coefficients.
            records += main.withAlleles(e, labels[0], true)
                .withTest(whitening, additive.ss, additive.df, additive.errorDf).copy(
                    test = AssociationTestKind.Additive,
                    effect = full.coefficients[0],
                    standardError = full.standardErrors[0],
                    rSquared = Double.NaN,
                ).withInterval(full.errorDf)
            if (full.df > additive.df) {
                records += main.withAlleles(e, labels[1], true)
                    .withTest(whitening, full.ss - additive.ss, full.df - additive.df, full.errorDf).copy(
                        test = AssociationTestKind.Dominance,
                        comparisonAllele = "",
                        effect = full.coefficients[1],
                        standardError = full.standardErrors[1],
                        rSquared = Double.NaN,
                    ).withInterval(full.errorDf)
            }
        }
        labels.forEachIndexed { j, label ->
            effects += effect(e, label, e.kept.size).copy(
                estimate = full.coefficients[j],
                standardError = full.standardErrors[j],
            )
        }
    }

    private fun AssociationRecord.withInterval(errorDf: Int): AssociationRecord {
        if (standardError.isNaN()) return this
        val t = StudentTDistribution(errorDf.toDouble()).quantile(0.975)
        return copy(ciLower = effect - t * standardError, ciUpper = effect + t * standardError)
    }

    /** The effect allele, comparison allele, and allele counts of an additive record, as GLM writes them. */
    private fun AssociationRecord.withAlleles(
        e: EncodedMarker,
        effectAllele: String,
        single: Boolean,
    ): AssociationRecord {
        val copies = if (single) e.columns[0].sum() else Double.NaN
        val alleles = 2.0 * e.kept.size
        val comparison = e.comparisonAllele
        return copy(
            effectAllele = effectAllele,
            comparisonAllele = if (comparison == Allele.UNKNOWN) "" else Nucleotide.alleleString(comparison),
            alleleCount = if (single) copies.toInt() else -1,
            alleleFrequency = if (single) copies / alleles else Double.NaN,
            minorAlleleCount = if (single) minOf(copies, alleles - copies).toInt() else -1,
        )
    }

    private fun effect(e: EncodedMarker, allele: String, observations: Int) = AssociationEffect(
        trait = scan.trait,
        markerIndex = e.marker,
        marker = e.position.name,
        chromosome = e.position.chromosome.name,
        position = e.position.position,
        allele = allele,
        observations = observations,
        estimate = Double.NaN,
    )

    /** A class's allele string, such as `A:G`, is a heterozygote when its two alleles differ (`isHeterozygous`). */
    private fun heterozygous(alleles: String): Boolean {
        val colon = alleles.indexOf(':')
        return colon >= 0 && alleles.substring(0, colon) != alleles.substring(colon + 1)
    }
}
