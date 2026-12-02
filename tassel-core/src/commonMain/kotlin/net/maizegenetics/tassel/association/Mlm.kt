package net.maizegenetics.tassel.association

import net.maizegenetics.tassel.distance.DistanceMatrix
import net.maizegenetics.tassel.genotype.Allele
import net.maizegenetics.tassel.genotype.Nucleotide
import net.maizegenetics.tassel.math.Cholesky
import net.maizegenetics.tassel.math.CholeskyResult
import net.maizegenetics.tassel.math.DenseMatrix
import net.maizegenetics.tassel.math.HouseholderQr
import net.maizegenetics.tassel.math.Triangular
import net.maizegenetics.tassel.ops.ProgressReporter
import net.maizegenetics.tassel.ops.report
import net.maizegenetics.tassel.position.Position
import net.maizegenetics.tassel.stats.StudentTDistribution
import net.maizegenetics.tassel.stats.mixed.KinshipIncidence
import net.maizegenetics.tassel.stats.mixed.NullMixedModel
import net.maizegenetics.tassel.stats.mixed.NullModelFailure
import net.maizegenetics.tassel.stats.mixed.NullModelFit
import net.maizegenetics.tassel.stats.mixed.NullModelOptions
import net.maizegenetics.tassel.stats.model.AliasAwareQr
import net.maizegenetics.tassel.stats.model.DesignMatrix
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
 * @property nullModel the REML search and the kinship tolerance (TASSEL 5's tutorial kinship needs about `1e-2`)
 * @property maxP TASSEL 5's `mlmMaxP`: drop a marker iff `p > maxP`, so markers with no p are kept ([MaxPRule.Mlm])
 */
internal data class MlmOptions(
    val marker: MarkerOptions = MarkerOptions(classOrder = ClassOrder.Mlm),
    val nullModel: NullModelOptions = NullModelOptions(),
    val maxP: Double = 1.0,
    val blockSize: Int = MarkerSource.DEFAULT_MARKER_BLOCK_SIZE,
) {
    init {
        require(maxP in 0.0..1.0) { "maxP must be between 0 and 1: $maxP" }
        require(blockSize > 0) { "blockSize must be positive: $blockSize" }
        require(marker.encoding != MarkerEncoding.dosage) { "mlm does not test dosages yet" }
    }
}

/** How [mlm] fits a marker that drops observations of its trait (missing calls). Every choice gives the same results to rounding. */
internal enum class MlmDroppedRows {
    /** [Indicators], unless more rows are dropped than kept: then [PatternDecomposition]. */
    Auto,

    /** One rotated indicator column per dropped row on the trait's eigenbasis (ADR-0028). */
    Indicators,

    /** A Cholesky factor of the kept rows' own `Z K Z' + delta I`, independent of the eigenbasis. */
    PatternDecomposition,
}

/**
 * Settings of [mlm] that change how it works, not what it computes.
 *
 * @property patternCacheDoubles doubles the bases of missingness patterns may hold, per trait
 * @property rotationDoubles doubles one batch of rotated marker columns may hold: a site block is rotated in batches
 */
internal data class MlmTuning(
    val droppedRows: MlmDroppedRows = MlmDroppedRows.Auto,
    val patternCacheDoubles: Long = 4_000_000L,
    val rotationDoubles: Long = 4_000_000L,
) {
    init {
        require(patternCacheDoubles >= 0 && rotationDoubles > 0) { "budgets must be positive" }
    }
}

/** How [mlm] fitted each tested (trait, marker), for tests: on the whole set, with indicators, or on a decomposition. */
internal class MlmStats {
    var fullSet = 0L
    var indicators = 0L
    var patterns = 0L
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
) {
    /** `n - q`, the residual degrees of freedom of the null model. */
    val residualDf: Int get() = if (rank < 0) -1 else observations - rank

    val heritability: Double get() = 1.0 / (1.0 + delta)

    val flagText: String get() = flags.joinToString(",")
}

/**
 * TASSEL 5's MLM with variance components from the null model (P3D), for every trait and marker (tassel-6#197): per
 * trait, the REML null model of [NullMixedModel] on the observations with a kinship row, then every marker of [source]
 * tested with the variance components fixed. Sends one chunk per (trait, site block) to [sink], trait by trait in
 * marker order, and returns each trait's [MixedModelSummary].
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
 * 1-df Wald F. A monomorphic marker is reported with 0 df and `MarkerR2` 0, as TASSEL 5 reports it. Degrees of freedom
 * are ranks, not column counts, so an aliased marker column is left out and a marker with none left is `NotEstimable`.
 *
 * A trait whose null model fails (an invalid kinship, no residual degrees of freedom, no finite likelihood) gets a
 * `Failed` record with the reason for every marker. MLM never falls back to GLM (ADR-0028).
 *
 * Progress is reported per site block, which is where an engine cancels; the eigendecomposition reports its own.
 *
 * @see net.maizegenetics.analysis.association.CompressedMLMusingDoubleMatrix
 * @see net.maizegenetics.analysis.association.MLMPlugin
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
): List<MixedModelSummary> {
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
        val incidence = design?.let { KinshipIncidence.of(kinship, observations.map { phenotype.taxon(it) }) }
        val fit = if (design == null || incidence == null) {
            NullModelFit.Failure(NullModelFailure.NoResidualDegreesOfFreedom(0, 0), 0, 0)
        } else {
            NullMixedModel.fit(design, incidence, options.nullModel, progress)
        }
        when (fit) {
            is NullModelFit.Failure -> {
                val reason = "null model failed: " + fit.reason.message
                summaries += MixedModelSummary(name, fit.observations, fit.taxa, -1, notInKinship, failure = reason)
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
                            varianceEstimation = VarianceEstimation.P3d,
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
                summaries += summarize(name, notInKinship, model, design!!, observations.map { phenotype.taxon(it) })
                val scan = P3dScan(name, design, incidence!!, model, options, tuning, stats)
                for (block in source.scan(listOf(observations), options.marker, options.blockSize)) {
                    val records = ArrayList<AssociationRecord>()
                    val effects = ArrayList<AssociationEffect>()
                    scan.analyze(block, source, records, effects)
                    sink.accept(AssociationChunk(sequence++, records, effects))
                    done += block.markers.last - block.markers.first + 1
                    progress.report(done, total, "mlm")
                }
            }
        }
    }
    return summaries
}

/**
 * Runs [mlm] into an in-memory table with TASSEL 5's MLM `maxP` rule, the counts, each trait's null model, and
 * provenance (the kinship's size and scale, observations excluded by reason). [parameters] are recorded as given.
 */
internal suspend fun mlmTable(
    data: AssociationData,
    kinship: DistanceMatrix,
    source: MarkerSource,
    options: MlmOptions = MlmOptions(),
    parameters: Map<String, String> = emptyMap(),
    progress: ProgressReporter = ProgressReporter.None,
    tuning: MlmTuning = MlmTuning(),
): AssociationTable {
    val collector = AssociationCollector(options.maxP, MaxPRule.Mlm, data.traits)
    val summaries = mlm(data, kinship, source, options, collector, progress, tuning)
    val excluded = LinkedHashMap<String, Int>()
    data.traits.forEachIndexed { index, trait ->
        for ((reason, count) in data.excludedObservations[index]) excluded["$trait.$reason"] = count
        summaries[index].notInKinship.takeIf { it > 0 }?.let { excluded["$trait.kinship"] = it }
    }
    var diagonal = 0.0
    for (t in 0 until kinship.numberOfTaxa) diagonal += kinship.distance(t, t).toDouble()
    val provenance = AnalysisProvenance(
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
            append("; variance=p3d; traits=").append(data.traits.joinToString(","))
        },
        kinship = buildString {
            append("taxa=").append(kinship.numberOfTaxa)
            append(" mean_diagonal=").append(diagonal / kinship.numberOfTaxa)
            for (summary in summaries) {
                if (summary.kinshipMeanDiagonal.isNaN()) continue
                append("; ").append(summary.trait)
                append(" observed_mean_diagonal=").append(summary.kinshipMeanDiagonal)
            }
        },
        excludedObservations = excluded,
    )
    return collector.finish(provenance, summaries)
}

/** The summary of a fitted null model, with TASSEL 5's residuals `delta H^-1 (y - X b)`, which equal `y - X b - Z u`. */
private fun summarize(
    trait: String,
    notInKinship: Int,
    model: NullMixedModel,
    design: DesignMatrix,
    taxa: List<String>,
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
    )
}

/**
 * The base a marker's columns are residualized against: the trait's whitened fixed effects over the marker's kept rows,
 * factored, with the whitened response's residual and Buse's denominator over the same rows.
 *
 * In the eigenbasis ([lower] null) the system has [length] `= n` rows and the first `rank - baseRank` columns are the
 * dropped rows' indicators; on a pattern decomposition ([lower] the Cholesky factor of the kept rows' `H`) it has one
 * row per kept observation and no indicators.
 */
private class P3dBasis(
    val qr: HouseholderQr,
    val length: Int,
    val rank: Int,
    val baseRank: Int,
    val residual: DoubleArray,
    val denominator: Double,
    val lower: DenseMatrix?,
) {
    /** The rows left for the marker and the error: kept observations minus the base rank. */
    val dimension: Int get() = length - rank

    val doubles: Long get() = length.toLong() * rank + residual.size + (lower?.data?.size ?: 0)
}

/** A cache entry: null when the kept rows have no usable base. */
private class BasisHolder(val basis: P3dBasis?)

/** One marker's encoded columns, copied out of the loader's reused buffers. */
private class EncodedMarker(
    val marker: Int,
    val position: Position,
    /** Null when encoded; [SkipReason.Monomorphic] with [kept] set for a monomorphic `genotype` marker. */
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
private class P3dBlockFit(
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

/** The P3D scan of one trait: its whitened base, response, pattern cache, and record building. */
private class P3dScan(
    val trait: String,
    val design: DesignMatrix,
    val incidence: KinshipIncidence,
    val model: NullMixedModel,
    val options: MlmOptions,
    val tuning: MlmTuning,
    val stats: MlmStats?,
) {
    private val n = design.rows
    private val encoding = options.marker.encoding
    private val rotation = model.rotation
    private val sigma2 = model.geneticVariance
    private val sigma = sqrt(sigma2)
    private val flags = model.flags.joinToString(",") { it.label }
    private val scale = DoubleArray(n) { 1.0 / sqrt(rotation.eigenvalue(it) + model.delta) }
    private val y = design.response

    /** The null model's estimable fixed-effect columns, unwhitened. */
    private val baseColumns: DenseMatrix = run {
        val aliased = model.aliasedColumns.toSet()
        val kept = (0 until design.columnCount).filter { it !in aliased }
        DenseMatrix(n, kept.size).also { m ->
            kept.forEachIndexed { target, source ->
                design.matrix.data.copyInto(m.data, target * n, source * n, source * n + n)
            }
        }
    }
    private val whitenedBase: DenseMatrix = whiten(baseColumns)
    private val whitenedY = whiten(y)
    private val whitenedOne = whiten(DoubleArray(n) { 1.0 })
    private val full: P3dBasis = eigenBasis(IntArray(0), IntArray(n) { it })!!
    private val cache = PatternCache<BasisHolder>(tuning.patternCacheDoubles)
    private val columns = MarkerColumns(n)

    private fun whiten(vector: DoubleArray): DoubleArray {
        val rotated = rotation.rotate(vector)
        for (i in 0 until n) rotated[i] *= scale[i]
        return rotated
    }

    private fun whiten(matrix: DenseMatrix): DenseMatrix {
        val result = DenseMatrix(n, matrix.columns)
        for (j in 0 until matrix.columns) whiten(matrix.columnCopy(j)).copyInto(result.data, j * n)
        return result
    }

    suspend fun analyze(
        block: MarkerBlock,
        source: MarkerSource,
        records: MutableList<AssociationRecord>,
        effects: MutableList<AssociationEffect>,
    ) {
        val encoded = block.markers.map { encode(it, source.position(it), block.load(it, 0, columns)) }
        var start = 0
        while (start < encoded.size) {
            var end = start
            var width = 0
            while (end < encoded.size) {
                val more = if (encoded[end].rotated) encoded[end].columns.size else 0
                if (end > start && (width + more).toLong() * n > tuning.rotationDoubles) break
                if (more > 0) encoded[end].offset = width
                width += more
                end++
            }
            val rotated = if (width == 0) null else rotateBatch(encoded, start, end, width)
            for (i in start until end) fit(encoded[i], rotated, records, effects)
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
        val rotated = block.isNotEmpty() && pathFor(n - kept.size) != MlmDroppedRows.PatternDecomposition
        return EncodedMarker(
            marker,
            position,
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

    /** Where a marker that drops [dropped] rows is fitted; [MlmDroppedRows.Auto] is never returned. */
    private fun pathFor(dropped: Int): MlmDroppedRows = when {
        dropped == 0 -> MlmDroppedRows.Indicators
        tuning.droppedRows != MlmDroppedRows.Auto -> tuning.droppedRows
        2 * dropped > n -> MlmDroppedRows.PatternDecomposition
        else -> MlmDroppedRows.Indicators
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
        return rotation.rotate(g)
    }

    // --- bases ------------------------------------------------------------------------------------------------------

    private fun basisFor(e: EncodedMarker): P3dBasis? {
        if (e.kept.size == n) {
            stats?.let { it.fullSet++ }
            return full
        }
        val dropped = IntArray(n - e.kept.size)
        var next = 0
        var d = 0
        for (position in 0 until n) {
            val isKept = next < e.kept.size && e.kept[next] == position
            if (isKept) {
                next++
            } else {
                dropped[d++] = position
            }
        }
        val holder = cache.getOrPut(0, dropped, { it.basis?.doubles ?: 1L }) {
            val indicators = pathFor(dropped.size) == MlmDroppedRows.Indicators
            val viaIndicators = if (indicators) eigenBasis(dropped, e.kept) else null
            BasisHolder(viaIndicators ?: patternBasis(e.kept))
        }
        val basis = holder.basis ?: return null
        stats?.let { if (basis.lower == null) it.indicators++ else it.patterns++ }
        return basis
    }

    /**
     * The base in the eigenbasis: `[W E | W X0]` for the [dropped] rows' indicators `E`, factored in that order, or null
     * if an indicator came out aliased (then the kept rows need a decomposition of their own).
     */
    private fun eigenBasis(dropped: IntArray, kept: IntArray): P3dBasis? {
        val r = dropped.size
        val q = whitenedBase.columns
        val a = DenseMatrix(n, r + q)
        val u = rotation.vectors.data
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
        val mean = meanOf(kept)
        val centered = DoubleArray(n) { whitenedY[it] - mean * whitenedOne[it] }
        qr.applyQt(centered)
        // The first r reflectors are the indicators', and the later ones mix only rows past r, so this is the squared
        // norm of the centered response with the indicators projected out: (y - mean)' H_kept^-1 (y - mean).
        var denominator = 0.0
        for (i in r until n) denominator += centered[i] * centered[i]
        return P3dBasis(qr, n, alias.rank, alias.rank - r, z.copyOfRange(alias.rank, n), denominator, null)
    }

    /** The base on the [kept] rows alone, whitened by the Cholesky factor of their `Z K Z' + delta I`. */
    private fun patternBasis(kept: IntArray): P3dBasis? {
        val m = kept.size
        val h = DenseMatrix(m, m)
        for (b in 0 until m) {
            for (a in b until m) {
                h.data[b * m + a] = incidence.covariance(kept[a], kept[b]) + if (a == b) model.delta else 0.0
            }
        }
        val lower = (Cholesky.of(h) as? CholeskyResult.Success)?.factor?.lower() ?: return null
        val base = DenseMatrix(m, baseColumns.columns)
        for (j in 0 until baseColumns.columns) {
            val column = DoubleArray(m) { baseColumns[kept[it], j] }
            Triangular.solveLower(lower, m, column)
            column.copyInto(base.data, j * m)
        }
        val alias = AliasAwareQr.of(base, MLM_RANK_TOLERANCE)
        val qr = alias.qr ?: return null
        val z = DoubleArray(m) { y[kept[it]] }
        Triangular.solveLower(lower, m, z)
        qr.applyQt(z)
        val mean = meanOf(kept)
        val centered = DoubleArray(m) { y[kept[it]] - mean }
        Triangular.solveLower(lower, m, centered)
        var denominator = 0.0
        for (v in centered) denominator += v * v
        return P3dBasis(qr, m, alias.rank, alias.rank, z.copyOfRange(alias.rank, m), denominator, lower)
    }

    /** The arithmetic mean of the response over [kept], as TASSEL 5's `calculateRsquare` takes it. */
    private fun meanOf(kept: IntArray): Double {
        var sum = 0.0
        for (i in kept) sum += y[i]
        return sum / kept.size
    }

    // --- fits -------------------------------------------------------------------------------------------------------

    /** The block's columns whitened in [basis]'s system, before the base is projected out. */
    private fun whitened(e: EncodedMarker, basis: P3dBasis, rotated: DenseMatrix?): DenseMatrix {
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
    private fun fitBlock(basis: P3dBasis, whitened: DenseMatrix, subset: IntArray): P3dBlockFit? {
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
        return P3dBlockFit(ss, df, errorDf, coefficients, standardErrors, kept, qr.r(), unit)
    }

    /** A linear combination `c' b` of a fit's coefficients and its variance, from `sigma_g^2 c' (R'R)^-1 c`. */
    private fun contrast(fit: P3dBlockFit, c: DoubleArray): Pair<Double, Double> {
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

    private fun fit(
        e: EncodedMarker,
        rotated: DenseMatrix?,
        records: MutableList<AssociationRecord>,
        effects: MutableList<AssociationEffect>,
    ) {
        val record = AssociationRecord(
            trait = trait,
            markerIndex = e.marker,
            marker = e.position.name,
            chromosome = e.position.chromosome.name,
            position = e.position.position,
            model = AssociationModel.Mlm,
            encoding = encoding,
            minorObs = e.minorObs,
            geneticVariance = model.geneticVariance,
            residualVariance = model.residualVariance,
            heritability = model.heritability,
            varianceEstimation = VarianceEstimation.P3d,
            logLikelihood = model.logLikelihood,
            flags = flags,
        )
        if (e.skip != null && e.skip != SkipReason.Monomorphic) {
            records += record.copy(status = AssociationStatus.Skipped, skipReason = e.skip)
            return
        }
        val basis = basisFor(e)
        if (basis == null) {
            records += record.copy(
                status = AssociationStatus.Failed,
                message = "the covariance of the ${e.kept.size} observations with a call is not positive definite",
            )
            return
        }
        val counted = record.copy(observations = e.kept.size, taxa = taxa(e.kept))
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
        val whitened = whitened(e, basis, rotated)
        val all = IntArray(e.columns.size) { it }
        val full = fitBlock(basis, whitened, all)
        if (full == null) {
            records += counted.copy(status = AssociationStatus.Skipped, skipReason = SkipReason.NotEstimable)
            return
        }
        val additiveOnly = encoding == MarkerEncoding.additive
        val kind = if (additiveOnly) AssociationTestKind.Additive else AssociationTestKind.Genotype
        val main = counted.copy(test = kind).withTest(full.ss, full.df, full.errorDf)
            .copy(rSquared = full.ss / basis.denominator)
        when (encoding) {
            MarkerEncoding.genotype -> genotype(e, full, main, records, effects)
            MarkerEncoding.additive -> additive(e, full, main, records, effects)
            MarkerEncoding.additiveDominance -> {
                val additive = fitBlock(basis, whitened, intArrayOf(0))
                additiveDominance(e, full, additive, main, records, effects)
            }
            MarkerEncoding.dosage -> error("mlm does not test dosages")
        }
    }

    /** [ss] on [df] and [errorDf] as TASSEL 5's P3D Wald F, `ss / (df sigma_g^2)`. */
    private fun AssociationRecord.withTest(ss: Double, df: Int, errorDf: Int): AssociationRecord {
        val test = Fstat.of(ss / (df * sigma2), df, errorDf)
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

    private fun genotype(
        e: EncodedMarker,
        full: P3dBlockFit,
        main: AssociationRecord,
        records: MutableList<AssociationRecord>,
        effects: MutableList<AssociationEffect>,
    ) {
        records += main
        val k = e.classLabels.size
        // TASSEL 5 tests additive and dominance contrasts only when the classes are exactly hom, hom, het.
        val homHomHet = k == 3 &&
            !heterozygous(e.classAlleleLabels[0]) &&
            !heterozygous(e.classAlleleLabels[1]) &&
            heterozygous(e.classAlleleLabels[2])
        if (homHomHet && full.df == 2) {
            val (add, addVariance) = contrast(full, doubleArrayOf(0.5, -0.5))
            val (dom, domVariance) = contrast(full, doubleArrayOf(-0.5, -0.5))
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

    private fun additive(
        e: EncodedMarker,
        full: P3dBlockFit,
        main: AssociationRecord,
        records: MutableList<AssociationRecord>,
        effects: MutableList<AssociationEffect>,
    ) {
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
        full: P3dBlockFit,
        additive: P3dBlockFit?,
        main: AssociationRecord,
        records: MutableList<AssociationRecord>,
        effects: MutableList<AssociationEffect>,
    ) {
        val labels = e.columnLabels
        records += main.withAlleles(e, labels.joinToString(","), true)
        if (additive != null) {
            // As GLM: add from the model with the additive column alone, dom as what the dominance column adds after
            // it; effects are the full model's coefficients.
            records += main.withAlleles(e, labels[0], true).withTest(additive.ss, additive.df, additive.errorDf).copy(
                test = AssociationTestKind.Additive,
                effect = full.coefficients[0],
                standardError = full.standardErrors[0],
                rSquared = Double.NaN,
            ).withInterval(full.errorDf)
            if (full.df > additive.df) {
                records += main.withAlleles(e, labels[1], true)
                    .withTest(full.ss - additive.ss, full.df - additive.df, full.errorDf).copy(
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
        trait = trait,
        markerIndex = e.marker,
        marker = e.position.name,
        chromosome = e.position.chromosome.name,
        position = e.position.position,
        allele = allele,
        observations = observations,
        estimate = Double.NaN,
    )

    /** Distinct taxa among the [kept] observations (replicates share one). */
    private fun taxa(kept: IntArray): Int {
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

    /** A class's allele string, such as `A:G`, is a heterozygote when its two alleles differ (`isHeterozygous`). */
    private fun heterozygous(alleles: String): Boolean {
        val colon = alleles.indexOf(':')
        return colon >= 0 && alleles.substring(0, colon) != alleles.substring(colon + 1)
    }
}
