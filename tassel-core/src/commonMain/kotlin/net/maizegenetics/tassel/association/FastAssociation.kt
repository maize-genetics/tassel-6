package net.maizegenetics.tassel.association

import kotlinx.coroutines.currentCoroutineContext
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
import net.maizegenetics.tassel.table.doubleToString
import kotlin.math.sqrt

/** The operation id FastAssociation results and messages carry. */
internal const val FAST_ASSOCIATION = "fast-association"

/**
 * Settings of [fastAssociation], TASSEL 5's `FastMultithreadedAssociationPlugin` parameters, and the model choice of its
 * `EqtlAssociationPlugin` (tassel-6#248).
 *
 * @property maxP TASSEL 5's `MaxPValue`. A (trait, marker) pair is reported when its `r2` reaches the partial R^2 whose
 *   p-value is [maxP], so `1.0` reports every tested pair. A marker that fits a trait exactly has `p = 0` and is
 *   reported whatever [maxP] is ([exactFitTolerance]). The default is TASSEL 5's.
 * @property encoding The marker model (ADR-0026). [MarkerEncoding.additive], the default, is the 1-df test of the
 *   major-allele dosage, `FastMultithreadedAssociationPlugin`'s only model. [MarkerEncoding.additiveDominance] tests the
 *   dosage and a heterozygote indicator together, `EqtlAssociationPlugin`'s default (`addOnly = false`). `genotype` and
 *   `dosage` are `glm`'s and are refused.
 * @property missingGenotypes How a missing call enters the test (ADR-0026). The scan adjusts each marker once for every
 *   trait, so it cannot drop a marker's missing observations; [MissingGenotypes.imputeMean], the only policy, codes a
 *   missing call at the marker's mean, as TASSEL 5 does: at the major-allele frequency under [MarkerEncoding.additive],
 *   and at the mean dosage of the tested observations, and as not heterozygous, under
 *   [MarkerEncoding.additiveDominance]. It is named here so the configuration and the provenance say so.
 * @property blockSize Markers per site block: one progress step.
 * @property chunkRecords The most records a chunk of results holds, or one marker's worth for every worker if that is more
 *   (tassel-6#246): `max(chunkRecords, workers x traits)`, however many pairs the scan reports. A streamed report buffers
 *   no more than that, or twice that with a report writer beside the scan ([ReportWriter], tassel-6#280). It does not
 *   limit how many markers the workers scan between waits ([fastRunLength], tassel-6#285).
 */
internal data class FastAssociationOptions(
    val maxP: Double = DEFAULT_MAX_P,
    val encoding: MarkerEncoding = MarkerEncoding.additive,
    val missingGenotypes: MissingGenotypes = MissingGenotypes.imputeMean,
    val blockSize: Int = MarkerSource.DEFAULT_MARKER_BLOCK_SIZE,
    val chunkRecords: Int = DEFAULT_CHUNK_RECORDS,
) {
    init {
        require(maxP in 0.0..1.0) { "maxP must be between 0 and 1: $maxP" }
        require(encoding == MarkerEncoding.additive || encoding == MarkerEncoding.additiveDominance) {
            "$FAST_ASSOCIATION tests encoding = additive or additiveDominance. For encoding = ${encoding.name}, " +
                "use glm"
        }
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
 * Each taxon must have one observation (tassel-6#246). The test counts every observation as independent, but a taxon's
 * replicates share its marker value and its genetic background, so replicates would make p too small. TASSEL 5 tests
 * them as independent; TASSEL 6 refuses them, before the missing values, and points to `blues` (the taxon means, then
 * `fast-association`), `glm` (the marker tested against taxa within the marker, ADR-0026), and `mlm`.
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
        ): FastAssociationData = currentCoroutineContext()[AssociationProfile].stage(AssociationStage.Align) {
            of(AssociationData.align(dataSet, progress), spec)
        }

        /**
         * Selects traits and fixed effects of [data] by [spec] and checks that each taxon has one observation and that
         * the traits and fixed effects are complete.
         *
         * @throws IllegalArgumentException naming a replicated taxon, or the first incomplete factor, covariate, or
         *   trait.
         */
        fun of(data: GenotypePhenotype, spec: AssociationSpec = AssociationSpec()): FastAssociationData {
            val phenotype = data.phenotype
            val (traits, covariates, factors) = resolveRoles(phenotype, spec, FAST_ASSOCIATION)
            val values = phenotype.attributes.filter { it !is TaxaAttribute }
            val observations = (0 until data.numberOfObservations)
                .filter { row -> values.any { !it.isMissing(row) } }
                .toIntArray()
            val replicated = observations.asIterable().groupingBy { phenotype.taxon(it) }.eachCount()
                .filterValues { it > 1 }
            require(replicated.isEmpty()) {
                val (taxon, count) = replicated.entries.first()
                val more = when (val others = replicated.size - 1) {
                    0 -> ""
                    1 -> ", and 1 other taxon is replicated"
                    else -> ", and $others other taxa are replicated"
                }
                "$FAST_ASSOCIATION tests every observation as independent, so each taxon must have one: taxon " +
                    "'$taxon' has $count observations$more. Average the replicates with blues and test the means " +
                    "with $FAST_ASSOCIATION, or use glm, which tests the marker against taxa within the marker, or mlm"
            }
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

/**
 * Which kernel [fastAssociation] tests markers with. Every kernel gives the same pairs in the same order, with the same
 * df and counts, and the same statistics to rounding (ADR-0025, ADR-0029); `FastAssociationParityTest` runs each entry
 * against [Reference]. A scan picks its own ([chooseFastKernel], tassel-6#287) unless code or a test names one, as with
 * [GlmKernel]: no operation parameter sets it.
 */
internal enum class FastKernel {
    /**
     * [FastWorker], the scan as first ported (tassel-6#245, tassel-6#248): one marker at a time against every trait, each
     * inner product added up in observation order. It runs where tiles do not pay or do not fit, and is the path other
     * kernels are checked against (tassel-6#283), so change its arithmetic only to fix a bug: a test pins its `r2` and `F`
     * bit for bit.
     */
    Reference,

    /**
     * [TiledWorker] (tassel-6#284, tassel-6#286): up to [TILE_MARKERS] markers of a run against every trait together, so
     * the trait residuals are read from memory once per tile instead of once per marker. Its results are [Reference]'s
     * bit for bit under both marker models. A tile is never more than a worker's share of a run ([fastRunLength]). Where
     * that is one marker, the additive model scans as [Reference] does.
     */
    Tiled,
}

/** What a scan found besides its records, for the provenance and for tests. */
internal class FastAssociationSummary(
    /** TASSEL 5's `errdf` of a 1-df test: observations less the base model's rank less the marker. */
    val errorDf: Int,
    /** The partial R^2 a 1-df test must reach to be reported; an exact fit's is 1 ([exactFitTolerance]). */
    val minR2: Double,
    /**
     * Markers with nothing left once the base model is projected out (TASSEL 5: "probably invariant"); under
     * [MarkerEncoding.additiveDominance], markers whose additive column has nothing left.
     */
    val invariantMarkers: Int,
    /** Traits with nothing left once the base model is projected out, in their order: not tested. */
    val constantTraits: List<String> = emptyList(),
    /**
     * Under [MarkerEncoding.additiveDominance], the partial R^2 a 2-df test must reach to be reported; `NaN` under
     * [MarkerEncoding.additive]. Its error df is [errorDf] - 1.
     */
    val minR2TwoDf: Double = Double.NaN,
    /**
     * Under [MarkerEncoding.additiveDominance], markers tested with 1 df because the heterozygote indicator has nothing
     * left once the base model and the additive column are fitted.
     */
    val oneDfMarkers: Int = 0,
    /** The kernel that ran: the one the caller named, or else the one [chooseFastKernel] chose. */
    val kernel: FastKernel = FastKernel.Reference,
)

/**
 * The provenance reason ([AnalysisProvenance.excludedTraits]) for a trait with no variation left once the mean, the
 * factors, and the covariates are fitted, which `fast-association` does not test (tassel-6#246).
 */
internal const val NO_VARIATION = "NoVariation"

/** At most [shown] of [names], comma-separated, then how many more there are. */
internal fun traitList(names: List<String>, shown: Int = 10): String {
    val listed = names.take(shown).joinToString(", ")
    return if (names.size <= shown) listed else "$listed, and ${names.size - shown} more"
}

/**
 * TASSEL 5's FastAssociation (tassel-6#245): the 1-df additive test of the major-allele dosage of every marker against
 * every trait, on observations where the traits and fixed effects are complete and a missing call is imputed at the
 * marker's mean. Results go to [sink] as [AssociationRecord]s, marker by marker and traits in their order within a
 * marker; only pairs whose `r2` reaches [FastAssociationSummary.minR2] get a record.
 *
 * - The base model (the mean, the factors, the covariates) is factored once ([DesignMatrix], with the GLM's aliasing
 *   rule), and each trait is centered, rotated by `Q'` once, and kept as its unit-length residual: TASSEL 5 centers each
 *   trait, projects out the base, and scales it.
 * - A trait whose residual norm is below `1e-10` has no variation outside the base model. It is not tested, and is
 *   listed in [FastAssociationSummary.constantTraits]; the other traits' records do not depend on it (tassel-6#246).
 *   TASSEL 5 fails on such a trait: its worker threads stop on a null trait and the run hangs.
 * - A marker is coded once per observation as `x = (copies of the major allele) / 2 - (major-allele frequency)`, with
 *   `0` for a fully missing call `N/N`, so the call is imputed at the frequency; the major allele and its frequency
 *   ([AlleleStats], TASSEL 5's order) are counted over the genotyped taxa of [FastAssociationData.data], whether or not
 *   each has a tested observation. `x` is rotated by `Q'` once. If its residual norm is below `1e-10` the marker is
 *   skipped, as TASSEL 5 skips it; otherwise `r2` is its squared inner product with each unit trait residual.
 * - `F = r2 / (1 - r2) * errorDf` and `p` are TASSEL 5's, with `errorDf = n - rank - 1`, and are only computed for a
 *   pair that is reported.
 * - A marker that fits a trait exactly, with `1 - r2` no more than rounding ([exactFitTolerance]), is a perfect fit
 *   under both marker models: `r2 = 1`, `F = Infinity`, `p = 0`, `log10 p = -Infinity`, reported at any `maxP`
 *   (tassel-6#321). TASSEL 5 computes `F` and `p` from the rounding, and prints `p = NaN` where `r2` is above 1.
 *
 * With [FastAssociationOptions.encoding] [MarkerEncoding.additiveDominance], each marker is TASSEL 5's
 * `EqtlAssociationPlugin` model instead (tassel-6#248):
 *
 * - Two columns per observation: `add = (copies of the major allele) / 2`, with a fully missing call set to the mean
 *   `add` of the other tested observations, not to the frequency; and `dom = 1` for a call whose two alleles differ, a
 *   half call such as `A/N` included, and `0` otherwise, `N/N` and an observation with no genotype row included. The
 *   major allele is counted as above. Both are centered and rotated by `Q'`.
 * - If `add` has a residual norm below `1e-10`, the marker is not tested (TASSEL 5 gets `NaN` there and reports
 *   nothing). Otherwise `dom` is orthogonalized against `add`, and if what is left has a norm below `1e-10` the marker is
 *   tested with 1 df on `add` alone; else with 2 df on both. `r2` is the sum of the squared inner products of the unit
 *   columns with each unit trait residual.
 * - `F = r2 / (1 - r2) * errorDf / df` with `errorDf = n - rank - df`, and the threshold is the partial R^2 whose p is
 *   `maxP` at that df. The record's `numeratorDf` is the df, which the report writes; TASSEL 5 writes 1 on every row.
 *
 * How much the workers scan at a time does not depend on how much is sent at a time (tassel-6#285). A site block is scanned
 * in runs of markers ([fastRunLength]), in two steps:
 *
 * 1. Up to [workers] workers take the run's markers from the shared, read-only site block, up to [TILE_MARKERS] a turn
 *    ([fastTurn], [shareWork]), and note the pairs that reach the threshold under their marker ([MarkerHits]), as
 *    numbers rather than records, so what a run holds stays small when every pair is reported.
 * 2. The run's markers are cut, in order, into chunks within [FastAssociationOptions.chunkRecords] records. The same
 *    workers make a chunk's records, and [sink] takes it before the next chunk is made. A run without hits sends nothing.
 *
 * A run that fits one chunk even if every pair is reported takes one step: a worker makes a marker's records as soon as
 * it has tested it. The runs of the first site block are that short where they can be ([fastFirstBlockRun]).
 *
 * So at any time the scan holds one run's hits and one chunk's records, and a slow sink holds the workers up instead of
 * letting results pile up. A marker's hits depend on nothing another marker does and are read back in marker order, so any
 * [workers], finishing in any order, give the same records in the same order. Progress is per block. A cancelled scan stops
 * within one marker of each worker, or four traits of a tile. Every [kernel] gives the same result to rounding.
 *
 * **Memory** (tassel-6#287). Besides its inputs the scan holds, for `n` observations, `T` tested traits, `W` workers, `c`
 * columns a marker (1, or 2 under [MarkerEncoding.additiveDominance]), and runs of `R` markers ([fastRunLength]), about
 *
 * | What | Bytes | With 1,000 observations, 2,000 traits, and 64 workers |
 * |---|---|---:|
 * | Each trait's residuals, shared | `8 n T` | 16 MB |
 * | Each worker's marker | `8 n c W` | 0.5 MB |
 * | Tiles of `B = min(32, R / W)` markers, only under [FastKernel.Tiled] | `8 n c B W` | 16 MB, 33 MB with 2 columns |
 * | One site block | [FastAssociationOptions.blockSize] x the genotyped taxa | 4 MB |
 * | The pairs one run reports | `12` each, so at most `12 R T` | 98 MB if every pair is reported |
 * | The records of one chunk, or two with a [ReportWriter] | about 300 each, at most [fastChunkLimit] of them | 38 MB |
 *
 * None of these grows with the number of markers. `R` is at most `max(2 x 32 W, chunkRecords / T)` and a site block, so
 * all but the first and the site block grow with the workers. [chooseFastKernel] does without tiles where they would take
 * more than [associationScratchBytes].
 *
 * @param kernel The kernel to test with, for code and tests; null, the default, leaves it to [chooseFastKernel].
 * @throws IllegalArgumentException when no error degree of freedom is left, or no trait has variation outside the base
 *   model.
 * @see net.maizegenetics.analysis.association.FastMultithreadedAssociationPlugin
 * @see net.maizegenetics.analysis.association.EqtlAssociationPlugin
 * @see net.maizegenetics.stats.linearmodels.SolveByOrthogonalizing
 */
internal suspend fun fastAssociation(
    input: FastAssociationData,
    options: FastAssociationOptions,
    sink: AssociationSink,
    progress: ProgressReporter = ProgressReporter.None,
    workers: Int = associationWorkerCount(),
    kernel: FastKernel? = null,
): FastAssociationSummary = scanPlan(FastPlan(input, options), options, sink, progress, workers, kernel)

/** The scan of [fastAssociation], once [plan] has fitted the base model and adjusted the traits. */
private suspend fun scanPlan(
    plan: FastPlan,
    options: FastAssociationOptions,
    sink: AssociationSink,
    progress: ProgressReporter,
    workers: Int,
    kernel: FastKernel?,
): FastAssociationSummary {
    require(workers > 0) { "workers must be positive: $workers" }
    val genotypes = plan.data.genotypes
    val total = genotypes.numberOfSites.toLong()
    val runLength = fastRunLength(options, plan.traits.size, workers)
    val chunkLimit = fastChunkLimit(options, plan.traits.size, workers)
    // Off unless a benchmark asks for it (tassel-6#282).
    val profile = currentCoroutineContext()[FastScanProfile]
    val clocks = profile?.begin(workers, plan.traits.size, runLength)
    val longest = minOf(runLength.toLong(), total).toInt()
    val tileMarkers = minOf(TILE_MARKERS, dividedUp(longest, workers)) // no turn is longer
    val used = kernel ?: chooseFastKernel(plan.traits.size, plan.n, workers, tileMarkers, options.encoding)
    val states = Array(workers) {
        when (used) {
            FastKernel.Reference -> FastWorker(plan, clocks?.get(it))
            FastKernel.Tiled -> TiledWorker(plan, clocks?.get(it), tileMarkers)
        }
    }
    val hits = Array(longest) { MarkerHits(plan.traits.size) }
    var done = 0L
    var sequence = 0
    var run = fastFirstBlockRun(options, plan.traits.size, workers)
    progress.report(0L, total, FAST_ASSOCIATION)
    for (block in genotypes.siteBlocks(options.blockSize, plan.genotyped)) {
        val count = block.sites.last - block.sites.first + 1
        var start = 0
        while (start < count) {
            val first = block.sites.first + start
            val length = minOf(run, count - start)
            // The records of each marker, if the run is sure to fit one chunk.
            val made = if (length.toLong() * plan.traits.size <= chunkLimit) MarkerArrays(length) else null
            profile?.lap(FastScanSection.Blocks)
            val testers = shareWork(length, fastTurn(length, workers), workers) { w, queue ->
                states[w].scan(block, first, queue, hits, made)
            }
            profile?.endRun(testers, length)
            if (made != null) {
                val records = made.joined()
                if (records.isEmpty()) {
                    profile?.lap(FastScanSection.Records)
                } else {
                    profile?.endChunk(0)
                    sink.accept(AssociationChunk(sequence++, records))
                    profile?.lap(FastScanSection.Sink)
                }
            }
            var next = if (made == null) 0 else length
            while (next < length) {
                val chunk = HitChunk.of(hits, next, length, chunkLimit)
                next = chunk.end
                if (chunk.size == 0) continue
                val records = arrayOfNulls<AssociationRecord>(chunk.size)
                val makers = shareWork(chunk.size, RECORDS_PER_TURN, workers) { w, queue ->
                    states[w].makeRecords(hits, first, chunk, queue, records)
                }
                profile?.endChunk(makers)
                @Suppress("UNCHECKED_CAST") // Every range of the queue was taken, so every record is there.
                sink.accept(AssociationChunk(sequence++, (records as Array<AssociationRecord>).asList()))
                profile?.lap(FastScanSection.Sink)
            }
            start += length
        }
        run = runLength
        done += count
        progress.report(done, total, FAST_ASSOCIATION)
        profile?.lap(FastScanSection.Progress)
    }
    return FastAssociationSummary(
        plan.errorDf,
        plan.minR2,
        states.sumOf { it.invariant },
        plan.constantTraits,
        plan.minR2TwoDf,
        states.sumOf { it.oneDf },
        used,
    )
}

/**
 * The most markers of a run, between two waits for every worker: [RUN_TILES] full tiles for each of [workers], or, with
 * few traits, as many markers as a chunk of results holds if every pair is reported. Never more than a site block. The
 * pairs a run finds wait as [MarkerHits], so this bounds them at `12 x run x traits` bytes.
 */
internal fun fastRunLength(options: FastAssociationOptions, traits: Int, workers: Int): Int =
    maxOf(options.chunkRecords / traits.toLong(), workers.toLong() * RUN_TILES * TILE_MARKERS)
        .coerceAtMost(options.blockSize.toLong()).toInt()

/**
 * The most markers of a run in a scan's first site block: what one chunk of results holds if every pair is reported, where
 * that is a full pass of the tiled kernel for each of [workers], and [fastRunLength] where it is not. Code is slow until it
 * has been compiled. In a run of one chunk each marker's records are made right after its tests, so the two warm up
 * together; in a longer one the records wait, and with 200 traits and every pair reported a complete command took a
 * sixth longer (tassel-6#285).
 */
internal fun fastFirstBlockRun(options: FastAssociationOptions, traits: Int, workers: Int): Int {
    val longest = fastRunLength(options, traits, workers)
    val short = options.chunkRecords / traits
    return if (short >= workers.toLong() * PASS_COLUMNS) minOf(short, longest) else longest
}

/**
 * The markers a worker takes at a time from a run of [markers]: no more than a full tile, and as many turns for each worker
 * as that takes. Full tiles alone would leave some workers a turn short: of 327 markers for four workers, 11 tiles, one
 * worker would do 96 and the others would wait, where an even share is 82.
 */
internal fun fastTurn(markers: Int, workers: Int): Int =
    dividedUp(markers, workers * dividedUp(markers, workers * TILE_MARKERS))

/** The most records of a chunk ([FastAssociationOptions.chunkRecords]): always enough for one marker. */
internal fun fastChunkLimit(options: FastAssociationOptions, traits: Int, workers: Int): Int =
    maxOf(options.chunkRecords.toLong(), workers.toLong() * traits).coerceAtMost(Int.MAX_VALUE.toLong()).toInt()

/**
 * Full tiles a run holds for every worker (tassel-6#285). Workers take tiles in turn, so with two a fast one can do more
 * than its share: on 64 workers and 2,000 traits they waited 12% of the time for the last one, against 17% with one. Four
 * was within noise of two on 16 workers, and what a run may hold in memory grows with it (`docs/poc/benchmarks.md`).
 */
internal const val RUN_TILES = 2

/** Records a worker makes a turn, about half a millisecond's work. No more than this are made without other workers. */
private const val RECORDS_PER_TURN = 256

/**
 * The pairs of one marker of a run whose `r2` reached the threshold: each trait's index and `r2` as a kernel computed it,
 * 12 bytes, against about 300 for an [AssociationRecord] (tassel-6#285). One worker fills it, traits in order, and after
 * the run others read it. It is used again for the next run, and keeps its arrays, which grow to [traits] at most.
 */
private class MarkerHits(private val traits: Int) {
    private var traitIndices = IntArray(0)
    private var values = DoubleArray(0)
    private var alleles: AlleleStats? = null
    var size = 0
        private set

    /** The df of the marker's tests: 1 unless the kernel says otherwise after [begin]. */
    var df = 1

    val stats: AlleleStats get() = checkNotNull(alleles)

    /** Empties this for a marker with [stats]. */
    fun begin(stats: AlleleStats) {
        alleles = stats
        df = 1
        size = 0
    }

    fun add(trait: Int, r2: Double) {
        if (size == traitIndices.size) {
            val capacity = minOf(traits.toLong(), maxOf(16L, 2L * size)).toInt()
            traitIndices = traitIndices.copyOf(capacity)
            values = values.copyOf(capacity)
        }
        traitIndices[size] = trait
        values[size++] = r2
    }

    val indices: IntRange get() = 0 until size

    fun trait(i: Int): Int = traitIndices[i]

    fun r2(i: Int): Double = values[i]
}

/** The records of each marker of a run of [markers], made by the worker that tested it; none for a marker without hits. */
private class MarkerArrays(markers: Int) {
    private val made = arrayOfNulls<Array<AssociationRecord?>>(markers)

    operator fun set(marker: Int, records: Array<AssociationRecord?>) {
        made[marker] = records
    }

    /** All of them, in marker order. */
    fun joined(): List<AssociationRecord> {
        val records = arrayOfNulls<AssociationRecord>(made.sumOf { it?.size ?: 0 })
        var next = 0
        for (marker in made) {
            if (marker == null) continue
            marker.copyInto(records, next)
            next += marker.size
        }
        @Suppress("UNCHECKED_CAST") // Each marker's array was filled before it was set.
        return (records as Array<AssociationRecord>).asList()
    }
}

/**
 * Whole markers of a run, from [start] to before [end], whose hits make one chunk of results. [offsets] has where each
 * marker's records start in the chunk, and then [size], their number.
 */
private class HitChunk private constructor(val start: Int, val end: Int, private val offsets: IntArray) {
    val size: Int get() = offsets[end - start]

    /** Calls [visit] with each marker whose records are in [range] of the chunk, and with which of its hits those are. */
    inline fun forEachMarker(range: IntRange, visit: (marker: Int, record: Int, hits: IntRange) -> Unit) {
        var marker = 0
        while (offsets[marker + 1] <= range.first) marker++
        var record = range.first
        while (record <= range.last) {
            val stop = minOf(offsets[marker + 1], range.last + 1)
            if (stop > record) visit(start + marker, record, record - offsets[marker] until stop - offsets[marker])
            record = stop
            marker++
        }
    }

    companion object {
        /** As many markers of [hits] from [start], before [length], as have at most [limit] hits. */
        fun of(hits: Array<MarkerHits>, start: Int, length: Int, limit: Int): HitChunk {
            val offsets = IntArray(length - start + 1)
            var end = start
            while (end < length && hits[end].size <= limit - offsets[end - start]) {
                offsets[end - start + 1] = offsets[end - start] + hits[end].size
                end++
            }
            return HitChunk(start, end, offsets)
        }
    }
}

/**
 * [fastAssociation] into an [AssociationTable] with its provenance (ADR-0027). With [files], the report goes to a file
 * as each chunk arrives ([FastAssociationReportStream], tassel-6#246) and the table keeps the counts and the provenance
 * but no records; the file is deleted if the run fails. The base model is fitted before the file is opened, so a run
 * refused there leaves no file. Traits that are not tested are listed in the provenance under [NO_VARIATION], which
 * makes them an [AssociationTable.warnings] entry.
 */
internal suspend fun fastAssociationTable(
    input: FastAssociationData,
    options: FastAssociationOptions = FastAssociationOptions(),
    parameters: Map<String, String> = emptyMap(),
    progress: ProgressReporter = ProgressReporter.None,
    workers: Int = associationWorkerCount(),
    files: FastAssociationFiles? = null,
    kernel: FastKernel? = null,
): AssociationTable {
    val plan = FastPlan(input, options)
    // The scan reports by the R^2 threshold itself, so the collector keeps every record it is sent.
    val profile = currentCoroutineContext()[AssociationProfile]
    val writer = files?.let { reportWriter(StreamingAnalysis.FastAssociation) }
    val stream = files?.let { given ->
        profile.openReports(writer) { rename, reportProfile ->
            FastAssociationReportStream.open(FastAssociationFiles(rename(given.outputFile)), reportProfile)
        }
    }
    // The kernel drops pairs above maxP before the collector sees them, so there is no lambda GC (tassel-6#207).
    val collector = AssociationCollector(
        1.0,
        MaxPRule.Glm,
        plan.traits,
        stream,
        genomicInflation = false,
        profile = profile,
        writer = writer,
    )
    var summary: FastAssociationSummary? = null
    return collector.collect(
        scan = { summary = scanPlan(plan, options, collector, progress, workers, kernel) },
        finish = {
            val scan = checkNotNull(summary)
            val excludedMarkers = mapOf(SkipReason.NotEstimable.name to scan.invariantMarkers).filterValues { it > 0 }
            finish(
                AnalysisProvenance(
                    operation = FAST_ASSOCIATION,
                    parameters = mapOf(
                        "maxP" to doubleToString(options.maxP),
                        "encoding" to options.encoding.name,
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
                    model = describeFastModel(input, plan.traits, options, scan),
                    excludedObservations = input.excludedObservations,
                    excludedMarkers = excludedMarkers,
                    excludedTraits = mapOf(NO_VARIATION to scan.constantTraits).filterValues { it.isNotEmpty() },
                ),
            )
        },
    )
}

private fun describeFastModel(
    input: FastAssociationData,
    traits: List<String>,
    options: FastAssociationOptions,
    scan: FastAssociationSummary,
) = buildString {
    append("trait ~ 1")
    input.factors.forEach { append(" + factor(").append(it).append(')') }
    input.covariates.forEach { append(" + ").append(it) }
    if (options.encoding == MarkerEncoding.additiveDominance) {
        append(" + marker[additiveDominance: major-allele dosage + heterozygote indicator]")
        append("; missingGenotypes=").append(options.missingGenotypes.name)
        append(" (the dosage at the mean of the ").append(input.observations.size)
        append(" tested observations; a missing call is not heterozygous)")
        append("; marker_df=2, or 1 at ").append(scan.oneDfMarkers)
        append(" markers whose heterozygote indicator is aliased")
        append("; error_df=").append(scan.errorDf - 1).append(" (2 df), ").append(scan.errorDf).append(" (1 df)")
        append("; min_r2=").append(doubleToString(scan.minR2TwoDf)).append(" (2 df), ")
        append(doubleToString(scan.minR2)).append(" (1 df)")
    } else {
        append(" + marker[additive: major-allele dosage]")
        append("; missingGenotypes=").append(options.missingGenotypes.name)
        append(" (at the major-allele frequency of ").append(input.data.genotypeTaxonIndices().size)
        append(" genotyped taxa)")
        append("; error_df=").append(scan.errorDf)
        append("; min_r2=").append(doubleToString(scan.minR2))
    }
    append("; traits=").append(traits.joinToString(","))
}

/**
 * Below this norm a centered and projected vector is treated as zero: TASSEL 5's `SolveByOrthogonalizing.tol`, an
 * absolute bound on the norm.
 */
private const val INVARIANT_NORM = 1e-10

/** The spacing of doubles just above 1, `2^-52`. */
private const val EPSILON = 2.220446049250313E-16

/**
 * The most `1 - r2` can be, over [observations] observations, for the marker to fit the trait exactly (tassel-6#321):
 * [GLM_ZERO_RESIDUAL], or `n` times the double spacing at 1 once that is more, from 451 observations on.
 *
 * `r2` is a squared inner product of unit vectors, whose rounding grows with their length. In scans of traits that are
 * exactly a marker's dosage it moved `r2` from 1 by up to `1.4e-14` at 300 observations, `5.6e-13` at 10,000, and
 * `6.5e-13` at 20,000, so a fixed `1e-13` misses exact fits in large panels. `n` spacings are about four times that or
 * more.
 *
 * GLM's rule is a share of the trait's `Σy²`, not of what the base model leaves of it. So a trait whose mean is large
 * against its spread, such as `100.1 + 0.3 x copies`, can be an exact fit there and not here: stored as a `float` it is
 * no longer exactly the marker's dosage, and its residual, though small, is more than the scan's rounding.
 */
internal fun exactFitTolerance(observations: Int): Double = maxOf(GLM_ZERO_RESIDUAL, observations * EPSILON)

/**
 * The base model factored once and every trait adjusted for it, shared read-only by the workers. Built before a report
 * file is opened, so a refusal here leaves no file.
 *
 * @throws IllegalArgumentException when no error degree of freedom is left, or no trait has variation outside the base
 *   model.
 */
private class FastPlan(input: FastAssociationData, options: FastAssociationOptions) {
    val data = input.data

    /** The traits tested: those of [input] with variation outside the base model, in their order. */
    val traits: List<String>

    /** The traits of [input] with no variation outside the base model (TASSEL 5 fails on them), in their order. */
    val constantTraits: List<String>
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

    /** Whether each marker is TASSEL 5's `EqtlAssociationPlugin` additive + dominance pair of columns. */
    val dominance = options.encoding == MarkerEncoding.additiveDominance

    /** The error df of a 1-df test, `n - rank - 1`; a 2-df test has one fewer. */
    val errorDf: Int

    /** The partial R^2 whose p is `maxP` in a 1-df test. A kernel compares with [keepR2], not with this. */
    val minR2: Double

    /** The partial R^2 whose p is `maxP` in a 2-df test under [dominance]; `NaN` otherwise. */
    val minR2TwoDf: Double

    /** An `r2` that reaches this is 1 to rounding: the marker fits the trait exactly ([exactFitTolerance]). */
    val exactR2: Double = 1.0 - exactFitTolerance(n)

    /** What the `r2` a kernel computes must reach in a 1-df test to be reported: [minR2], or an exact fit. */
    val keepR2: Double

    /** As [keepR2] for a 2-df test under [dominance]; `NaN` otherwise. */
    val keepR2TwoDf: Double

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
        // TASSEL 5's EqtlAssociationPlugin builds the 2-df F distribution before any marker, so it needs one more.
        val markerDf = if (dominance) 2 else 1
        require(n - rank - markerDf > 0) {
            val marker = if (dominance) "the marker's additive and dominance columns" else "the marker"
            "$FAST_ASSOCIATION needs at least one error degree of freedom: $n observations, a base model of rank " +
                "$rank, and $marker leave ${n - rank - markerDf}"
        }
        // The intercept is a nonzero column, so with an error degree of freedom there is a factor.
        qr = checkNotNull(design.decomposition.qr)
        minR2 = minimumR2(options.maxP, 1, errorDf)
        minR2TwoDf = if (dominance) minimumR2(options.maxP, 2, errorDf - 1) else Double.NaN
        keepR2 = minOf(minR2, exactR2)
        keepR2TwoDf = minOf(minR2TwoDf, exactR2)

        val length = n - rank
        val tested = ArrayList<String>(input.traits.size)
        val constant = ArrayList<String>()
        val columns = DenseMatrix(length, input.traits.size).data
        val y = DoubleArray(n)
        for (name in input.traits) {
            val values = data.phenotype.attribute(name) as NumericAttribute
            for (i in 0 until n) y[i] = values.value(observations[i])
            // Centered first, as TASSEL 5 centers it. Q' leaves rounding of the order of eps * |y| in the residual, so
            // an uncentered constant trait of 1e4 or more would pass the absolute bound below as scaled noise.
            val mean = y.sum() / n
            for (i in 0 until n) y[i] -= mean
            qr.applyQt(y)
            var sum = 0.0
            for (i in rank until n) sum += y[i] * y[i]
            val norm = sqrt(sum)
            if (norm < INVARIANT_NORM) {
                constant += name
                continue
            }
            val offset = tested.size * length
            for (i in 0 until length) columns[offset + i] = y[rank + i] / norm
            tested += name
        }
        require(tested.isNotEmpty()) {
            "$FAST_ASSOCIATION has no trait to test: ${traitList(constant)} " +
                "${if (constant.size == 1) "has" else "have"} no variation left once the mean, factors, and " +
                "covariates are fitted"
        }
        traits = tested
        constantTraits = constant
        val used = length * tested.size
        residuals = DenseMatrix(length, tested.size, if (used == columns.size) columns else columns.copyOf(used))
    }

    /**
     * TASSEL 5's `calculateR2Fromp`: the `r2` at which `p = maxP` for a test of [df] df, from the F quantile `f` as
     * `df f / (errorDf + df f)`. A `maxP` of 1 gives 0, which every pair reaches; a `maxP` of 0 gives 1, which only a
     * perfect fit reaches.
     */
    private fun minimumR2(maxP: Double, df: Int, errorDf: Int): Double {
        val f = FDistribution(df.toDouble(), errorDf.toDouble()).inverseSf(maxP)
        return if (f.isInfinite()) 1.0 else df * f / (errorDf + df * f)
    }
}

/**
 * One worker's buffers and counts under [FastKernel.Reference]. Tests the markers it takes of a run ([scan]), then makes
 * the records it takes of the run's chunks ([makeRecords]), timing each phase with [clock] when the scan is profiled
 * (tassel-6#282).
 */
private open class FastWorker(protected val plan: FastPlan, protected val clock: FastScanProfile.Worker?) {
    protected val site = ByteArray(plan.genotyped.size)
    private val x = DoubleArray(plan.n)

    /** The heterozygote indicator under [FastPlan.dominance]. */
    private val d = DoubleArray(if (plan.dominance) plan.n else 0)
    var invariant = 0
        protected set

    /** Markers tested with 1 df under [FastPlan.dominance]: their heterozygote indicator is aliased. */
    var oneDf = 0
        private set

    /** What [orthogonalize] scales the dosage's inner products by: the inverse of its norm. */
    protected var dosageScale = 0.0
        private set

    /** As [dosageScale] for what the dosage leaves of the heterozygote indicator; 0 in a 1-df test, which leaves it out. */
    protected var indicatorScale = 0.0
        private set

    /**
     * Tests the markers this worker takes from [queue], which counts from marker [first] of the table as [hits] does, and
     * leaves the pairs that reach the threshold in [hits].
     */
    fun scan(block: SiteBlock, first: Int, queue: WorkQueue, hits: Array<MarkerHits>, made: MarkerArrays?) {
        clock?.startBand()
        while (true) {
            val markers = queue.take() ?: break
            testMarkers(block, first, markers, queue, hits, made)
            clock?.countMarkers(markers.last - markers.first + 1)
        }
        clock?.endBand()
    }

    /** Tests [markers] of a run that starts at marker [first] of the table, and with [made] makes their records. */
    protected open fun testMarkers(
        block: SiteBlock,
        first: Int,
        markers: IntRange,
        queue: WorkQueue,
        hits: Array<MarkerHits>,
        made: MarkerArrays?,
    ) {
        for (i in markers) {
            queue.ensureActive()
            block.copySiteGenotypes(first + i, site)
            val stats = AlleleStats.of(site)
            hits[i].begin(stats)
            clock?.lap(FastScanPhase.Decode)
            if (plan.dominance) scanDominance(stats, hits[i]) else scanAdditive(stats, hits[i])
            if (made != null) makeRecords(first, i, hits[i], made)
        }
    }

    /** Makes the records of marker [i] of a run that starts at marker [first] of the table, all of them, for [made]. */
    protected fun makeRecords(first: Int, i: Int, hits: MarkerHits, made: MarkerArrays) {
        if (hits.size == 0) return
        val records = arrayOfNulls<AssociationRecord>(hits.size)
        makeRecords(first + i, hits, hits.indices, records, 0)
        made[i] = records
        clock?.countRecords(hits.size)
        clock?.lap(FastScanPhase.Record)
    }

    /** Makes the records of [mine] of the [hits] of [marker], and puts them in [out] from [offset]. */
    private fun makeRecords(
        marker: Int,
        hits: MarkerHits,
        mine: IntRange,
        out: Array<AssociationRecord?>,
        offset: Int,
    ) {
        val shared = MarkerRecords(plan, marker, hits.stats)
        for (i in mine) {
            out[offset + i - mine.first] = shared.record(plan.traits[hits.trait(i)], hits.r2(i), hits.df)
        }
    }

    /** Makes the records of [chunk] this worker takes from [queue], which counts them, and puts each at its place in [out]. */
    fun makeRecords(
        hits: Array<MarkerHits>,
        first: Int,
        chunk: HitChunk,
        queue: WorkQueue,
        out: Array<AssociationRecord?>,
    ) {
        clock?.startBand()
        // A turn's records are put in out together: stored one by one beside the other workers' records, every store
        // would contend for the cache line in which the JVM's parallel collector notes changes to that part of out.
        val made = arrayOfNulls<AssociationRecord>(RECORDS_PER_TURN)
        while (true) {
            val range = queue.take() ?: break
            chunk.forEachMarker(range) { marker, record, mine ->
                makeRecords(first + marker, hits[marker], mine, made, record - range.first)
            }
            made.copyInto(out, range.first, 0, range.last - range.first + 1)
            clock?.countRecords(range.last - range.first + 1)
            clock?.lap(FastScanPhase.Record)
        }
        clock?.endBand()
    }

    /** The genotype of observation [i] at the copied site: [Genotype.UNKNOWN] when it has no genotype row. */
    private fun genotype(i: Int): Byte = plan.blockTaxon[i].let { if (it < 0) Genotype.UNKNOWN else site[it] }

    /**
     * Codes the copied site as FastMultithreadedAssociationPlugin does, `dosage - frequency` and `0` when missing, into
     * the [FastPlan.n] values of [into] from [offset].
     */
    protected fun codeAdditive(stats: AlleleStats, into: DoubleArray, offset: Int) {
        val major = stats.majorAllele
        val frequency = stats.majorAlleleFrequency
        for (i in 0 until plan.n) {
            val genotype = genotype(i)
            var value = 0.0
            if (genotype != Genotype.UNKNOWN) {
                value = -frequency
                if (Genotype.firstAllele(genotype) == major) value += 0.5
                if (Genotype.secondAllele(genotype) == major) value += 0.5
            }
            into[offset + i] = value
        }
    }

    /** FastMultithreadedAssociationPlugin's test of one marker against every trait. */
    private fun scanAdditive(stats: AlleleStats, hits: MarkerHits) {
        codeAdditive(stats, x, 0)
        clock?.lap(FastScanPhase.Code)
        plan.qr.applyQt(x)
        val norm = residualNorm(x, 0)
        clock?.lap(FastScanPhase.Rotate)
        if (norm < INVARIANT_NORM) {
            invariant++
            return
        }
        val scale = 1.0 / norm
        val rank = plan.rank
        val length = plan.n - rank
        val residuals = plan.residuals.data
        for (t in plan.traits.indices) {
            val offset = t * length
            var dot = 0.0
            for (i in 0 until length) dot += x[rank + i] * residuals[offset + i]
            val r = dot * scale
            val r2 = r * r
            if (r2 >= plan.keepR2) hits.add(t, r2)
        }
        clock?.countTests(plan.traits.size)
        clock?.lap(FastScanPhase.Test)
    }

    /**
     * Codes the copied site as EqtlAssociationPlugin does (`additiveDominanceSite`), each column centered: the dosage,
     * with a missing call at the observations' mean dosage, into the [FastPlan.n] values of [dosage] from [dosageOffset],
     * and the heterozygote indicator into those of [indicator] from [indicatorOffset]. With no call at all both are 0.
     */
    protected fun codeDominance(
        stats: AlleleStats,
        dosage: DoubleArray,
        dosageOffset: Int,
        indicator: DoubleArray,
        indicatorOffset: Int,
    ) {
        val major = stats.majorAllele
        val n = plan.n
        var sum = 0.0
        var called = 0
        var heterozygous = 0.0
        for (i in 0 until n) {
            val genotype = genotype(i)
            if (genotype == Genotype.UNKNOWN) {
                dosage[dosageOffset + i] = Double.NaN
                indicator[indicatorOffset + i] = 0.0
                continue
            }
            var value = 0.0
            if (Genotype.firstAllele(genotype) == major) value += 0.5
            if (Genotype.secondAllele(genotype) == major) value += 0.5
            dosage[dosageOffset + i] = value
            sum += value
            called++
            // Genotype.isHeterozygous, as TASSEL 5's: a half call such as A/N has two different allele codes.
            val het = if (Genotype.isHeterozygous(genotype)) 1.0 else 0.0
            indicator[indicatorOffset + i] = het
            heterozygous += het
        }
        // TASSEL 5 replaces each missing dosage with the mean and then centers both columns. With every call missing
        // its mean is NaN, so is every r2, and nothing is reported; here the column is constant, which is not tested.
        val mean = if (called == 0) 0.0 else sum / called
        var centered = 0.0
        for (i in 0 until n) {
            if (dosage[dosageOffset + i].isNaN()) dosage[dosageOffset + i] = mean
            centered += dosage[dosageOffset + i]
        }
        centered /= n
        val indicatorMean = heterozygous / n
        for (i in 0 until n) {
            dosage[dosageOffset + i] -= centered
            indicator[indicatorOffset + i] -= indicatorMean
        }
    }

    /**
     * Makes the two rotated columns of a marker, at the offsets [codeDominance] put them, orthogonal, as
     * EqtlAssociationPlugin does (`solveForR(pos, add, dom)`): takes the dosage's share out of the indicator. Returns the
     * df of the marker's tests and sets [dosageScale] and [indicatorScale]. It is 2; 1 when the indicator has nothing left,
     * which counts as [oneDf]; or 0 when the dosage has nothing left, so the marker is not tested and counts as
     * [invariant].
     */
    protected fun orthogonalize(
        dosage: DoubleArray,
        dosageOffset: Int,
        indicator: DoubleArray,
        indicatorOffset: Int,
    ): Int {
        var xx = 0.0
        var xd = 0.0
        for (i in plan.rank until plan.n) {
            val x = dosage[dosageOffset + i]
            xx += x * x
            xd += x * indicator[indicatorOffset + i]
        }
        val dosageNorm = sqrt(xx)
        if (dosageNorm < INVARIANT_NORM) {
            // TASSEL 5 divides by the additive column's zero norm here and reports nothing for the marker.
            invariant++
            return 0
        }
        val multiple = xd / xx
        var dd = 0.0
        for (i in plan.rank until plan.n) {
            val d = indicator[indicatorOffset + i] - multiple * dosage[dosageOffset + i]
            indicator[indicatorOffset + i] = d
            dd += d * d
        }
        val indicatorNorm = sqrt(dd)
        val df = if (indicatorNorm < INVARIANT_NORM) 1 else 2
        if (df == 1) oneDf++
        dosageScale = 1.0 / dosageNorm
        indicatorScale = if (df == 2) 1.0 / indicatorNorm else 0.0
        return df
    }

    /** EqtlAssociationPlugin's test of one marker, its dosage and heterozygote indicator together, against every trait. */
    private fun scanDominance(stats: AlleleStats, hits: MarkerHits) {
        codeDominance(stats, x, 0, d, 0)
        clock?.lap(FastScanPhase.Code)
        plan.qr.applyQt(x)
        plan.qr.applyQt(d)
        val df = orthogonalize(x, 0, d, 0)
        clock?.lap(FastScanPhase.Rotate)
        if (df == 0) return
        hits.df = df
        val threshold = if (df == 1) plan.keepR2 else plan.keepR2TwoDf
        val additiveScale = dosageScale
        val dominanceScale = indicatorScale
        val rank = plan.rank
        val length = plan.n - rank
        val residuals = plan.residuals.data
        for (t in plan.traits.indices) {
            val offset = t * length
            var additiveDot = 0.0
            var dominanceDot = 0.0
            for (i in 0 until length) {
                val y = residuals[offset + i]
                additiveDot += x[rank + i] * y
                dominanceDot += d[rank + i] * y
            }
            val r1 = additiveDot * additiveScale
            val r2 = if (df == 2) {
                val rd = dominanceDot * dominanceScale
                r1 * r1 + rd * rd
            } else {
                r1 * r1
            }
            if (r2 >= threshold) hits.add(t, r2)
        }
        clock?.countTests(plan.traits.size)
        clock?.lap(FastScanPhase.Test)
    }

    /**
     * The norm of the residual coordinates of the [FastPlan.n] rotated values of [v] from [offset]: those from the base
     * model's rank on.
     */
    protected fun residualNorm(v: DoubleArray, offset: Int): Double {
        var sum = 0.0
        for (i in offset + plan.rank until offset + plan.n) sum += v[i] * v[i]
        return sqrt(sum)
    }
}

/**
 * Markers in a full tile of [TiledWorker]. With 64 threads and 1,000 observations a tile of 8 took 1.5 times as long as
 * one of 32, and 64 was within the noise of 32 (tassel-6#284, `docs/poc/benchmarks.md`).
 */
internal const val TILE_MARKERS = 32

/** Marker columns and traits whose inner products [TiledWorker] adds up in one pass over the observations. */
private const val PASS_COLUMNS = 2
private const val PASS_TRAITS = 4

/**
 * One worker under [FastKernel.Tiled] (tassel-6#284, tassel-6#286). Codes up to [TILE_MARKERS] markers side by side,
 * applies the base model's `Q'` to all of them, and then takes the traits in order, testing every marker of the tile
 * against [PASS_TRAITS] traits before the next ones. A trait's residuals are thus read from memory once per tile, and are
 * in cache for the tile's other markers.
 *
 * [passDots] keeps eight inner products going at once, those of two columns with four traits: two markers' dosages, or
 * under [FastPlan.dominance] the dosage and the heterozygote indicator of one marker tested with 2 df. Markers whose
 * indicator is aliased have one column and go two to a pass, as under the additive model.
 *
 * Each product is a sum of its own that starts at zero and adds in observation order, exactly as [FastWorker] adds it. The
 * coding, `Q'` ([HouseholderQr.applyQt] gives a column the same bits in any company), orthogonalization, norms, and scaling
 * are the reference's too, so `r2` is the reference's bit for bit. No pair can fall on the other side of its threshold, and
 * there are no borderline pairs to settle with the reference path.
 *
 * Works in `8 n` bytes per column of a tile, 256 KB for a full tile of 1,000 observations and twice that under
 * [FastPlan.dominance], and holds no products but the eight in flight. A pair that reaches the threshold goes to its own
 * marker's [MarkerHits].
 *
 * In a tile of one marker every trait is read for that marker alone. An additive one leaves half of each pass unused, so
 * the scan is [FastWorker]'s. Under [FastPlan.dominance] it still goes through the passes, which took half to nine tenths
 * of the reference's time on one worker and about as long on 64 (`docs/poc/benchmarks.md`).
 *
 * @param tileMarkers The most markers a worker takes at a time, and so the size of a full tile.
 */
private class TiledWorker(plan: FastPlan, clock: FastScanProfile.Worker?, tileMarkers: Int) : FastWorker(plan, clock) {
    /**
     * The tile's columns, coded, then rotated in place: the dosage of each marker, and under [FastPlan.dominance] then the
     * heterozygote indicator of each, so that marker `c` of `count` has columns `c` and `count + c`.
     *
     * It is made with the worker. Made for the worker's first tile instead, it saved 10 ms of a scan on 64 workers, but
     * with 2,000 traits under [FastPlan.dominance] the scan took a fifth longer (`docs/poc/benchmarks.md`).
     */
    private val tile = DenseMatrix(plan.n, if (plan.dominance) 2 * tileMarkers else tileMarkers)

    /** The markers of the tile to test on their dosage alone, those with variation left once the base model is projected out. */
    private val single = IntArray(tileMarkers)

    /** The markers of the tile to test on both columns, with 2 df. */
    private val joint = IntArray(if (plan.dominance) tileMarkers else 0)

    /** What each column of [tile] scales its products by: the inverse of its norm. */
    private val scales = DoubleArray(tile.columns)

    /** The products of one pass: the first column's with each trait, then the second's. */
    private val dots = DoubleArray(PASS_COLUMNS * PASS_TRAITS)

    override fun testMarkers(
        block: SiteBlock,
        first: Int,
        markers: IntRange,
        queue: WorkQueue,
        hits: Array<MarkerHits>,
        made: MarkerArrays?,
    ) {
        val count = markers.last - markers.first + 1
        if (count == 1 && !plan.dominance) return super.testMarkers(block, first, markers, queue, hits, made)
        val n = plan.n
        for (c in 0 until count) {
            block.copySiteGenotypes(first + markers.first + c, site)
            val stats = AlleleStats.of(site)
            hits[markers.first + c].begin(stats)
            clock?.lap(FastScanPhase.Decode)
            if (plan.dominance) {
                codeDominance(stats, tile.data, c * n, tile.data, (count + c) * n)
            } else {
                codeAdditive(stats, tile.data, c * n)
            }
            clock?.lap(FastScanPhase.Code)
        }
        testTile(markers.first, count, queue, hits)
        if (made == null) return
        for (i in markers) {
            queue.ensureActive()
            makeRecords(first, i, hits[i], made)
        }
    }

    /** Tests the [count] coded markers of the tile, the first of them [firstHits] of [hits], against every trait. */
    private fun testTile(firstHits: Int, count: Int, queue: WorkQueue, hits: Array<MarkerHits>) {
        plan.qr.applyQt(tile, if (plan.dominance) 2 * count else count)
        var singles = 0
        var joints = 0
        for (c in 0 until count) {
            when (if (plan.dominance) splitDominance(c, count) else splitAdditive(c)) {
                1 -> single[singles++] = c
                2 -> {
                    joint[joints++] = c
                    hits[firstHits + c].df = 2
                }
            }
        }
        clock?.lap(FastScanPhase.Rotate)
        val traits = plan.traits.size
        for (t in 0 until traits step PASS_TRAITS) {
            queue.ensureActive()
            val width = minOf(PASS_TRAITS, traits - t)
            for (m in 0 until joints) {
                val c = joint[m]
                passDots(c, count + c, t, width)
                for (j in 0 until width) {
                    val rx = dots[j] * scales[c]
                    val rd = dots[PASS_TRAITS + j] * scales[count + c]
                    val r2 = rx * rx + rd * rd
                    if (r2 >= plan.keepR2TwoDf) hits[firstHits + c].add(t + j, r2)
                }
            }
            for (m in 0 until singles step PASS_COLUMNS) {
                val pair = minOf(PASS_COLUMNS, singles - m)
                passDots(single[m], single[m + pair - 1], t, width)
                for (k in 0 until pair) {
                    val c = single[m + k]
                    for (j in 0 until width) {
                        val r = dots[k * PASS_TRAITS + j] * scales[c]
                        val r2 = r * r
                        if (r2 >= plan.keepR2) hits[firstHits + c].add(t + j, r2)
                    }
                }
            }
        }
        clock?.countTests((singles + joints) * traits)
        clock?.lap(FastScanPhase.Test)
    }

    /** The df of the tests of the rotated marker [c], 0 when its dosage has nothing left, and its [scales]. */
    private fun splitAdditive(c: Int): Int {
        val norm = residualNorm(tile.data, c * plan.n)
        if (norm < INVARIANT_NORM) {
            invariant++
            return 0
        }
        scales[c] = 1.0 / norm
        return 1
    }

    /** As [splitAdditive] for the two columns of marker [c] of [count], which it makes orthogonal ([orthogonalize]). */
    private fun splitDominance(c: Int, count: Int): Int {
        val df = orthogonalize(tile.data, c * plan.n, tile.data, (count + c) * plan.n)
        if (df > 0) {
            scales[c] = dosageScale
            scales[count + c] = indicatorScale
        }
        return df
    }

    /**
     * Fills [dots] with the inner products of the residual coordinates of columns [c0] and [c1] of [tile] with those of
     * the [width] traits from [trait]. A pass cut short by the last column or trait repeats it, and the caller leaves
     * the repeats alone.
     */
    private fun passDots(c0: Int, c1: Int, trait: Int, width: Int) {
        val length = plan.n - plan.rank
        val x = tile.data
        val y = plan.residuals.data
        val x0 = c0 * plan.n + plan.rank
        val x1 = c1 * plan.n + plan.rank
        val y0 = trait * length
        val y1 = (trait + minOf(1, width - 1)) * length
        val y2 = (trait + minOf(2, width - 1)) * length
        val y3 = (trait + width - 1) * length
        var s00 = 0.0
        var s01 = 0.0
        var s02 = 0.0
        var s03 = 0.0
        var s10 = 0.0
        var s11 = 0.0
        var s12 = 0.0
        var s13 = 0.0
        for (i in 0 until length) {
            val a = x[x0 + i]
            val b = x[x1 + i]
            val v0 = y[y0 + i]
            val v1 = y[y1 + i]
            val v2 = y[y2 + i]
            val v3 = y[y3 + i]
            s00 += a * v0
            s01 += a * v1
            s02 += a * v2
            s03 += a * v3
            s10 += b * v0
            s11 += b * v1
            s12 += b * v2
            s13 += b * v3
        }
        dots[0] = s00
        dots[1] = s01
        dots[2] = s02
        dots[3] = s03
        dots[4] = s10
        dots[5] = s11
        dots[6] = s12
        dots[7] = s13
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

    /**
     * The record of [trait]'s test of [df] df, from the `r2` a kernel [computed], with TASSEL 5's
     * `F = r2 / (1 - r2) * errorDf / df`. An `r2` that reaches [FastPlan.exactR2] is 1, so `F` is infinite and `p` is 0.
     * Every kernel's records come from here, so none can treat an exact fit differently.
     */
    fun record(trait: String, computed: Double, df: Int): AssociationRecord {
        val r2 = if (computed >= plan.exactR2) 1.0 else computed
        val errorDf = plan.errorDf + 1 - df
        val test = Fstat.of(r2 / (1.0 - r2) * errorDf / df, df, errorDf)
        return AssociationRecord(
            trait = trait,
            markerIndex = marker,
            marker = site.name,
            chromosome = site.chromosome.name,
            position = site.position,
            test = if (plan.dominance) AssociationTestKind.AdditiveDominance else AssociationTestKind.Additive,
            encoding = if (plan.dominance) MarkerEncoding.additiveDominance else MarkerEncoding.additive,
            effectAllele = majorAllele,
            comparisonAllele = comparison,
            observations = plan.n,
            taxa = plan.taxa,
            alleleCount = majorCount,
            alleleFrequency = frequency,
            minorAlleleCount = otherCount,
            statistic = test.f,
            numeratorDf = df.toDouble(),
            denominatorDf = errorDf.toDouble(),
            p = test.p,
            log10P = test.log10P,
            rSquared = r2,
        )
    }
}
