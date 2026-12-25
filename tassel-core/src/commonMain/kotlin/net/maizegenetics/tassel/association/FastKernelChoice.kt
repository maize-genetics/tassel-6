package net.maizegenetics.tassel.association

/**
 * The kernel of a [fastAssociation] scan that names none (tassel-6#287). Every kernel gives the same records, so this
 * decides only time and memory. It depends on nothing but its arguments, so the same scan with the same workers and
 * memory limit always runs the same way.
 *
 * [FastKernel.Tiled] is the faster one unless many workers share few traits, or its tiles do not fit in [scratchBytes]:
 *
 * - **Few traits for the workers.** One thread makes every worker's tile before the scan starts, so tiles cost time in
 *   proportion to the workers, and what they save is divided among the workers. They pay from [fewestTiledTraits] on,
 *   which on wasmJs is more than one trait even for its one worker.
 * - **No room.** [fastTileBytes] for each of [workers] is more than [scratchBytes]. The scan then needs no more memory
 *   than [FastKernel.Reference] always did.
 *
 * @param traits The traits tested: those with variation left once the base model is fitted.
 * @param tileMarkers The markers of the largest tile: [TILE_MARKERS], or fewer in a short scan.
 */
internal fun chooseFastKernel(
    traits: Int,
    observations: Int,
    workers: Int,
    tileMarkers: Int = TILE_MARKERS,
    encoding: MarkerEncoding = MarkerEncoding.additive,
    scratchBytes: Long = associationScratchBytes(),
): FastKernel = when {
    fastTileBytes(observations, tileMarkers, encoding) > scratchBytes / workers -> FastKernel.Reference
    traits < fewestTiledTraits(workers, encoding) -> FastKernel.Reference
    else -> FastKernel.Tiled
}

/**
 * The fewest traits for which [workers] workers scan faster in tiles: `workers^2 x columns / 400`, where `columns` is what
 * a marker takes of a tile ([tileColumns]), or what one worker needs on this target, [oneWorker]` / columns`, if that is
 * more; rounded up. On the JVM that is 1 trait up to 20 workers, 3 at 32, and 11 at 64, and under
 * [MarkerEncoding.additiveDominance] 1 up to 14 workers, 6 at 32, and 21 at 64.
 *
 * Fitted on the JVM on 1,000 taxa and 16,384 or 100,000 markers, one to 100 traits, and 1 to 64 workers: up to 16 workers
 * tiles were faster with any number of traits, and on 64 they were level with the reference somewhere from 10 to 30
 * traits, or from 30 to 100 with dominance. The wrong side of this line costs a few milliseconds
 * (`docs/poc/benchmarks.md`, #287).
 */
internal fun fewestTiledTraits(workers: Int, encoding: MarkerEncoding, oneWorker: Int = fewestTiledColumns()): Long {
    val columns = tileColumns(encoding).toLong()
    val forWorkers = (workers.toLong() * workers * columns + SQUARED_WORKERS_PER_TRAIT - 1) / SQUARED_WORKERS_PER_TRAIT
    return maxOf(forWorkers, (oneWorker + columns - 1) / columns)
}

/** The `400` of [fewestTiledTraits]. */
private const val SQUARED_WORKERS_PER_TRAIT = 400L

/** The columns a marker takes of a tile: its dosage, and under the dominance model its heterozygote indicator. */
private fun tileColumns(encoding: MarkerEncoding): Int = if (encoding == MarkerEncoding.additiveDominance) 2 else 1

/** The share of memory [associationScratchBytes] is, as a divisor. */
internal const val SCRATCH_SHARE = 8

/** The bytes of one worker's tile under [FastKernel.Tiled]: a `Double` for each observation of each column. */
internal fun fastTileBytes(observations: Int, tileMarkers: Int, encoding: MarkerEncoding): Long =
    Double.SIZE_BYTES.toLong() * tileColumns(encoding) * tileMarkers * observations

/**
 * What one marker costs [fastAssociation] on one worker, in [glmWorkPerMarker]'s units (tassel-6#287), for
 * [associationBlockSize]: [FAST_MARKER_WORK], and for each column of the marker ([tileColumns]) and each of the
 * [observations], coding and rotating it, which cost as much as [FAST_PREPARATION_TRAITS] traits, and testing it against
 * [traits], [FAST_MULTIPLY_ADDS_PER_UNIT] traits to a unit.
 *
 * Fitted to wasm on Node, each scan with the kernel [chooseFastKernel] picks: 48 to 5,000 taxa and 1 to 2,000 traits under
 * both marker models, 10 to 2,300 microseconds a marker, against `glm` on the same machine. It is within a quarter of
 * what was measured, except at 5,000 taxa, where it is 1.3 to 1.6 times that and blocks are shorter than they need be. With
 * the default block of 4,096 markers, 2,000 traits would hold a browser's page for seconds.
 */
internal fun fastWorkPerMarker(observations: Int, traits: Int, encoding: MarkerEncoding): Long = FAST_MARKER_WORK +
    tileColumns(encoding).toLong() * observations * (FAST_PREPARATION_TRAITS + traits) / FAST_MULTIPLY_ADDS_PER_UNIT

/** [fastWorkPerMarker]'s fixed work of a marker: its allele counts and its records. */
internal const val FAST_MARKER_WORK: Long = 60L

/** The traits whose tests cost [fastWorkPerMarker] as much as preparing the marker does. */
internal const val FAST_PREPARATION_TRAITS: Long = 60L

/** The multiply-adds of a marker's tests that make one unit of [fastWorkPerMarker]. */
internal const val FAST_MULTIPLY_ADDS_PER_UNIT: Long = 80L
