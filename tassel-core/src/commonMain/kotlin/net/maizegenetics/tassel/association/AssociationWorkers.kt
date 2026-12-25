package net.maizegenetics.tassel.association

import kotlinx.coroutines.CoroutineDispatcher

/**
 * How many workers association kernels split markers across. One on wasmJs, where the dispatcher is a single thread;
 * the processor count on the JVM and on Native.
 *
 * A sibling of `kinshipWorkerCount` (ADR-0020): `association` does not call into `distance`. Results do not depend on
 * this count (ADR-0025): each marker is fitted by one worker from inputs no other marker changes, and results are put
 * back in table order. `glm` and `mlm` do not expose it; `fast-association` takes TASSEL 5's `maxThreads`, which can
 * only lower it.
 */
internal expect fun associationWorkerCount(): Int

/**
 * Markers per site block for a scan whose markers each cost [workPerMarker] units of work, a unit being what
 * [glmWorkPerMarker] counts. A site block is one progress report, and so one turn of the event loop where the reporter
 * yields (ADR-0019).
 *
 * [MarkerSource.DEFAULT_MARKER_BLOCK_SIZE] on the JVM and on Native, whose engines run the scan off the UI thread. On
 * wasmJs the scan shares the browser's only thread with the page, so a block holds about [WASM_BLOCK_WORK] units and
 * is a few tens of milliseconds there, whatever the number of taxa and traits (tassel-6#242). Results do not depend on
 * the block size (ADR-0025). `glm`, `mlm`, and `fast-association` use it ([glmWorkPerMarker], [mlmWorkPerMarker],
 * [fastWorkPerMarker]).
 */
internal expect fun associationBlockSize(workPerMarker: Long): Int

/**
 * Where a [ReportWriter] writes a run's streamed reports while the scan goes on (tassel-6#280), or null where reports are
 * only written on the scan's coroutine. On the JVM, one thread at a time of the I/O pool, whose threads are apart from
 * the scan's workers on `Dispatchers.Default`; null on wasmJs, which has one thread, and on Native, whose overlap is out
 * of scope for now.
 */
internal expect fun reportWriterDispatcher(): CoroutineDispatcher?

/**
 * The most bytes the workers of a scan may take together for buffers that only make it faster ([chooseFastKernel],
 * tassel-6#287). It is an eighth ([SCRATCH_SHARE]) of what the process can have: the maximum heap on the JVM, and the
 * machine's memory on Native. That is a limit, not what is free now, so the same command decides the same way each time.
 * wasmJs has no limit to ask for, and gets 64 MB.
 */
internal expect fun associationScratchBytes(): Long

/**
 * The fewest columns times traits for which `fast-association` scans faster in tiles on one worker ([fewestTiledTraits],
 * tassel-6#287): 1 on the JVM and on Native, where tiles are level or faster with a single trait. 16 on wasmJs. On Node,
 * with 281 taxa, tiles took 1.2 to 1.6 times as long with one to three traits, and 1.2 times with ten under the additive
 * model; with 30 traits they were faster under both models, and with 1,000 taxa from about three on.
 */
internal expect fun fewestTiledColumns(): Int
