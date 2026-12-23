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
 * the block size (ADR-0025). `glm` and `mlm` use it ([glmWorkPerMarker], [mlmWorkPerMarker]); `fast-association`
 * keeps the default.
 */
internal expect fun associationBlockSize(workPerMarker: Long): Int

/**
 * Where a [ReportWriter] writes a run's streamed reports while the scan goes on (tassel-6#280), or null where reports are
 * only written on the scan's coroutine. On the JVM, one thread at a time of the I/O pool, whose threads are apart from
 * the scan's workers on `Dispatchers.Default`; null on wasmJs, which has one thread, and on Native, whose overlap is out
 * of scope for now.
 */
internal expect fun reportWriterDispatcher(): CoroutineDispatcher?
