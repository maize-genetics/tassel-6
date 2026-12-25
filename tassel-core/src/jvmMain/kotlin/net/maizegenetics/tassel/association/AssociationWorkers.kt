package net.maizegenetics.tassel.association

import kotlinx.coroutines.CoroutineDispatcher
import kotlinx.coroutines.Dispatchers

internal actual fun associationWorkerCount(): Int = Runtime.getRuntime().availableProcessors().coerceAtLeast(1)

internal actual fun associationBlockSize(workPerMarker: Long): Int = MarkerSource.DEFAULT_MARKER_BLOCK_SIZE

/**
 * A view of the I/O pool one thread wide: file writes block, and the pool's threads are apart from the workers' on
 * `Dispatchers.Default`, so the writer never waits for a worker's thread. It still shares the machine's cores with them.
 */
internal actual fun reportWriterDispatcher(): CoroutineDispatcher? = Dispatchers.IO.limitedParallelism(1)

internal actual fun associationScratchBytes(): Long = Runtime.getRuntime().maxMemory() / SCRATCH_SHARE

internal actual fun fewestTiledColumns(): Int = 1
