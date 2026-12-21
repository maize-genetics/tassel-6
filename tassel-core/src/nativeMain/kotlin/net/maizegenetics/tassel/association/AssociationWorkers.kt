package net.maizegenetics.tassel.association

import kotlinx.cinterop.ExperimentalForeignApi
import kotlinx.coroutines.CoroutineDispatcher
import platform.posix._SC_NPROCESSORS_ONLN
import platform.posix.sysconf

@OptIn(ExperimentalForeignApi::class)
internal actual fun associationWorkerCount(): Int {
    val processors = sysconf(_SC_NPROCESSORS_ONLN)
    return if (processors > 0) processors.toInt() else 1
}

internal actual fun associationBlockSize(workPerMarker: Long): Int = MarkerSource.DEFAULT_MARKER_BLOCK_SIZE

/** Overlapped report writing on Native is out of scope for now (tassel-6#280): reports are written synchronously. */
internal actual fun reportWriterDispatcher(): CoroutineDispatcher? = null
