package net.maizegenetics.tassel.association

import kotlinx.cinterop.ExperimentalForeignApi
import platform.posix._SC_NPROCESSORS_ONLN
import platform.posix.sysconf

@OptIn(ExperimentalForeignApi::class)
internal actual fun associationWorkerCount(): Int {
    val processors = sysconf(_SC_NPROCESSORS_ONLN)
    return if (processors > 0) processors.toInt() else 1
}

internal actual fun associationBlockSize(cellsPerMarker: Long): Int = MarkerSource.DEFAULT_MARKER_BLOCK_SIZE
