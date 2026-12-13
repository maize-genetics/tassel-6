package net.maizegenetics.tassel.association

internal actual fun associationWorkerCount(): Int = Runtime.getRuntime().availableProcessors().coerceAtLeast(1)

internal actual fun associationBlockSize(cellsPerMarker: Long): Int = MarkerSource.DEFAULT_MARKER_BLOCK_SIZE
