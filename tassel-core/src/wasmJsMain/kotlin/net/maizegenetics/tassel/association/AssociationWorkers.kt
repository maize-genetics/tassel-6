package net.maizegenetics.tassel.association

/** The browser and Node have one wasm thread. Dispatchers.Default does not add cores here. */
internal actual fun associationWorkerCount(): Int = 1

/** A block is a slice of the page's only thread, so its size follows the work per marker (tassel-6#242). */
internal actual fun associationBlockSize(cellsPerMarker: Long): Int = singleThreadBlockSize(cellsPerMarker)
