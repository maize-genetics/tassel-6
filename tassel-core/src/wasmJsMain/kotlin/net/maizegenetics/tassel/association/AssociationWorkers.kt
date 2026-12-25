package net.maizegenetics.tassel.association

import kotlinx.coroutines.CoroutineDispatcher

/** The browser and Node have one wasm thread. Dispatchers.Default does not add cores here. */
internal actual fun associationWorkerCount(): Int = 1

/** A block is a slice of the page's only thread, so its size follows the work per marker (tassel-6#242). */
internal actual fun associationBlockSize(workPerMarker: Long): Int = singleThreadBlockSize(workPerMarker)

/** One thread, so reports are written on the scan's coroutine (tassel-6#280). */
internal actual fun reportWriterDispatcher(): CoroutineDispatcher? = null

internal actual fun associationScratchBytes(): Long = 64L * 1024 * 1024

internal actual fun fewestTiledColumns(): Int = 16
