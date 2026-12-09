@file:OptIn(ExperimentalWasmJsInterop::class)

package net.maizegenetics.tassel.io

import kotlin.js.ExperimentalWasmJsInterop

/** Node, where kotlinx-io loads `node:fs`; it does so on the same test, and a browser has no file system. */
internal actual fun systemFileSystemAvailable(): Boolean = isNode()

private fun isNode(): Boolean =
    js("typeof process !== 'undefined' && process.release != null && process.release.name === 'node'")
