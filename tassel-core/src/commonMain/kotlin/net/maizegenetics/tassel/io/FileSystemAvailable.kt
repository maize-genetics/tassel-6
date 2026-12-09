package net.maizegenetics.tassel.io

/**
 * Whether kotlinx-io's `SystemFileSystem` can write files here (ADR-0017): on the JVM, on Native, and on wasmJs under
 * Node. A web browser has no file system, so an operation that writes files of its own refuses there before it starts.
 */
internal expect fun systemFileSystemAvailable(): Boolean
