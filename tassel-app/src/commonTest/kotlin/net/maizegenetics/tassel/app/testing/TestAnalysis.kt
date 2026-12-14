package net.maizegenetics.tassel.app.testing

import kotlinx.io.Buffer
import kotlinx.io.Sink
import kotlinx.io.readByteArray
import kotlinx.io.readString
import net.maizegenetics.tassel.app.analysis.AnalysisEngine
import net.maizegenetics.tassel.app.analysis.LocalAnalysisEngine
import net.maizegenetics.tassel.app.export.ResultFiles
import net.maizegenetics.tassel.engine.DataHandle
import net.maizegenetics.tassel.engine.LocalEngine
import net.maizegenetics.tassel.engine.RunRequest
import net.maizegenetics.tassel.ops.OperationRegistry
import net.maizegenetics.tassel.ops.ProgressReporter
import net.maizegenetics.tassel.ops.TasselOperations
import kotlin.coroutines.EmptyCoroutineContext

/** Fixtures for the analysis half of the app. Nothing here reads a file or needs a UI toolkit. */

/**
 * An [AnalysisEngine] over a real [LocalEngine], so the tests exercise the engine contract the app relies on
 * (text parameters, progress reports that double as cancellation checks) rather than a stand-in for it.
 *
 * [EmptyCoroutineContext] keeps the operation on the test dispatcher, which is what makes a run deterministic.
 */
fun testEngine(registry: OperationRegistry = TasselOperations.registry): AnalysisEngine =
    LocalAnalysisEngine(LocalEngine(registry, EmptyCoroutineContext))

/**
 * An [AnalysisEngine] that records which handles were issued and released, over a real engine that does the storing
 * and releasing.
 */
class ReleaseRecordingEngine(private val delegate: AnalysisEngine = testEngine()) : AnalysisEngine by delegate {
    /** Handles the app asked the engine to free, in order. */
    val released: MutableList<DataHandle> = mutableListOf()

    /** Handles the engine issued, for data put or a result run, and not yet released: what it still holds. */
    val held: MutableSet<DataHandle> = linkedSetOf()

    override suspend fun put(data: Any): DataHandle = delegate.put(data).also { held += it }

    override suspend fun run(request: RunRequest, progress: ProgressReporter): DataHandle =
        delegate.run(request, progress).also { held += it }

    override suspend fun release(handle: DataHandle) {
        released += handle
        held -= handle
        delegate.release(handle)
    }
}

/** A [ResultFiles] that keeps what was written instead of saving it, and can pretend the user cancelled. */
class RecordingResultFiles(private val accept: Boolean = true) : ResultFiles {
    /** File names the app asked to save, in order. */
    val names: MutableList<String> = mutableListOf()

    /** Bytes written under each of [names], with no text decoding. */
    val bytes: MutableList<ByteArray> = mutableListOf()

    /** [bytes] decoded as UTF-8. Text exports are ASCII, so this is the file those writers produced. */
    val contents: List<String>
        get() = bytes.map { it.decodeToString() }

    override suspend fun save(fileName: String, write: suspend (Sink) -> Unit): Boolean {
        names += fileName
        val buffer = Buffer()
        write(buffer)
        bytes += buffer.readByteArray()
        return accept
    }
}

/** The text a writer puts in a sink, which is how a test compares an export against the core's own writer. */
fun written(write: (Sink) -> Unit): String = Buffer().also(write).readString()
