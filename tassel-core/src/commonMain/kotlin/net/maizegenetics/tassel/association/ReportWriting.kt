package net.maizegenetics.tassel.association

import kotlinx.coroutines.CancellationException
import kotlinx.coroutines.CoroutineDispatcher
import kotlinx.coroutines.CoroutineScope
import kotlinx.coroutines.Deferred
import kotlinx.coroutines.async
import kotlinx.coroutines.channels.Channel
import kotlinx.coroutines.currentCoroutineContext
import kotlinx.coroutines.withContext
import kotlin.coroutines.AbstractCoroutineContextElement
import kotlin.coroutines.CoroutineContext

/**
 * How a run writes its streamed reports (tassel-6#280): on the scan's own coroutine, between site blocks
 * ([synchronous]), or on a report writer of its own while the scan computes the next block ([overlapped],
 * [ReportWriter]). The reports hold the same bytes either way.
 *
 * A caller chooses by putting one in the coroutine context of the run, as `tassel --report-writer` does:
 * `withContext(ReportWriting.synchronous) { engine.run(request) }` reaches the operation through the engine's context,
 * so no contract carries it, as [AssociationProfile] does. Without one, each analysis takes its default
 * ([StreamingAnalysis.overlapsByDefault]).
 */
class ReportWriting private constructor(
    internal val overlapped: Boolean,
    internal val dispatcher: CoroutineDispatcher?,
) : AbstractCoroutineContextElement(ReportWriting) {
    /** The key of a [ReportWriting] in a coroutine context, and the choices. */
    companion object Key : CoroutineContext.Key<ReportWriting> {
        /** Rows go to the files on the scan's coroutine, which waits for them before it scans the next site block. */
        val synchronous: ReportWriting = ReportWriting(overlapped = false, dispatcher = null)

        /**
         * Rows go to the files on a report writer while the scan goes on, on [dispatcher], or on the platform's report
         * writer dispatcher when it is null. Where the platform has none (wasmJs and Native), and no [dispatcher] is
         * given, the reports are written synchronously.
         */
        fun overlapped(dispatcher: CoroutineDispatcher? = null): ReportWriting =
            ReportWriting(overlapped = true, dispatcher = dispatcher)
    }

    override fun toString(): String = if (overlapped) "ReportWriting.overlapped" else "ReportWriting.synchronous"
}

/**
 * The analyses that stream reports, and whether each overlaps its writing with its scan by default where the platform
 * can (tassel-6#280). Overlap is on only where it was repeatably faster on equal CPU budgets, measured end to end; see
 * `docs/poc/benchmarks.md`, "Overlapped report writing (#280)". On `medium` (1,000 x 100,000 x 3, `maxP` 1) with every
 * core given to the workers, every overlapped GLM run beat every synchronous one, by 0.54 s of 2.94 s for TASSEL 5's
 * reports and 0.80 s of 4.20 s for the modern ones with BH. Overlapped MLM runs were faster in 12 of 13 paired rounds
 * for TASSEL 5's reports, by 0.43 s of 20.7 s, and in every round for the modern ones, by 0.82 s of 22.7 s.
 * FastAssociation's writer takes about 0.1 s of a 1.2 s run, and its overlapped runs were faster in 10 of 13 rounds,
 * within the runs' spread, so it keeps the simpler path.
 */
internal enum class StreamingAnalysis(val overlapsByDefault: Boolean) {
    Glm(overlapsByDefault = true),
    Mlm(overlapsByDefault = true),
    FastAssociation(overlapsByDefault = false),
}

/**
 * The report writer of a run of [analysis] that streams reports, from the [ReportWriting] of the run's context, or else
 * [analysis]'s default; null when the reports are written on the scan's coroutine. Every report goes to the files the
 * same way either way.
 */
internal suspend fun reportWriter(analysis: StreamingAnalysis): ReportWriter? {
    val context = currentCoroutineContext()
    val writing = context[ReportWriting]
    if (!(writing?.overlapped ?: analysis.overlapsByDefault)) return null
    val dispatcher = writing?.dispatcher ?: reportWriterDispatcher() ?: return null
    return ReportWriter(dispatcher, context[AssociationProfile])
}

/**
 * Writes a run's [ReportStream] on a coroutine of its own (tassel-6#280), on [dispatcher], so the scan computes the next
 * site block while the report writer formats and writes the last one. The run's [AssociationCollector] hands it each
 * chunk after the `maxP` filter, in sequence order, through [accept]; [start] starts it, and [finish] waits for it to
 * write every chunk and then finishes the stream. The reports hold the same bytes as the synchronous path's.
 *
 * **Ownership.** A chunk handed to [accept] belongs to the writer from then on: nothing upstream changes it or its
 * lists, which every scan builds anew for each chunk. The stream is touched by one coroutine at a time: the writer while
 * the scan runs, and [finish] (on [dispatcher]) or [ReportStream.discard] only once the writer has stopped.
 *
 * **Memory.** The hand-off is a rendezvous: [accept] suspends until the writer takes the chunk, and the writer takes it
 * only once it has written the one before. So at most two chunks are past the `maxP` filter at once: the one being
 * written and the one being handed over, during which the scan builds no other. That is one chunk more than the
 * synchronous path holds. For FastAssociation each chunk stays within its limit, `max(chunkRecords, workers x traits)`
 * records ([FastAssociationOptions.chunkRecords]), so at most twice that is in flight, beside the hits of the run
 * they come from ([fastRunLength]); for GLM and MLM, two site
 * blocks' records and effects. A record takes about 300 bytes of its own on the JVM, and shares its strings. The
 * writer's buffers are the stream's ([ReportBuffers]), the same on both paths, and what multiple testing keeps for
 * exact BH and lambda GC is apart from both ([MultipleTestingSink]).
 *
 * **Failure.** The writer runs as a child of the scope [start] is given, which [AssociationCollector.collect] makes
 * around the scan and [finish]. If the scan fails or is cancelled, even while it waits in [accept], the writer is
 * cancelled at its next chunk; if the writer fails, the scan is cancelled at its next suspension and the run fails with
 * the writer's error. Either way the scope ends only once the writer has stopped, and then the run deletes what the
 * stream wrote ([ReportStream.discard]).
 *
 * **Profile.** [AssociationProfile] is not thread safe, so with one in the run the stream is opened with
 * [streamProfile], which only the writer and then [finish] use. The run's own profile counts the time the run waits for
 * the writer as [AssociationStage.Wait], and [finish] adds the writer's profile to it ([AssociationProfile.absorb]).
 */
internal class ReportWriter(private val dispatcher: CoroutineDispatcher, private val runProfile: AssociationProfile?) :
    AssociationSink {
    /** The profile the stream is opened with: the writer's own, when the run has one. */
    val streamProfile: AssociationProfile? = runProfile?.let { AssociationProfile() }

    private val chunks = Channel<AssociationChunk>(Channel.RENDEZVOUS)
    private var writing: Deferred<Unit>? = null

    /** Starts writing each chunk [accept] is given to [stream], as a child of [scope], on [dispatcher]. */
    fun start(scope: CoroutineScope, stream: ReportStream) {
        check(writing == null) { "The report writer has already started" }
        writing = scope.async(dispatcher) {
            try {
                for (chunk in chunks) stream.accept(chunk)
            } catch (e: Throwable) {
                chunks.cancel(CancellationException("The report writer stopped", e))
                throw e
            }
        }
    }

    /** Hands [chunk] to the writer, and suspends until the writer has taken it, as [AssociationStage.Wait]. */
    override suspend fun accept(chunk: AssociationChunk) {
        checkNotNull(writing) { "The report writer has not started" }
        runProfile.stage(AssociationStage.Wait) { chunks.send(chunk) }
    }

    /** Tells the writer no more chunks are coming: it writes those it has been given and stops. */
    fun close() {
        chunks.close()
    }

    /**
     * Waits for the writer to write every chunk, and throws its error if it failed; then runs [block], the stream's
     * finish, on [dispatcher], and adds the writer's profile to the run's. The wait and [block] are
     * [AssociationStage.Wait] of the run's profile.
     */
    suspend fun <T> finish(block: () -> T): T {
        val writer = checkNotNull(writing) { "The report writer has not started" }
        close()
        val result = runProfile.stage(AssociationStage.Wait) {
            writer.await()
            withContext(dispatcher) { block() }
        }
        streamProfile?.let { runProfile?.absorb(it) }
        return result
    }
}
