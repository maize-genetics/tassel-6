package net.maizegenetics.tassel.association

import kotlinx.coroutines.coroutineScope
import kotlinx.coroutines.sync.Mutex
import kotlinx.coroutines.sync.withLock
import net.maizegenetics.tassel.stats.PValueCorrection

/**
 * The results of one unit of work, normally one site block for one trait. [sequence] numbers the chunks of a scan from
 * 0 in the order the report must list them; producers may finish in any order.
 *
 * Within a chunk, the records of one (trait, marker) are adjacent, omnibus test first. An MLM scan sends each trait's
 * [mixedModel] in a chunk of its own, with no records, before the trait's markers, so a [ReportStream] can write what
 * TASSEL 5 writes from the null model where TASSEL 5 writes it; a sink that wraps another passes it on.
 */
internal class AssociationChunk(
    val sequence: Int,
    val records: List<AssociationRecord>,
    val effects: List<AssociationEffect> = emptyList(),
    val mixedModel: MixedModelSummary? = null,
)

/** Where kernels send results (ADR-0027). Sinks that wrap another sink pass chunks on in the order they get them. */
internal interface AssociationSink {
    suspend fun accept(chunk: AssociationChunk)
}

/**
 * Makes concurrent producers deterministic: chunks may arrive in any order from any number of coroutines, and
 * [downstream] sees them in sequence order, one at a time, so it need not be thread safe. Only chunks that arrive early
 * are buffered.
 */
internal class OrderedAssociationSink(private val downstream: AssociationSink) : AssociationSink {
    private val lock = Mutex()
    private val waiting = HashMap<Int, AssociationChunk>()
    private var next = 0

    override suspend fun accept(chunk: AssociationChunk) {
        lock.withLock {
            require(chunk.sequence >= next && chunk.sequence !in waiting) {
                "Chunk ${chunk.sequence} was already accepted"
            }
            waiting[chunk.sequence] = chunk
            while (true) {
                val ready = waiting.remove(next) ?: break
                next++
                downstream.accept(ready)
            }
        }
    }

    /** Fails if a chunk is missing, which means a producer stopped before it delivered. */
    suspend fun finish() {
        lock.withLock {
            check(waiting.isEmpty()) {
                "Chunk $next never arrived; ${waiting.size} later chunks are waiting"
            }
        }
    }
}

/** Which TASSEL 5 analysis's `maxP` rule applies. */
internal enum class MaxPRule {
    /** GLM keeps a row iff `maxP == 1.0 || p <= maxP`, so rows with no p are dropped when filtering. */
    Glm,

    /** MLM drops a row iff `p > maxP`, so rows with no p are kept. */
    Mlm,
    ;

    fun keeps(p: Double, maxP: Double): Boolean = when (this) {
        Glm -> maxP == 1.0 || p <= maxP
        Mlm -> !(p > maxP)
    }
}

/**
 * Keeps the (trait, marker) groups whose omnibus (first) record passes [rule]; the effects of a dropped group go with
 * it. A filter that keeps everything passes chunks through untouched.
 */
internal class MaxPSink(
    private val maxP: Double,
    private val rule: MaxPRule,
    private val downstream: AssociationSink,
) : AssociationSink {
    init {
        require(maxP in 0.0..1.0) { "maxP must be between 0 and 1: $maxP" }
    }

    private val passesAll = maxP == 1.0

    override suspend fun accept(chunk: AssociationChunk) {
        if (passesAll) return downstream.accept(chunk)
        val kept = ArrayList<AssociationRecord>(chunk.records.size)
        val dropped = HashSet<Pair<String, Int>>()
        var groupTrait: String? = null
        var groupMarker = -1
        var groupKept = true
        for (record in chunk.records) {
            if (record.trait != groupTrait || record.markerIndex != groupMarker) {
                groupTrait = record.trait
                groupMarker = record.markerIndex
                groupKept = rule.keeps(record.p, maxP)
                if (!groupKept) dropped.add(record.trait to record.markerIndex)
            }
            if (groupKept) kept.add(record)
        }
        val effects = if (dropped.isEmpty()) {
            chunk.effects
        } else {
            chunk.effects.filter { (it.trait to it.markerIndex) !in dropped }
        }
        downstream.accept(AssociationChunk(chunk.sequence, kept, effects, chunk.mixedModel))
    }
}

/** Counts every record, then passes the chunk on. Not thread safe; put it behind an [OrderedAssociationSink]. */
internal class CountingSink(private val downstream: AssociationSink) : AssociationSink {
    private var records = 0L
    private var tested = 0L
    private var failed = 0L
    private val skipped = LinkedHashMap<SkipReason, Long>()

    val summary: AssociationSummary
        get() = AssociationSummary(records, tested, skipped.toMap(), failed)

    override suspend fun accept(chunk: AssociationChunk) {
        for (record in chunk.records) {
            records++
            when (record.status) {
                AssociationStatus.Ok -> tested++
                AssociationStatus.Failed -> failed++
                AssociationStatus.Skipped -> record.skipReason!!.let { skipped[it] = (skipped[it] ?: 0L) + 1L }
            }
        }
        downstream.accept(chunk)
    }
}

/**
 * An [AssociationTableBuilder] as a sink; it leaves out the records or effects a [ReportStream] writes instead. Its time
 * is [AssociationStage.Table] of [profile].
 */
internal class TableSink(
    val builder: AssociationTableBuilder = AssociationTableBuilder(),
    private val keepRecords: Boolean = true,
    private val keepEffects: Boolean = true,
    private val profile: AssociationProfile? = null,
) : AssociationSink {
    override suspend fun accept(chunk: AssociationChunk) = profile.stage(AssociationStage.Table) {
        if (keepRecords) chunk.records.forEach(builder::append)
        if (keepEffects) chunk.effects.forEach(builder::append)
    }
}

/** Sends each chunk to [first], then [second]. */
private class TeeSink(private val first: AssociationSink, private val second: AssociationSink) : AssociationSink {
    override suspend fun accept(chunk: AssociationChunk) {
        first.accept(chunk)
        second.accept(chunk)
    }
}

/**
 * The default pipeline: chunks in any order, then in sequence order through a count of everything and the `maxP`
 * filter into an in-memory table. Call [finish] once every producer is done. [traits] fixes the order reports list traits in
 * (the order of the analysis), which a `maxP` filter that drops every row of the first trait would otherwise change.
 *
 * With [genomicInflation], every record also goes through a [MultipleTestingSink] before the `maxP` filter, so each
 * trait's lambda GC and the [correction] are over every test of the run (tassel-6#207). `fast-association` has neither:
 * its kernel drops the pairs above its `maxP` before they reach the collector.
 *
 * With a [stream], the filtered chunks also go to files as they arrive (tassel-6#209), and the table keeps only what the
 * stream does not write: the counts, the provenance, and MLM's null models always, and the records or effects only
 * when they are not streamed, so its memory does not grow with the markers. Call [discard] if the run fails.
 *
 * With a [profile] (tassel-6#276), the pipeline's time goes to its stages: [AssociationStage.Collect] for the ordering,
 * counting, and filter, and the stages of the multiple testing, the table, and the stream within it.
 *
 * With a [writer] (tassel-6#280), the filtered chunks go to the [stream] through it, and the stream writes them on the
 * writer's coroutine while the scan goes on. The writer runs only inside [collect], which [finish] must end; [finish]
 * waits for it to write every chunk before the stream writes what waits for the end. Without one, the stream writes
 * each chunk before [accept] returns.
 */
internal class AssociationCollector(
    maxP: Double = 1.0,
    rule: MaxPRule = MaxPRule.Glm,
    private val traits: List<String> = emptyList(),
    private val stream: ReportStream? = null,
    correction: PValueCorrection = PValueCorrection.none,
    genomicInflation: Boolean = true,
    private val profile: AssociationProfile? = null,
    writer: ReportWriter? = null,
) : AssociationSink {
    private val writer = writer?.takeIf { stream != null }
    private val table = TableSink(
        AssociationTableBuilder().also { it.reserveTraits(traits) },
        keepRecords = stream?.streamsRecords != true,
        keepEffects = stream?.streamsEffects != true,
        profile = profile,
    )
    private val filtered = MaxPSink(maxP, rule, if (stream == null) table else TeeSink(table, writer ?: stream))
    private val testing = if (genomicInflation) MultipleTestingSink(correction, filtered, profile) else null
    private val counting = CountingSink(testing ?: filtered)
    private val ordered = OrderedAssociationSink(counting)

    override suspend fun accept(chunk: AssociationChunk) =
        profile.stage(AssociationStage.Collect) { ordered.accept(chunk) }

    suspend fun finish(
        provenance: AnalysisProvenance,
        mixedModels: List<MixedModelSummary> = emptyList(),
    ): AssociationTable {
        profile.stage(AssociationStage.Collect) { ordered.finish() }
        // The writer writes its last chunks while the adjustments are computed; the stream's end needs both.
        writer?.close()
        val multipleTesting = profile.stage(AssociationStage.Adjust) { testing?.finish(traits) }
        if (writer != null) {
            writer.finish { stream!!.finish(provenance, multipleTesting) }
        } else {
            stream?.finish(provenance, multipleTesting)
        }
        val summary = counting.summary.copy(inflation = multipleTesting?.inflation.orEmpty())
        return profile.stage(AssociationStage.Table) {
            table.builder.build(provenance, summary, mixedModels, stream?.files.orEmpty(), multipleTesting)
        }
    }

    /** Deletes what the stream wrote, after a failed or cancelled run, once the writer, if any, has stopped. */
    fun discard() {
        stream?.discard()
    }

    /**
     * Runs [block] with the writer, if any, writing beside it, in a scope that ends only once the writer has stopped
     * (tassel-6#280): if [block] fails, the writer is cancelled and the scope waits for it, and if the writer fails,
     * [block] is cancelled and the scope throws the writer's error. A [block] that ends without [finish] lets the writer
     * write what it was given and stop.
     */
    internal suspend fun <T> writing(block: suspend () -> T): T {
        val writer = writer ?: return block()
        return coroutineScope {
            writer.start(this, stream!!)
            try {
                block()
            } finally {
                writer.close()
            }
        }
    }
}

/**
 * Runs [scan] into [collector] and returns what [finish] makes of it, with the collector's report writer, if any,
 * beside them ([AssociationCollector.writing]); [AssociationCollector.discard] if either fails, once the writer has
 * stopped.
 */
internal suspend fun AssociationCollector.collect(
    scan: suspend () -> Unit,
    finish: suspend AssociationCollector.() -> AssociationTable,
): AssociationTable {
    try {
        return writing {
            scan()
            finish()
        }
    } catch (e: Throwable) {
        rethrowAfterDiscard(e) { discard() }
    }
}
