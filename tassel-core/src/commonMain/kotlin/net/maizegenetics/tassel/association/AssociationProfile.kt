package net.maizegenetics.tassel.association

import kotlinx.io.Buffer
import kotlinx.io.RawSink
import kotlin.coroutines.AbstractCoroutineContextElement
import kotlin.coroutines.CoroutineContext
import kotlin.time.TimeSource

/**
 * The stages an [AssociationProfile] splits a run into (tassel-6#276). Each is exclusive: time in a stage entered inside
 * another counts for the inner one only, so the stages of a run add up to [AssociationProfile.totalSeconds].
 *
 * @property label The stage's name in [AssociationProfile.writeTsv].
 */
enum class AssociationStage(val label: String) {
    /** A front end's own work outside every other stage, such as checking options and setting up the engine. */
    Other("other"),

    /** A front end reading the input files. */
    Read("read"),

    /** Joining the genotypes with the phenotypes and choosing the traits and fixed effects. */
    Align("align"),

    /** The rest of the operation: designs, null models, marker tests, and the operation's own bookkeeping. */
    Analysis("analysis"),

    /** The report pipeline's bookkeeping: putting chunks in order, counting records, and the `maxP` filter. */
    Collect("collect"),

    /**
     * The run waiting for its report writer (tassel-6#280): to take a chunk, and at the end to write the last and finish
     * the reports. Never entered when the reports are written on the run's own coroutine.
     */
    Wait("wait"),

    /**
     * Multiple testing (tassel-6#207): keeping each trait's p-values for lambda GC and the adjustments, computing them at
     * the end, and indexing the rows of a streamed modern report whose adjusted p-values are filled in at the end.
     * Filling them in is part of [Replay].
     */
    Adjust("adjust"),

    /** Adding records and effects to the in-memory table, and building it. */
    Table("table"),

    /** The text of streamed report rows. */
    Format("format"),

    /**
     * Handing row text to a report file, which is a temporary file beside the report until [Close] (tassel-6#308):
     * opening it and writing its header, UTF-8 encoding, buffering, the operating system's writes, the flush after each
     * chunk, and small reports written whole (MLM's residuals).
     */
    Write("write"),

    /** Writing rows that cannot go to their report yet to spill files beside it. */
    Spill("spill"),

    /** Appending the spill files to their reports at the end, filling in adjusted p-values on the way. */
    Replay("replay"),

    /**
     * Finishing reports: deferred headers, the last flush and close, deleting spill files, and renaming each finished
     * report over its path once every report of the stream has finished (tassel-6#308).
     */
    Close("close"),

    /** A front end writing an in-memory result to files: formatting, encoding, and writing together. */
    Output("output"),
}

/**
 * Where an association run spends its time, for benchmarks (tassel-6#276). Off unless a caller puts one in the coroutine
 * context of the run, as `tassel --stage-profile` does: `withContext(profile) { engine.run(request) }` reaches the
 * operation through the engine's context, so no contract carries it. A run without one does the same work and writes
 * the same bytes; it pays a null check per chunk and per file write.
 *
 * Time goes to a stack of [AssociationStage]s. [stage] pushes one for the length of a block, and the time until the
 * next push or pop goes to the stage on top, so stages are exclusive and add up to [totalSeconds], the time spent in any
 * stage. The operating system's writes to report files ([reportIo]) and to spill files ([spillIo]) are counted apart:
 * they overlap the stages they happen in ([AssociationStage.Write], [AssociationStage.Spill],
 * [AssociationStage.Replay], [AssociationStage.Close], [AssociationStage.Output]).
 *
 * Not thread safe. Stages are entered on the run's own coroutine, which hands the report pipeline one chunk at a time
 * (ADR-0027); the scan's workers never touch the profile. A report writer that writes beside the run (tassel-6#280)
 * keeps a profile of its own, whose stages overlap this one's; [absorb] adds it once the writer has stopped.
 *
 * @property capture Whether a report stream opened during the run keeps its input for a writer-only replay
 *   ([captured]). The captured chunks hold every record and effect the streams write.
 */
class AssociationProfile(val capture: Boolean = false) : AbstractCoroutineContextElement(AssociationProfile) {
    /** The key of an [AssociationProfile] in a coroutine context. */
    companion object Key : CoroutineContext.Key<AssociationProfile>

    private val origin = TimeSource.Monotonic.markNow()
    private val nanos = LongArray(STAGES.size)
    private val calls = LongArray(STAGES.size)
    private val stack = IntArray(MAX_DEPTH)
    private var depth = 0
    private var since = 0L
    private val reports = ArrayList<CapturedReport>()
    private val writerNanos = LongArray(STAGES.size)
    private val writerCalls = LongArray(STAGES.size)

    /** Row lines given to streamed reports, headers left out. */
    var rows = 0L
        private set

    /** The operating system's writes to report files: what a streamed report or a front end's output writes. */
    val reportIo = IoTime()

    /** The operating system's writes to spill files; their bytes are the run's temporary bytes. */
    val spillIo = IoTime()

    /** The files the run opened through this profile, report, temporary, and spill files alike (tassel-6#279). */
    val files = OpenFiles()

    /**
     * The most characters a streamed report's row text held before it went to its file, and the most bytes a replay of
     * spilled rows held (tassel-6#279): what the writers buffer, apart from what multiple testing keeps.
     */
    internal var peakTextChars = 0
        private set
    internal var peakReplayBytes = 0
        private set

    /** The report streams of a run with [capture], in the order they were opened. */
    val captured: List<CapturedReport> get() = reports

    internal fun now(): Long = origin.elapsedNow().inWholeNanoseconds

    /** Pushes [stage]; time now goes to it. Prefer [stage], which pops it again. */
    fun enter(stage: AssociationStage) {
        check(depth < MAX_DEPTH) { "Stages nest more than $MAX_DEPTH deep" }
        val now = now()
        if (depth > 0) nanos[stack[depth - 1]] += now - since
        stack[depth++] = stage.ordinal
        calls[stage.ordinal]++
        since = now
    }

    /** Pops the stage [enter] pushed last; time goes back to the one below it. */
    fun exit() {
        check(depth > 0) { "No stage to leave" }
        val now = now()
        nanos[stack[--depth]] += now - since
        since = now
    }

    /** Seconds spent in [stage] itself, not in the stages entered inside it. */
    fun seconds(stage: AssociationStage): Double = nanos[stage.ordinal] / NANOS_PER_SECOND

    /** How many times [stage] was entered. */
    fun calls(stage: AssociationStage): Long = calls[stage.ordinal]

    /** Seconds spent in any stage. */
    val totalSeconds: Double get() = nanos.sum() / NANOS_PER_SECOND

    /** Seconds a report writer beside the run spent in [stage] (tassel-6#280), which overlap this profile's stages. */
    fun writerSeconds(stage: AssociationStage): Double = writerNanos[stage.ordinal] / NANOS_PER_SECOND

    /** How many times a report writer beside the run entered [stage] (tassel-6#280). */
    fun writerCalls(stage: AssociationStage): Long = writerCalls[stage.ordinal]

    /**
     * Adds what [writer], the profile of a report writer that wrote beside this run (tassel-6#280), counted once the
     * writer has stopped: its stages apart from this profile's, since they overlap them, and its rows, writes, files, and
     * buffer high-water marks with this profile's.
     */
    internal fun absorb(writer: AssociationProfile) {
        for (i in STAGES.indices) {
            writerNanos[i] += writer.nanos[i] + writer.writerNanos[i]
            writerCalls[i] += writer.calls[i] + writer.writerCalls[i]
        }
        rows += writer.rows
        reportIo.add(writer.reportIo)
        spillIo.add(writer.spillIo)
        files.add(writer.files)
        textChars(writer.peakTextChars)
        replayBytes(writer.peakReplayBytes)
    }

    internal fun countRows(text: CharSequence) {
        for (character in text) if (character == '\n') rows++
    }

    internal fun countRow() {
        rows++
    }

    internal fun textChars(chars: Int) {
        if (chars > peakTextChars) peakTextChars = chars
    }

    internal fun replayBytes(bytes: Int) {
        if (bytes > peakReplayBytes) peakReplayBytes = bytes
    }

    internal fun keep(report: CapturedReport) {
        reports += report
    }

    /**
     * Writes the profile as tab-separated text with a header line: a `total` line (seconds in any stage, report bytes
     * written, and [rows]), a `stage` line for every [AssociationStage] (in declaration order, including those never
     * entered), and a `nested` line each for [reportIo] (`report_io`) and [spillIo] (`spill_io`), which overlap the
     * stages. A run whose reports were written beside it (tassel-6#280) adds a `writer` line, `writer_<stage>`, for each
     * stage its report writer entered, which overlap the run's stages. Seconds have six decimals.
     */
    fun writeTsv(out: Appendable) {
        out.append("measure\tkind\tseconds\tcalls\tbytes\trows\n")
        fun line(measure: String, kind: String, nanos: Long, calls: Long, bytes: Long, rows: Long) {
            out.append(measure).append('\t').append(kind).append('\t').append(seconds(nanos)).append('\t')
                .append(calls.toString()).append('\t').append(bytes.toString()).append('\t').append(rows.toString())
                .append('\n')
        }
        line("total", "total", nanos.sum(), 1, reportIo.bytes, rows)
        for (stage in STAGES) line(stage.label, "stage", nanos[stage.ordinal], calls[stage.ordinal], 0, 0)
        line("report_io", "nested", reportIo.nanos, reportIo.calls, reportIo.bytes, 0)
        line("spill_io", "nested", spillIo.nanos, spillIo.calls, spillIo.bytes, 0)
        for (stage in STAGES) {
            val calls = writerCalls[stage.ordinal]
            if (calls > 0) line("writer_${stage.label}", "writer", writerNanos[stage.ordinal], calls, 0, 0)
        }
    }
}

private val STAGES = AssociationStage.entries
private const val MAX_DEPTH = 16
private const val NANOS_PER_SECOND = 1e9

/** [nanos] as seconds with six decimals, without platform number formatting. */
private fun seconds(nanos: Long): String =
    "${nanos / 1_000_000_000}.${((nanos % 1_000_000_000) / 1_000).toString().padStart(6, '0')}"

/** The operating system's writes to one kind of file: time, calls (writes, flushes, and closes), and bytes. */
class IoTime internal constructor() {
    /** Nanoseconds spent in the writes. */
    var nanos = 0L
        private set

    /** Writes, flushes, and closes. */
    var calls = 0L
        private set

    /** Bytes written. */
    var bytes = 0L
        private set

    /** Seconds spent in the writes. */
    val seconds: Double get() = nanos / NANOS_PER_SECOND

    internal fun add(nanos: Long, bytes: Long) {
        this.nanos += nanos
        this.bytes += bytes
        calls++
    }

    internal fun add(other: IoTime) {
        nanos += other.nanos
        bytes += other.bytes
        calls += other.calls
    }
}

/** Runs [block] as [stage] of this profile, or just runs it without one. */
inline fun <T> AssociationProfile?.stage(stage: AssociationStage, block: () -> T): T {
    this?.enter(stage)
    try {
        return block()
    } finally {
        this?.exit()
    }
}

/**
 * Files opened during a run (tassel-6#279): how many times one was opened, how many are open now, and the most that
 * were open at once. A file is counted from the time it is opened to the time it is closed.
 */
class OpenFiles internal constructor() {
    /** Files opened, each time counted. */
    var opens = 0L
        private set

    /** Files open now. */
    var open = 0
        private set

    /** The most files that were open at once. */
    var peak = 0
        private set

    internal fun opened() {
        opens++
        open++
        if (open > peak) peak = open
    }

    internal fun closed() {
        open--
    }

    /** Adds the files [other] counted while these were as they are now. */
    internal fun add(other: OpenFiles) {
        opens += other.opens
        peak = maxOf(peak, open + other.peak)
        open += other.open
    }
}

/**
 * [sink] with its writes, flushes, and close counted in this profile's [AssociationProfile.reportIo], or with [spill]
 * its [AssociationProfile.spillIo], and the file counted open until it is closed ([AssociationProfile.files]); [sink]
 * itself without a profile.
 */
fun AssociationProfile?.timed(sink: RawSink, spill: Boolean = false): RawSink =
    if (this == null) sink else TimedSink(sink, if (spill) spillIo else reportIo, this)

private class TimedSink(private val sink: RawSink, private val io: IoTime, private val profile: AssociationProfile) :
    RawSink {
    private var closed = false

    init {
        profile.files.opened()
    }

    override fun write(source: Buffer, byteCount: Long) {
        val start = profile.now()
        sink.write(source, byteCount)
        io.add(profile.now() - start, byteCount)
    }

    override fun flush() {
        val start = profile.now()
        sink.flush()
        io.add(profile.now() - start, 0)
    }

    override fun close() {
        val start = profile.now()
        try {
            sink.close()
        } finally {
            io.add(profile.now() - start, 0)
            if (!closed) profile.files.closed()
            closed = true
        }
    }
}

/**
 * One report stream's input in a run with a capturing [AssociationProfile]: every chunk, in order, and what its end
 * needed, so [replay] writes the same reports again without the analysis (tassel-6#276). It keeps every record and
 * effect the stream wrote, so its memory grows with the report.
 */
class CapturedReport internal constructor(
    private val open: (rename: (String) -> String, profile: AssociationProfile?) -> ReportStream,
) {
    internal val chunks = ArrayList<AssociationChunk>()
    internal var ending: Pair<AnalysisProvenance, MultipleTesting?>? = null

    /** The files the run wrote, in the order they were opened; empty until the run finished the report. */
    var files: List<String> = emptyList()
        internal set

    /** The chunks the stream was given. */
    val chunkCount: Int get() = chunks.size

    /** The records in those chunks. */
    val records: Long get() = chunks.sumOf { it.records.size.toLong() }

    /** The effects in those chunks. */
    val effects: Long get() = chunks.sumOf { it.effects.size.toLong() }

    /**
     * Writes the reports again from the captured chunks, each file at [rename] of the path the run wrote it to, and
     * returns the files written. The stages go to [profile]. What it wrote is deleted if it fails.
     *
     * @throws IllegalStateException if the run did not finish the report.
     */
    suspend fun replay(rename: (String) -> String, profile: AssociationProfile? = null): List<String> {
        val (provenance, testing) = checkNotNull(ending) { "The run did not finish this report" }
        val stream = open(rename, profile)
        try {
            for (chunk in chunks) stream.accept(chunk)
            stream.finish(provenance, testing)
        } catch (e: Throwable) {
            rethrowAfterDiscard(e) { stream.discard() }
        }
        return stream.files
    }
}

/**
 * Opens a run's report stream by [open], with every path as given and this profile, or with [writer]'s profile when a
 * report writer writes the stream beside the run (tassel-6#280). With a capturing profile, the stream also keeps its
 * input for [CapturedReport.replay], which opens the stream again by [open] with renamed paths.
 */
internal fun AssociationProfile?.openReports(
    writer: ReportWriter? = null,
    open: (rename: (String) -> String, profile: AssociationProfile?) -> ReportStream,
): ReportStream {
    val stream = open({ it }, if (writer != null) writer.streamProfile else this)
    if (this == null || !capture) return stream
    return CapturingStream(stream, CapturedReport(open).also { keep(it) })
}

/** [stream], keeping what it is given in [report]. */
private class CapturingStream(private val stream: ReportStream, private val report: CapturedReport) :
    ReportStream by stream {
    override suspend fun accept(chunk: AssociationChunk) {
        report.chunks += chunk
        stream.accept(chunk)
    }

    override fun finish(provenance: AnalysisProvenance, testing: MultipleTesting?) {
        report.ending = provenance to testing
        stream.finish(provenance, testing)
        report.files = stream.files.toList()
    }
}
