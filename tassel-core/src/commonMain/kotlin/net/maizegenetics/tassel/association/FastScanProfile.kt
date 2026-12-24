package net.maizegenetics.tassel.association

import net.maizegenetics.tassel.table.doubleToString
import kotlin.coroutines.AbstractCoroutineContextElement
import kotlin.coroutines.CoroutineContext
import kotlin.time.TimeSource

/** What a FastAssociation worker does for a marker, in order (tassel-6#282). The phases of a worker add up to its busy time. */
enum class FastScanPhase(val label: String) {
    /** Copying the marker's genotypes from the site block and counting its alleles. */
    Decode("decode"),

    /** Coding the marker for every observation: the centered dosage, and the heterozygote indicator with dominance. */
    Code("code"),

    /** Applying the base model's `Q'` to the coded marker, and its residual norm. */
    Rotate("rotate"),

    /** The inner product with every trait's residual, and the `r2` threshold check. */
    Test("test"),

    /** The records of the pairs reported, once the run is tested: `F`, `p`, and the record itself. */
    Record("record"),
}

/** What the scan's own coroutine does (tassel-6#282). The sections add up to [FastScanProfile.wallSeconds]. */
enum class FastScanSection(val label: String) {
    /** Getting the next site block and cutting it into runs. */
    Blocks("blocks"),

    /** A run of markers on the workers, from starting the first to the last one's end reaching the scan. */
    Parallel("parallel"),

    /** Making the records of a chunk from the pairs the run found, on the workers when there are many (tassel-6#285). */
    Records("records"),

    /** The sink taking the run's chunk. The scan's workers wait for it. */
    Sink("sink"),

    /** The progress report after each block. */
    Progress("progress"),
}

/**
 * Where the marker scan of `fast-association` spends its time, for benchmarks (tassel-6#282). [AssociationProfile]
 * splits a run into stages on its own coroutine and counts the whole scan as one; this splits the scan: by
 * [FastScanSection] on the scan's coroutine, and by [FastScanPhase] on each worker, with the time each worker waited.
 *
 * Off unless a caller puts one in the coroutine context of the run, as `tassel dev association-bench --scan-profile` does:
 * `withContext(profile) { engine.run(request) }`. A run without one does the same work and gives the same records; it
 * pays a null check at each phase of a marker, at each turn, and at each run and chunk. With one, each of those reads the
 * clock, so a scan of a few traits is measurably slower; compare shares, not totals.
 *
 * The scan cuts each site block into runs of markers, which the workers share, and then makes the run's records chunk by
 * chunk, which they share too when there are enough (tassel-6#285). What one worker does of a run or of a chunk is its band
 * here. The scan goes on only once every band has ended. A worker is busy from its band's start to its end, and otherwise
 * waits:
 *
 * - [Worker.startSeconds]: from the start of the run or chunk to the start of its band, the cost of handing work out;
 * - [Worker.tailSeconds]: from the end of its band to the end of the last band, which is load imbalance.
 *
 * What is left of [FastScanSection.Parallel] and [FastScanSection.Records] is the time from the last band's end to the
 * scan going on. A worker without a band, when there is too little to share, counts neither. [longestBandSeconds] sums
 * the longest band of each run and chunk: what those sections could not go below if starting and joining bands were free.
 *
 * One profile holds one scan; a second scan starts it over. Counts are 64-bit. Read it only after the scan has ended.
 */
class FastScanProfile : AbstractCoroutineContextElement(FastScanProfile) {
    /** The key of a [FastScanProfile] in a coroutine context. */
    companion object Key : CoroutineContext.Key<FastScanProfile>

    private val origin = TimeSource.Monotonic.markNow()
    private val sections = LongArray(FastScanSection.entries.size)
    private var since = 0L
    private var longest = 0L

    /** The workers of the scan, in band order; those past [maxBands] never had a band. */
    var workers: List<Worker> = emptyList()
        private set

    /** The traits tested. */
    var traits = 0
        private set

    /** The markers a run holds at most ([fastRunLength]). */
    var runLength = 0
        private set

    /** The runs of markers scanned, each ending in a wait for every worker. */
    var runs = 0L
        private set

    /** The chunks of records sent to the sink. */
    var chunks = 0L
        private set

    /** The times the scan gave work to more than one worker and waited for them all: for a run, or for a chunk's records. */
    var handOffs = 0L
        private set

    /** The markers of the shortest and the longest run. */
    var minRunMarkers = 0
        private set
    var maxRunMarkers = 0
        private set

    /** The most workers with a band in one run: the workers the scan could use. */
    var maxBands = 0
        private set

    /** The scan's wall time: the sum of its sections. */
    val wallSeconds: Double get() = sections.sum() / NANOS

    /** Seconds the scan's coroutine spent in [section]. */
    fun seconds(section: FastScanSection): Double = sections[section.ordinal] / NANOS

    /** Seconds the workers spent in [phase], summed over them. */
    fun seconds(phase: FastScanPhase): Double = workers.sumOf { it.seconds(phase) }

    /** The longest band of each run and chunk, summed. */
    val longestBandSeconds: Double get() = longest / NANOS

    internal fun begin(workers: Int, traits: Int, runLength: Int): List<Worker> {
        sections.fill(0L)
        longest = 0L
        runs = 0L
        chunks = 0L
        handOffs = 0L
        minRunMarkers = 0
        maxRunMarkers = 0
        maxBands = 0
        this.traits = traits
        this.runLength = runLength
        since = now()
        return List(workers) { Worker() }.also { this.workers = it }
    }

    /** The time since the last call goes to [section]. */
    internal fun lap(section: FastScanSection) {
        val now = now()
        sections[section.ordinal] += now - since
        since = now
    }

    /** Ends a run of [markers] markers on the first [bands] workers, begun at the last [lap]. */
    internal fun endRun(bands: Int, markers: Int) {
        endBands(FastScanSection.Parallel, bands)
        minRunMarkers = if (runs == 0L) markers else minOf(minRunMarkers, markers)
        maxRunMarkers = maxOf(maxRunMarkers, markers)
        maxBands = maxOf(maxBands, bands)
        runs++
    }

    /** Ends the making of a chunk's records on the first [bands] workers, begun at the last [lap]: 0 if a run made them. */
    internal fun endChunk(bands: Int) {
        endBands(FastScanSection.Records, bands)
        chunks++
    }

    private fun endBands(section: FastScanSection, bands: Int) {
        val started = since
        lap(section)
        var lastEnd = started
        var longestBand = 0L
        for (w in 0 until bands) {
            lastEnd = maxOf(lastEnd, workers[w].ended)
            longestBand = maxOf(longestBand, workers[w].ended - workers[w].started)
        }
        for (w in 0 until bands) workers[w].waited(started, lastEnd)
        longest += longestBand
        if (bands > 1) handOffs++
    }

    private fun now(): Long = origin.elapsedNow().inWholeNanoseconds

    /**
     * Calls [visit] with each measure as a scope (`scan`, or `worker.N`), a name, and a value. Times are in seconds and
     * their names end in `_s`.
     */
    fun forEachMeasure(visit: (scope: String, measure: String, value: String) -> Unit) {
        fun scan(measure: String, value: Any) = visit("scan", measure, text(value))
        scan("workers", workers.size)
        scan("traits", traits)
        scan("run_length", runLength)
        scan("runs", runs)
        scan("chunks", chunks)
        scan("hand_offs", handOffs)
        scan("min_run_markers", minRunMarkers)
        scan("max_run_markers", maxRunMarkers)
        scan("max_bands", maxBands)
        scan("markers", workers.sumOf { it.markers })
        scan("tests", workers.sumOf { it.tests })
        scan("records", workers.sumOf { it.records })
        scan("wall_s", wallSeconds)
        for (section in FastScanSection.entries) scan("${section.label}_s", seconds(section))
        scan("longest_band_s", longestBandSeconds)
        for ((index, worker) in workers.withIndex()) {
            fun line(measure: String, value: Any) = visit("worker.$index", measure, text(value))
            line("bands", worker.bands)
            line("markers", worker.markers)
            line("tests", worker.tests)
            line("records", worker.records)
            line("busy_s", worker.busySeconds)
            for (phase in FastScanPhase.entries) line("${phase.label}_s", worker.seconds(phase))
            line("start_s", worker.startSeconds)
            line("tail_s", worker.tailSeconds)
        }
    }

    private fun text(value: Any): String = if (value is Double) doubleToString(value) else value.toString()

    /**
     * One worker's counts. Only the worker's own band writes them while a run is on, and the scan's coroutine reads them
     * once it has ended. They sit in one array with a cache line of padding on each side, so workers do not slow each other
     * by writing beside one another.
     */
    inner class Worker internal constructor() {
        private val cells = LongArray(PADDING + CELLS + PADDING)

        /** Runs and chunks this worker had a band in. */
        val bands: Long get() = cells[BANDS]

        /** Markers this worker scanned, those with nothing left to test included. */
        val markers: Long get() = cells[MARKERS]

        /** (trait, marker) pairs this worker tested. */
        val tests: Long get() = cells[TESTS]

        /** Records this worker made. */
        val records: Long get() = cells[RECORDS]

        /** Seconds in [phase]. */
        fun seconds(phase: FastScanPhase): Double = cells[PHASES + phase.ordinal] / NANOS

        /** Seconds in bands. */
        val busySeconds: Double get() = FastScanPhase.entries.sumOf { cells[PHASES + it.ordinal] } / NANOS

        /** Seconds from the start of a run or chunk to the start of this worker's band. */
        val startSeconds: Double get() = cells[START_WAIT] / NANOS

        /** Seconds from the end of this worker's band to the end of the run's or chunk's last band. */
        val tailSeconds: Double get() = cells[TAIL_WAIT] / NANOS

        internal val started: Long get() = cells[STARTED]
        internal val ended: Long get() = cells[ENDED]

        internal fun startBand() {
            val now = now()
            cells[STARTED] = now
            cells[ENDED] = now
        }

        /** The time since the band's start or the last call goes to [phase]. */
        internal fun lap(phase: FastScanPhase) {
            val now = now()
            cells[PHASES + phase.ordinal] += now - cells[ENDED]
            cells[ENDED] = now
        }

        internal fun countTests(tests: Int) {
            cells[TESTS] += tests.toLong()
        }

        internal fun countRecords(records: Int) {
            cells[RECORDS] += records.toLong()
        }

        internal fun countMarkers(markers: Int) {
            cells[MARKERS] += markers.toLong()
        }

        internal fun endBand() {
            cells[BANDS]++
        }

        internal fun waited(runStarted: Long, lastEnd: Long) {
            cells[START_WAIT] += started - runStarted
            cells[TAIL_WAIT] += lastEnd - ended
        }
    }
}

private const val NANOS = 1e9

// Longs on each side of a worker's cells: two 64-byte cache lines, for processors that fetch lines in pairs.
private const val PADDING = 16
private const val BANDS = PADDING
private const val MARKERS = PADDING + 1
private const val TESTS = PADDING + 2
private const val RECORDS = PADDING + 3
private const val STARTED = PADDING + 4
private const val ENDED = PADDING + 5
private const val START_WAIT = PADDING + 6
private const val TAIL_WAIT = PADDING + 7
private const val PHASES = PADDING + 8
private val CELLS = 8 + FastScanPhase.entries.size
