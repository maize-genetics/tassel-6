package net.maizegenetics.tassel.association

import kotlinx.coroutines.CancellationException
import kotlinx.coroutines.Dispatchers
import kotlinx.coroutines.async
import kotlinx.coroutines.currentCoroutineContext
import kotlinx.coroutines.delay
import kotlinx.coroutines.job
import kotlinx.coroutines.test.runTest
import kotlinx.coroutines.withContext
import net.maizegenetics.tassel.join.JoinType
import net.maizegenetics.tassel.ops.ProgressReporter
import kotlin.concurrent.atomics.AtomicInt
import kotlin.concurrent.atomics.ExperimentalAtomicApi
import kotlin.concurrent.atomics.incrementAndFetch
import kotlin.test.Test
import kotlin.test.assertEquals
import kotlin.test.assertFailsWith
import kotlin.test.assertTrue
import kotlin.time.Duration.Companion.minutes
import kotlin.time.Duration.Companion.seconds

/**
 * How `fast-association` shares markers among workers and results among chunks (tassel-6#285): runs long enough for full
 * tiles whatever [FastAssociationOptions.chunkRecords] is, chunks within their bound whatever a run finds, and report order
 * whichever worker finishes first. `FastAssociationScheduleJvmTest` holds workers up to force an order.
 */
@OptIn(ExperimentalAtomicApi::class)
class FastAssociationScheduleTest {
    /** Keeps every chunk; [before] runs when one arrives. */
    private class Chunks(private val before: suspend (AssociationChunk) -> Unit = {}) : AssociationSink {
        val all = ArrayList<AssociationChunk>()
        val records get() = all.flatMap { it.records }

        override suspend fun accept(chunk: AssociationChunk) {
            before(chunk)
            all += chunk
        }
    }

    private fun panel(markers: Int, traits: Int) =
        FastDesign(seed = 285, markers = markers, traits = traits).input(JoinType.intersect)

    private fun options(maxP: Double = 1.0, blockSize: Int = 4_096, chunkRecords: Int = 1) =
        FastAssociationOptions(maxP, blockSize = blockSize, chunkRecords = chunkRecords)

    /** The marker after the run that holds [marker]: the first block's may be short, and a run ends with its site block. */
    private fun runEnd(marker: Int, markers: Int, options: FastAssociationOptions, traits: Int, workers: Int): Int {
        val block = marker / options.blockSize
        val length = when (block) {
            0 -> fastFirstBlockRun(options, traits, workers)
            else -> fastRunLength(options, traits, workers)
        }
        val start = block * options.blockSize
        return minOf(start + ((marker - start) / length + 1) * length, start + options.blockSize, markers)
    }

    @Test
    fun aRunHoldsFullTilesForEveryWorkerHoweverSmallItsChunks() {
        assertEquals(64, RUN_TILES * TILE_MARKERS)
        // Many traits: 64 markers a worker, where a chunk holds one.
        assertEquals(4_096, fastRunLength(FastAssociationOptions(), traits = 2_000, workers = 64))
        assertEquals(256, fastRunLength(FastAssociationOptions(), traits = 2_000, workers = 4))
        assertEquals(64, fastRunLength(FastAssociationOptions(), traits = 100_000, workers = 1))
        assertEquals(128_000, fastChunkLimit(FastAssociationOptions(), traits = 2_000, workers = 64))
        // Few traits: as many markers as a chunk holds.
        assertEquals(4_096, fastRunLength(FastAssociationOptions(), traits = 3, workers = 1))
        assertEquals(327, fastRunLength(FastAssociationOptions(), traits = 200, workers = 1))
        assertEquals(65_536, fastChunkLimit(FastAssociationOptions(), traits = 200, workers = 64))
        // Within a block, and within an Int.
        assertEquals(5, fastRunLength(options(blockSize = 5), traits = 2_000, workers = 64))
        val large = options(blockSize = Int.MAX_VALUE)
        assertEquals(Int.MAX_VALUE, fastRunLength(large, traits = Int.MAX_VALUE, workers = Int.MAX_VALUE))
        assertEquals(Int.MAX_VALUE, fastChunkLimit(large, traits = Int.MAX_VALUE, workers = Int.MAX_VALUE))
    }

    /** Short only where a chunk's markers are a full pass for each worker, and never longer than the runs after them. */
    @Test
    fun theFirstBlocksRunsAreShort() {
        val options = FastAssociationOptions()
        assertEquals(327, fastFirstBlockRun(options, traits = 200, workers = 64))
        assertEquals(4_096, fastRunLength(options, traits = 200, workers = 64))
        assertEquals(32, fastFirstBlockRun(options, traits = 2_000, workers = 4))
        // 32 markers for 64 workers, and a block's worth with few traits: no shorter than the others.
        for (traits in listOf(3, 2_000, 100_000)) {
            assertEquals(fastRunLength(options, traits, workers = 64), fastFirstBlockRun(options, traits, workers = 64))
        }
    }

    /** Even if every turn takes as long, no worker does more than its share of a run and a marker a turn. */
    @Test
    fun turnsShareARunEvenly() {
        assertEquals(28, fastTurn(markers = 327, workers = 4))
        assertEquals(TILE_MARKERS, fastTurn(markers = 4_096, workers = 64))
        for (workers in listOf(1, 2, 3, 4, 7, 48, 64)) {
            for (markers in 1..1_000) {
                val turn = fastTurn(markers, workers)
                val turns = dividedUp(markers, turn)
                val each = dividedUp(turns, workers)
                assertTrue(turn in 1..TILE_MARKERS, "$markers markers, $workers workers: $turn a turn")
                assertTrue(each * turn <= dividedUp(markers, workers) + each, "$markers markers, $workers workers")
            }
        }
    }

    /** Every pair reported: chunks are whole markers in order, never over the limit, and no smaller than they have to be. */
    @Test
    fun denseResultsComeInFullChunksWithinTheLimit() = runTest(timeout = 5.minutes) {
        val input = panel(markers = 300, traits = 9)
        val traits = 9
        for (encoding in listOf(MarkerEncoding.additive, MarkerEncoding.additiveDominance)) {
            val whole = fastScan(input, FastAssociationOptions(1.0, encoding))
            val expected = whole.records
            assertEquals((300 - whole.summary.invariantMarkers) * traits, expected.size)
            for (kernel in FastKernel.entries) {
                for (workers in listOf(1, 3, 16)) {
                    for ((blockSize, chunkRecords) in listOf(
                        300 to 1,
                        300 to 100,
                        170 to 1_000,
                        300 to Int.MAX_VALUE,
                    )) {
                        val options =
                            FastAssociationOptions(1.0, encoding, blockSize = blockSize, chunkRecords = chunkRecords)
                        val case = "$encoding $kernel workers $workers, block $blockSize, chunk $chunkRecords"
                        val sink = Chunks()
                        withContext(Dispatchers.Default) {
                            fastAssociation(input, options, sink, workers = workers, kernel = kernel)
                        }
                        assertEquals(expected, sink.records, case)
                        assertEquals(sink.all.indices.toList(), sink.all.map { it.sequence }, case)
                        val limit = maxOf(chunkRecords, workers * traits)
                        fun run(marker: Int) = runEnd(marker, markers = 300, options, traits, workers)
                        assertTrue(sink.all.all { it.records.size in 1..limit }, case)
                        for ((chunk, after) in sink.all.zipWithNext()) {
                            val last = chunk.records.last().markerIndex
                            val next = after.records.first().markerIndex
                            assertTrue(last < next, "$case: marker $last in two chunks")
                            if (run(last) == run(next)) assertTrue(chunk.records.size + traits > limit, case)
                        }
                    }
                }
            }
        }
    }

    /** With a threshold that a few pairs reach, one chunk can hold markers from anywhere in a run. */
    @Test
    fun sparseResultsKeepTheirOrder() = runTest(timeout = 5.minutes) {
        val input = panel(markers = 500, traits = 40)
        for (maxP in listOf(0.05, 1e-6)) {
            val expected = fastScan(input, options(maxP, chunkRecords = Int.MAX_VALUE)).records
            assertTrue(expected.isNotEmpty())
            for (kernel in FastKernel.entries) {
                for (workers in listOf(2, 7, 64)) {
                    repeat(3) {
                        val scan = withContext(Dispatchers.Default) { fastScan(input, options(maxP), kernel, workers) }
                        assertEquals(expected, scan.records, "$kernel maxP $maxP workers $workers")
                    }
                }
            }
        }
    }

    @Test
    fun aScanWithoutHitsSendsNothingAndReportsItsProgress() = runTest {
        val input = panel(markers = 300, traits = 9)
        for (kernel in FastKernel.entries) {
            val sink = Chunks()
            val progress = ArrayList<Long>()
            val reporter = ProgressReporter { progress += it.completed }
            val summary =
                fastAssociation(input, options(1e-300, blockSize = 120), sink, reporter, workers = 3, kernel = kernel)
            assertEquals(emptyList(), sink.all)
            assertEquals(listOf(0L, 120L, 240L, 300L), progress)
            assertEquals(fastScan(input, options()).summary.invariantMarkers, summary.invariantMarkers)
        }
    }

    @Test
    fun moreWorkersThanMarkersGiveTheSameRecords() = runTest(timeout = 5.minutes) {
        for (markers in listOf(1, 2, 5, 33)) {
            val input = panel(markers, traits = 3)
            val expected = fastScan(input, options()).records
            for (kernel in FastKernel.entries) {
                val profile = FastScanProfile()
                val scan =
                    withContext(Dispatchers.Default + profile) { fastScan(input, options(), kernel, workers = 64) }
                assertEquals(expected, scan.records, "$markers markers $kernel")
                assertEquals(markers, profile.maxBands, "$markers markers $kernel")
                assertEquals(markers.toLong(), profile.workers.sumOf { it.markers }, "$markers markers $kernel")
            }
        }
    }

    /** While the sink holds a chunk no worker reads on, so results cannot pile up behind a slow report. */
    @Test
    fun workersWaitForASlowSink() = runTest(timeout = 5.minutes) {
        val markers = 420
        val traits = 9
        for (kernel in FastKernel.entries) {
            for (context in listOf(currentCoroutineContext(), Dispatchers.Default)) {
                val read = AtomicInt(0)
                val input = panel(markers, traits).watched { read.incrementAndFetch() }
                val options = options(blockSize = 140, chunkRecords = 50)
                val workers = 2
                assertEquals(5, fastFirstBlockRun(options, traits, workers))
                assertEquals(128, fastRunLength(options, traits, workers))
                val sink = Chunks { chunk ->
                    val before = read.load()
                    delay(5)
                    assertEquals(before, read.load(), "markers read while the sink was busy")
                    // The whole run the chunk is from, and nothing of the next one.
                    val marker = chunk.records.first().markerIndex
                    assertEquals(runEnd(marker, markers, options, traits, workers), before)
                }
                withContext(context) { fastAssociation(input, options, sink, workers = workers, kernel = kernel) }
                assertEquals(markers, read.load())
                // 28 runs of the first block that are a chunk each at most, and four after it that are many.
                assertTrue(sink.all.size > 32, "${sink.all.size} chunks")
            }
        }
    }

    @Test
    fun aFailedWorkerEndsTheScanWithItsError() = runTest(timeout = 5.minutes) {
        val panel = panel(markers = 300, traits = 9)
        val expected = fastScan(panel, options()).records
        for (kernel in FastKernel.entries) {
            for (workers in listOf(1, 2)) {
                val runLength = fastRunLength(options(), traits = 9, workers = workers)
                val input = panel.watched { if (it == 200) error("marker 200 cannot be read") }
                val sink = Chunks()
                val failure = assertFailsWith<IllegalStateException> {
                    withContext(Dispatchers.Default) {
                        fastAssociation(input, options(), sink, workers = workers, kernel = kernel)
                    }
                }
                assertEquals("marker 200 cannot be read", failure.message)
                // The runs before the failed one, whole.
                val whole = 200 / runLength * runLength
                assertEquals(expected.filter { it.markerIndex < whole }, sink.records, "$kernel workers $workers")
            }
        }
    }

    @Test
    fun aFailedSinkEndsTheScanWithItsError() = runTest(timeout = 5.minutes) {
        for (kernel in FastKernel.entries) {
            for (workers in listOf(1, 2)) {
                val read = AtomicInt(0)
                val input = panel(markers = 300, traits = 9).watched { read.incrementAndFetch() }
                val sink = Chunks { if (it.sequence == 3) error("the disk is full") }
                val failure = assertFailsWith<IllegalStateException> {
                    withContext(Dispatchers.Default) {
                        fastAssociation(input, options(), sink, workers = workers, kernel = kernel)
                    }
                }
                assertEquals("the disk is full", failure.message)
                assertEquals(3, sink.all.size)
                assertEquals(
                    fastRunLength(options(), traits = 9, workers = workers),
                    read.load(),
                    "$kernel workers $workers",
                )
            }
        }
    }

    /** One long run: a cancelled scan does not finish it, or even the tile it is in. */
    @Test
    fun aCancelledScanStopsWithinARun() = runTest(timeout = 5.minutes) {
        val panel = panel(markers = 1_000, traits = 9)
        val options = options(chunkRecords = Int.MAX_VALUE)
        for (kernel in FastKernel.entries) {
            for (workers in listOf(1, 4)) {
                for (context in listOf(currentCoroutineContext(), Dispatchers.Default)) {
                    val case = "$kernel workers $workers"
                    val read = AtomicInt(0)
                    val atCancel = AtomicInt(-1)
                    val profile = FastScanProfile()
                    val sink = Chunks()
                    val scan = async(context + profile) {
                        val job = currentCoroutineContext().job
                        val input = panel.watched {
                            if (it == 5) {
                                job.cancel(CancellationException("enough"))
                                atCancel.store(read.load())
                            }
                            read.incrementAndFetch()
                        }
                        fastAssociation(input, options, sink, workers = workers, kernel = kernel)
                    }
                    scan.join()
                    assertTrue(scan.isCancelled, case)
                    assertEquals(emptyList(), sink.all, case)
                    // Each worker may finish coding the tile it has.
                    assertTrue(read.load() - atCancel.load() <= workers * TILE_MARKERS, case)
                    if (context != Dispatchers.Default) {
                        val tested = if (kernel == FastKernel.Reference) 5 * 9L else 0L
                        assertTrue(profile.workers.sumOf { it.tests } <= tested, "$case: tested after it was cancelled")
                    }
                }
            }
        }
    }

    /** Cancelled between two chunks of one run, the scan makes no more of its records. */
    @Test
    fun aScanCancelledBySinkSendsNoMoreChunks() = runTest(timeout = 30.seconds) {
        val input = panel(markers = 300, traits = 9)
        for (kernel in FastKernel.entries) {
            var sent = 0
            val scan = async {
                val job = currentCoroutineContext().job
                val sink = Chunks { if (++sent == 2) job.cancel() }
                fastAssociation(input, options(), sink, workers = 1, kernel = kernel)
            }
            scan.join()
            assertTrue(scan.isCancelled)
            assertEquals(2, sent, "$kernel")
        }
    }
}
