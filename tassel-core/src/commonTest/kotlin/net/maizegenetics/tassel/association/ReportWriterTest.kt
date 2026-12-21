package net.maizegenetics.tassel.association

import kotlinx.coroutines.CancellationException
import kotlinx.coroutines.CoroutineDispatcher
import kotlinx.coroutines.CoroutineStart
import kotlinx.coroutines.Dispatchers
import kotlinx.coroutines.Runnable
import kotlinx.coroutines.cancelAndJoin
import kotlinx.coroutines.delay
import kotlinx.coroutines.flow.MutableStateFlow
import kotlinx.coroutines.flow.first
import kotlinx.coroutines.flow.update
import kotlinx.coroutines.job
import kotlinx.coroutines.launch
import kotlinx.coroutines.test.StandardTestDispatcher
import kotlinx.coroutines.test.TestScope
import kotlinx.coroutines.test.advanceTimeBy
import kotlinx.coroutines.test.currentTime
import kotlinx.coroutines.test.runTest
import kotlin.coroutines.CoroutineContext
import kotlin.random.Random
import kotlin.test.Test
import kotlin.test.assertEquals
import kotlin.test.assertFailsWith
import kotlin.test.assertFalse
import kotlin.test.assertTrue

/**
 * Overlapped report writing for the tests (tassel-6#280): the platform's report writer where it has one, the JVM's I/O
 * pool, and `Dispatchers.Default` on wasmJs and Native, so their tests take the overlapped path as well.
 */
internal val overlappedWriting: ReportWriting =
    ReportWriting.overlapped(reportWriterDispatcher() ?: Dispatchers.Default)

/**
 * [base], counting the tasks it was given that have not yet run to the end, so a test can wait until a report writer on
 * it has written every chunk it was given ([idle]) (tassel-6#280).
 */
internal class WatchedDispatcher(private val base: CoroutineDispatcher) : CoroutineDispatcher() {
    private val pending = MutableStateFlow(0)

    override fun isDispatchNeeded(context: CoroutineContext): Boolean = base.isDispatchNeeded(context)

    override fun dispatch(context: CoroutineContext, block: Runnable) {
        pending.update { it + 1 }
        base.dispatch(
            context,
            Runnable {
                try {
                    block.run()
                } finally {
                    pending.update { it - 1 }
                }
            },
        )
    }

    /** Suspends until every task given to this dispatcher has run: a writer on it waits for a chunk, or has stopped. */
    suspend fun idle() {
        pending.first { it == 0 }
    }
}

/**
 * The report writer that writes beside a scan (tassel-6#280), with a stream that takes virtual time over each chunk,
 * and a scan that does too: every row reaches the stream once and in order, no more than two chunks are in flight, and
 * a failure or cancellation on either side stops both before the run deletes its reports. The writer here runs on the
 * test's scheduler, so every interleaving is the same on every run; `ReportWriterStressTest` (jvmTest) runs it on the
 * JVM's I/O pool.
 */
class ReportWriterTest {
    private val provenance = AnalysisProvenance(operation = "glm", version = "test")

    /** Chunks of 0 to 6 markers of two traits, each marker with a p-value, so `maxP` drops some of them. */
    private fun chunks(count: Int, seed: Int = 280): List<AssociationChunk> {
        val random = Random(seed)
        var marker = 0
        return (0 until count).map { sequence ->
            val markers = (marker until marker + random.nextInt(7)).also { marker = it.last + 1 }
            val records = listOf("t1", "t2").flatMap { trait ->
                markers.map { m ->
                    AssociationRecord(trait, m, "m$m", "1", m, p = random.nextDouble(), status = AssociationStatus.Ok)
                }
            }
            AssociationChunk(sequence, records)
        }
    }

    /**
     * A report stream that keeps the records it writes and what happens to it, as [events], and takes [writeMillis] of
     * virtual time over each chunk. It fails while it writes chunk [failAt], or while it finishes if [failToFinish].
     */
    private class KeptStream(
        private val writeMillis: (Int) -> Long = { 0 },
        private val failAt: Int? = null,
        private val failToFinish: Boolean = false,
        private val profile: () -> AssociationProfile? = { null },
    ) : ReportStream {
        override val streamsRecords = true
        override val streamsEffects = true
        override val files = listOf("kept.txt")
        val events = ArrayList<String>()
        val records = ArrayList<AssociationRecord>()
        var written = 0

        override suspend fun accept(chunk: AssociationChunk) {
            events += "write ${chunk.sequence}"
            try {
                profile().stage(AssociationStage.Write) { delay(writeMillis(chunk.sequence)) }
                check(chunk.sequence != failAt) { "disk full at chunk ${chunk.sequence}" }
            } catch (e: CancellationException) {
                events += "stopped ${chunk.sequence}"
                throw e
            }
            records += chunk.records
            written++
            events += "wrote ${chunk.sequence}"
        }

        override fun finish(provenance: AnalysisProvenance, testing: MultipleTesting?) {
            events += "finish after $written"
            check(!failToFinish) { "cannot move the reports" }
        }

        override fun discard() {
            events += "discard"
        }
    }

    /** What a run saw: how many chunks it had built, and the most that were built but not yet written at once. */
    private class Scanned {
        var chunks = 0
        var mostInFlight = 0
    }

    /**
     * Runs a scan of [chunks] that takes [scanMillis] of virtual time over each chunk and fails before chunk [failAt],
     * into [stream], with a report writer beside it on the test's scheduler when [overlapped].
     */
    private suspend fun TestScope.run(
        stream: KeptStream,
        overlapped: Boolean,
        chunks: List<AssociationChunk> = chunks(40),
        scanMillis: (Int) -> Long = { 1 },
        failAt: Int? = null,
        profile: AssociationProfile? = null,
        writer: ReportWriter? = if (overlapped) ReportWriter(StandardTestDispatcher(testScheduler), profile) else null,
        scanned: Scanned = Scanned(),
    ): AssociationTable {
        val traits = listOf("t1", "t2")
        val collector = AssociationCollector(0.5, MaxPRule.Glm, traits, stream, profile = profile, writer = writer)
        return collector.collect(
            scan = {
                for (chunk in chunks) {
                    delay(scanMillis(chunk.sequence))
                    check(chunk.sequence != failAt) { "the scan failed at chunk ${chunk.sequence}" }
                    scanned.chunks++
                    scanned.mostInFlight = maxOf(scanned.mostInFlight, scanned.chunks - stream.written)
                    collector.accept(chunk)
                }
            },
            finish = { finish(provenance) },
        )
    }

    private fun TestScope.assertNoJobLeft() =
        assertTrue(coroutineContext.job.children.none { it.isActive }, "a job outlived its run")

    @Test
    fun aSlowWriterWritesEveryRowOnceInOrderAndThenFinishes() = runTest {
        val chunks = chunks(60)
        val synchronous = KeptStream()
        val expected = run(synchronous, overlapped = false, chunks)
        val random = Random(7)
        val delays = List(chunks.size) { random.nextLong(0, 9) }
        val overlapped = KeptStream(writeMillis = { delays[it] })
        val table = run(overlapped, overlapped = true, chunks, scanMillis = { delays[(it * 7) % delays.size] / 2 })
        assertNoJobLeft()

        assertTrue(synchronous.records.isNotEmpty())
        assertTrue(synchronous.records.size < chunks.sumOf { it.records.size }, "maxP dropped nothing")
        assertEquals(synchronous.records, overlapped.records)
        assertEquals(chunks.indices.flatMap { listOf("write $it", "wrote $it") } + "finish after 60", overlapped.events)
        assertEquals(expected.summary, table.summary)
        assertEquals(expected.files, table.files)
    }

    @Test
    fun noMoreThanTwoChunksAreInFlightAndTheScanGoesOnWhileTheWriterWrites() = runTest {
        val synchronous = Scanned()
        val start = currentTime
        run(KeptStream(writeMillis = { 3 }), overlapped = false, scanned = synchronous)
        val synchronousMillis = currentTime - start
        val overlapped = Scanned()
        run(KeptStream(writeMillis = { 3 }), overlapped = true, scanned = overlapped)
        val overlappedMillis = currentTime - start - synchronousMillis

        assertEquals(40, synchronous.chunks)
        assertEquals(1, synchronous.mostInFlight)
        assertEquals(40, overlapped.chunks)
        assertEquals(2, overlapped.mostInFlight)
        // 40 chunks of 1 ms of scan and 3 ms of writing: one after the other, and then side by side.
        assertEquals(160, synchronousMillis)
        assertEquals(121, overlappedMillis)
    }

    @Test
    fun cancellingARunThatWaitsForItsWriterStopsTheWriterBeforeItDiscards() = runTest {
        val stream = KeptStream(writeMillis = { 100 })
        val scanned = Scanned()
        val run = launch { run(stream, overlapped = true, scanned = scanned) }
        // The writer takes chunk 0 at 1 ms and chunk 1 at 101 ms; the scan built chunk 2 at 102 ms and waits for it.
        advanceTimeBy(150)
        assertEquals(3, scanned.chunks)
        assertEquals(listOf("write 0", "wrote 0", "write 1"), stream.events)
        run.cancelAndJoin()
        assertEquals(listOf("write 0", "wrote 0", "write 1", "stopped 1", "discard"), stream.events)
        assertNoJobLeft()
    }

    @Test
    fun aRunCancelledBeforeItsWriterHasStartedStopsTheWriterBeforeItDiscards() = runTest {
        val stream = KeptStream()
        val scanned = Scanned()
        val run = launch(start = CoroutineStart.UNDISPATCHED) {
            run(stream, overlapped = true, scanMillis = { 0 }, scanned = scanned)
        }
        // The scan has handed chunk 0 over, and waits for the writer, which has not run at all.
        assertEquals(1, scanned.chunks)
        run.cancelAndJoin()
        assertEquals(listOf("discard"), stream.events)
        assertNoJobLeft()
    }

    @Test
    fun aWriterThatFailsStopsTheScanAndTheRunFailsWithItsError() = runTest {
        val stream = KeptStream(writeMillis = { 10 }, failAt = 3)
        val scanned = Scanned()
        val failure = assertFailsWith<IllegalStateException> { run(stream, overlapped = true, scanned = scanned) }
        assertEquals("disk full at chunk 3", failure.message)
        // The scan had built chunk 4, and stopped while it waited for the writer to take it.
        assertEquals(5, scanned.chunks)
        assertEquals((0..2).flatMap { listOf("write $it", "wrote $it") } + listOf("write 3", "discard"), stream.events)
        assertNoJobLeft()
    }

    @Test
    fun aScanThatFailsWhileTheWriterWritesStopsTheWriterAndTheRunFailsWithItsError() = runTest {
        val stream = KeptStream(writeMillis = { 50 })
        val failure = assertFailsWith<IllegalStateException> { run(stream, overlapped = true, failAt = 3) }
        assertEquals("the scan failed at chunk 3", failure.message)
        // The writer took chunk 2 at 101 ms, and was writing it when the scan failed at 102 ms.
        val written = (0..1).flatMap { listOf("write $it", "wrote $it") }
        assertEquals(written + listOf("write 2", "stopped 2", "discard"), stream.events)
        assertNoJobLeft()
    }

    @Test
    fun aRunThatFailsToFinishItsReportsDiscardsThemOnBothPaths() = runTest {
        for (overlapped in listOf(false, true)) {
            val stream = KeptStream(writeMillis = { 2 }, failToFinish = true)
            val failure = assertFailsWith<IllegalStateException> { run(stream, overlapped, chunks(10)) }
            assertEquals("cannot move the reports", failure.message)
            val written = (0 until 10).flatMap { listOf("write $it", "wrote $it") }
            assertEquals(written + listOf("finish after 10", "discard"), stream.events, "overlapped: $overlapped")
            assertNoJobLeft()
        }
    }

    @Test
    fun aWriterTakesChunksOnlyOnceItHasStarted() = runTest {
        val writer = ReportWriter(StandardTestDispatcher(testScheduler), null)
        assertFailsWith<IllegalStateException> { writer.accept(AssociationChunk(0, emptyList())) }
        assertFailsWith<IllegalStateException> { writer.finish {} }
    }

    @Test
    fun aWriterIsStartedOnce() = runTest {
        val writer = ReportWriter(StandardTestDispatcher(testScheduler), null)
        run(KeptStream(), overlapped = true, writer = writer)
        assertFailsWith<IllegalStateException> { writer.start(this, KeptStream()) }
    }

    @Test
    fun aProfiledRunCountsItsWaitsAndTheWritersStagesApart() = runTest {
        val profile = AssociationProfile()
        val writer = ReportWriter(StandardTestDispatcher(testScheduler), profile)
        val stream = KeptStream(writeMillis = { 3 }, profile = { writer.streamProfile })
        run(stream, overlapped = true, profile = profile, writer = writer)
        assertEquals(0, profile.calls(AssociationStage.Write))
        assertEquals(40, profile.writerCalls(AssociationStage.Write))
        // A wait for each chunk handed over, and one at the end for the last chunk and the stream's finish.
        assertEquals(41, profile.calls(AssociationStage.Wait))
        // One for each chunk, and one for checking that none is missing.
        assertEquals(41, profile.calls(AssociationStage.Collect))

        val tsv = StringBuilder().also { profile.writeTsv(it) }.lines()
        assertTrue(tsv.any { it.startsWith("wait\tstage\t") })
        val writes = tsv.single { it.startsWith("writer_write\t") }.split('\t')
        assertEquals(listOf("writer", "40"), listOf(writes[1], writes[3]))
        assertFalse(tsv.any { it.startsWith("writer_collect") })
    }
}
