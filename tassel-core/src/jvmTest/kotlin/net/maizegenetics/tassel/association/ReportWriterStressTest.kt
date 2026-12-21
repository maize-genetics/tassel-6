package net.maizegenetics.tassel.association

import kotlinx.coroutines.Dispatchers
import kotlinx.coroutines.TimeoutCancellationException
import kotlinx.coroutines.cancelAndJoin
import kotlinx.coroutines.delay
import kotlinx.coroutines.job
import kotlinx.coroutines.launch
import kotlinx.coroutines.runBlocking
import kotlinx.coroutines.withTimeout
import kotlinx.coroutines.yield
import kotlinx.io.IOException
import java.util.Collections
import java.util.concurrent.ConcurrentLinkedQueue
import java.util.concurrent.atomic.AtomicBoolean
import java.util.concurrent.atomic.AtomicInteger
import kotlin.random.Random
import kotlin.test.Test
import kotlin.test.assertEquals
import kotlin.test.assertTrue
import kotlin.test.fail
import kotlin.time.Duration.Companion.seconds

/**
 * The report writer (tassel-6#280) on the JVM's I/O pool, beside a scan on `Dispatchers.Default`, with a writer that
 * blocks its thread for a random time over each chunk: in many runs that finish, fail on either side, fail to finish,
 * or are cancelled at random times, every row is written once and in order, no more than two chunks are in flight, the
 * stream is never written after it is discarded or by two threads at once, and no job outlives its run. Each run has a
 * deadline, so a deadlock fails the test instead of hanging it.
 */
class ReportWriterStressTest {
    private val provenance = AnalysisProvenance(operation = "glm", version = "test")

    private enum class Ending { Finishes, WriterFails, ScanFails, FinishFails, Cancelled }

    private fun chunks(count: Int, random: Random): List<AssociationChunk> {
        var marker = 0
        return (0 until count).map { sequence ->
            val records = (0 until random.nextInt(6)).map {
                val m = marker++
                AssociationRecord("t", m, "m$m", "1", m, p = random.nextDouble(), status = AssociationStatus.Ok)
            }
            AssociationChunk(sequence, records)
        }
    }

    /** Blocks its thread for up to [maxMicros] over each chunk, and notes whatever a correct writer never does. */
    private class BlockingStream(
        seed: Int,
        private val maxMicros: Int,
        private val failAt: Int?,
        private val failToFinish: Boolean,
    ) : ReportStream {
        override val streamsRecords = true
        override val streamsEffects = true
        override val files = listOf("stress.txt")
        private val random = Random(seed)
        private val busy = AtomicBoolean(false)
        private val discarded = AtomicBoolean(false)
        val written = AtomicInteger(0)
        val records: MutableList<AssociationRecord> = Collections.synchronizedList(ArrayList())
        val wrongs = ConcurrentLinkedQueue<String>()
        val ended = ConcurrentLinkedQueue<String>()

        override suspend fun accept(chunk: AssociationChunk) {
            if (!busy.compareAndSet(false, true)) wrongs += "two threads wrote chunk ${chunk.sequence}"
            if (discarded.get()) wrongs += "chunk ${chunk.sequence} was written after the discard"
            if (chunk.sequence != written.get()) wrongs += "chunk ${chunk.sequence} came after ${written.get()} chunks"
            try {
                val micros = random.nextInt(maxMicros + 1)
                Thread.sleep(micros / 1000L, (micros % 1000) * 1000)
                if (chunk.sequence == failAt) throw IOException("disk full at chunk ${chunk.sequence}")
                records += chunk.records
                written.incrementAndGet()
            } finally {
                busy.set(false)
            }
        }

        override fun finish(provenance: AnalysisProvenance, testing: MultipleTesting?) {
            if (busy.get()) wrongs += "finished while a chunk was being written"
            ended += "finish after ${written.get()}"
            if (failToFinish) throw IOException("cannot move the reports")
        }

        override fun discard() {
            if (busy.get()) wrongs += "discarded while a chunk was being written"
            discarded.set(true)
            ended += "discard"
        }
    }

    @Test
    fun manyRunsOnTheIoPoolEndAsTheyShould() = runBlocking(Dispatchers.Default) {
        val dispatcher = checkNotNull(reportWriterDispatcher())
        val random = Random(280)
        val counts = Ending.entries.associateWith { 0 }.toMutableMap()
        repeat(TRIALS) { trial ->
            val ending = Ending.entries[trial % Ending.entries.size]
            counts[ending] = counts.getValue(ending) + 1
            val chunks = chunks(CHUNKS, random)
            val failAt = random.nextInt(CHUNKS)
            val stream = BlockingStream(
                seed = trial,
                maxMicros = random.nextInt(2_000),
                failAt = failAt.takeIf { ending == Ending.WriterFails },
                failToFinish = ending == Ending.FinishFails,
            )
            val scanMicros = random.nextInt(1_000)
            val scanRandom = Random(trial)
            var scanned = 0
            var mostInFlight = 0
            var started = false
            val collector = AssociationCollector(
                0.5,
                MaxPRule.Glm,
                listOf("t"),
                stream,
                writer = ReportWriter(dispatcher, null),
            )
            val outcome = runCatching {
                withTimeout(DEADLINE) {
                    val run = launch {
                        started = true
                        collector.collect(
                            scan = {
                                for (chunk in chunks) {
                                    val nanos = if (scanMicros > 0) scanRandom.nextInt(scanMicros) * 1000 else 0
                                    if (nanos > 0) Thread.sleep(0, nanos) else yield()
                                    if (ending == Ending.ScanFails && chunk.sequence == failAt) error("the scan failed")
                                    scanned++
                                    mostInFlight = maxOf(mostInFlight, scanned - stream.written.get())
                                    collector.accept(chunk)
                                }
                            },
                            finish = { finish(provenance) },
                        )
                    }
                    if (ending == Ending.Cancelled) {
                        delay(random.nextLong(0, 15))
                        run.cancelAndJoin()
                    }
                }
            }
            val ended = stream.ended.toList()
            val context = "trial $trial, $ending, fail at $failAt: $ended"
            val failure = outcome.exceptionOrNull()
            if (failure is TimeoutCancellationException) fail("$context: the run never ended", failure)
            assertEquals(emptyList(), stream.wrongs.toList(), context)
            assertTrue(mostInFlight <= 2, "$context: $mostInFlight chunks in flight")
            assertTrue(coroutineContext.job.children.none { it.isActive }, "$context: a job outlived its run")
            val finished = listOf("finish after $CHUNKS")
            when (ending) {
                Ending.Finishes -> {
                    assertEquals(null, failure, context)
                    assertEquals(finished, ended, context)
                    val expected = chunks.flatMap { it.records }.filter { MaxPRule.Glm.keeps(it.p, 0.5) }
                    assertEquals(expected, stream.records.toList(), context)
                }
                Ending.WriterFails -> {
                    assertEquals("disk full at chunk $failAt", (failure as? IOException)?.message, context)
                    assertEquals(listOf("discard"), ended, context)
                }
                Ending.ScanFails -> {
                    assertEquals("the scan failed", (failure as? IllegalStateException)?.message, context)
                    assertEquals(listOf("discard"), ended, context)
                }
                Ending.FinishFails -> {
                    assertEquals("cannot move the reports", (failure as? IOException)?.message, context)
                    assertEquals(finished + "discard", ended, context)
                }
                // A run cancelled once it has finished keeps its reports, one cancelled before discards them, and one
                // cancelled before it started never had any.
                Ending.Cancelled -> {
                    assertEquals(null, failure, context)
                    val stopped = ended == finished || ended.lastOrNull() == "discard"
                    assertTrue(if (started) stopped else ended.isEmpty(), context)
                }
            }
        }
        assertTrue(counts.values.all { it > 0 })
    }

    private companion object {
        const val TRIALS = 150
        const val CHUNKS = 20
        val DEADLINE = 30.seconds
    }
}
