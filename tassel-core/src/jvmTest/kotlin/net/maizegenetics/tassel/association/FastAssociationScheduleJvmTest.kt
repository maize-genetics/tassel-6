package net.maizegenetics.tassel.association

import kotlinx.coroutines.Dispatchers
import kotlinx.coroutines.runBlocking
import kotlinx.coroutines.withContext
import net.maizegenetics.tassel.join.JoinType
import java.util.concurrent.CountDownLatch
import java.util.concurrent.TimeUnit
import java.util.concurrent.atomic.AtomicInteger
import kotlin.test.Test
import kotlin.test.assertEquals
import kotlin.test.assertTrue

/** The `fast-association` schedule (tassel-6#285) on real threads, held up so that tiles end in a known order. */
class FastAssociationScheduleJvmTest {
    private val traits = 9
    private val markers = 200
    private val panel = FastDesign(seed = 286, markers = markers, traits = traits).input(JoinType.intersect)
    private val options = FastAssociationOptions(1.0, chunkRecords = 1)

    private fun scan(input: FastAssociationData, kernel: FastKernel, workers: Int) = runBlocking {
        withContext(Dispatchers.Default) { fastScan(input, options, kernel, workers) }
    }

    /** The first tile of a run ends after every other marker of the run has been read, and still comes first. */
    @Test
    fun recordsAreInOrderWhenTheFirstTileEndsLast() {
        val expected = runBlocking { fastScan(panel, options) }.records
        for (kernel in FastKernel.entries) {
            // Markers of the first run the worker with marker 0 does not have.
            val others = fastRunLength(options, traits, workers = 2) - TILE_MARKERS
            val waiting = CountDownLatch(others)
            var held = false
            val input = panel.watched { site ->
                if (site == 0) held = waiting.await(60, TimeUnit.SECONDS)
                if (site >= TILE_MARKERS) waiting.countDown()
            }
            assertEquals(expected, scan(input, kernel, workers = 2).records, "$kernel")
            assertTrue(held, "$kernel: the other worker did not take the rest of the run")
        }
    }

    /** `maxThreads` holds: no more than [workers] markers are ever read at once, with records made in between. */
    @Test
    fun noMoreWorkersThanAsked() {
        for (kernel in FastKernel.entries) {
            for (workers in listOf(1, 2, 3)) {
                val reading = AtomicInteger()
                val most = AtomicInteger()
                val input = panel.watched {
                    most.accumulateAndGet(reading.incrementAndGet(), ::maxOf)
                    Thread.sleep(1)
                    reading.decrementAndGet()
                }
                scan(input, kernel, workers)
                assertTrue(most.get() <= workers, "$kernel: ${most.get()} at once with $workers workers")
            }
        }
    }
}
