package net.maizegenetics.tassel.association

import kotlinx.coroutines.CancellationException
import kotlinx.coroutines.Dispatchers
import kotlinx.coroutines.cancelAndJoin
import kotlinx.coroutines.currentCoroutineContext
import kotlinx.coroutines.job
import kotlinx.coroutines.launch
import kotlinx.coroutines.test.runTest
import kotlinx.coroutines.withContext
import kotlin.concurrent.atomics.AtomicInt
import kotlin.concurrent.atomics.AtomicIntArray
import kotlin.concurrent.atomics.ExperimentalAtomicApi
import kotlin.concurrent.atomics.decrementAndFetch
import kotlin.concurrent.atomics.incrementAndFetch
import kotlin.test.Test
import kotlin.test.assertEquals
import kotlin.test.assertFailsWith
import kotlin.test.assertNull
import kotlin.test.assertTrue

/** [shareWork] (tassel-6#285), on the test's one thread and on `Dispatchers.Default`, which has several but on wasmJs. */
@OptIn(ExperimentalAtomicApi::class)
class WorkQueueTest {
    @Test
    fun everyItemIsTakenOnceByAWorkerThatWasStarted() = runTest {
        for (count in listOf(1, 2, 7, 64, 1_000)) {
            for (size in listOf(1, 3, 32, 5_000)) {
                for (workers in listOf(1, 2, 7, 64)) {
                    val case = "$count by $size, $workers workers"
                    val expected = minOf(workers, (count + size - 1) / size)
                    for (context in listOf(currentCoroutineContext(), Dispatchers.Default)) {
                        val taken = AtomicIntArray(count)
                        val started = AtomicIntArray(workers)
                        val used = withContext(context) {
                            shareWork(count, size, workers) { worker, queue ->
                                started.fetchAndAddAt(worker, 1)
                                while (true) {
                                    val range = queue.take() ?: break
                                    assertTrue(range.first % size == 0 && range.last - range.first < size, case)
                                    for (i in range) taken.fetchAndAddAt(i, 1)
                                }
                                assertNull(queue.take(), case)
                            }
                        }
                        assertEquals(expected, used, case)
                        assertEquals(List(count) { 1 }, List(count) { taken.loadAt(it) }, case)
                        assertEquals(
                            List(workers) {
                                if (it <
                                    expected
                                ) {
                                    1
                                } else {
                                    0
                                }
                            },
                            List(workers) { started.loadAt(it) },
                            case,
                        )
                    }
                }
            }
        }
    }

    @Test
    fun rangesAreCountedWithoutOverflow() {
        assertEquals(1, dividedUp(32, 32))
        assertEquals(2, dividedUp(33, 32))
        assertEquals(1 shl 30, dividedUp(Int.MAX_VALUE, 2))
        assertEquals(1, dividedUp(5, Int.MAX_VALUE))
    }

    @Test
    fun noMoreThanTheGivenWorkersRunAtOnce() = runTest {
        for (workers in listOf(1, 2, 3)) {
            val running = AtomicInt(0)
            val most = AtomicIntArray(200)
            withContext(Dispatchers.Default) {
                shareWork(200, 1, workers) { _, queue ->
                    running.incrementAndFetch()
                    while (true) {
                        val item = queue.take() ?: break
                        most.storeAt(item.first, running.load())
                    }
                    running.decrementAndFetch()
                }
            }
            assertTrue((0 until 200).all { most.loadAt(it) in 1..workers }, "$workers workers")
            assertEquals(0, running.load())
        }
    }

    @Test
    fun aFailureStopsTheOthersAndIsThrown() = runTest {
        for (context in listOf(currentCoroutineContext(), Dispatchers.Default)) {
            for (workers in listOf(1, 4)) {
                val afterwards = AtomicInt(0)
                val failed = AtomicInt(0)
                val error = assertFailsWith<IllegalStateException> {
                    withContext(context) {
                        shareWork(Int.MAX_VALUE, 2, workers) { _, queue ->
                            while (true) {
                                val item = queue.take() ?: break
                                if (failed.load() > 0) afterwards.incrementAndFetch()
                                if (item.first == 10) {
                                    failed.store(1)
                                    error("item 10")
                                }
                            }
                        }
                    }
                }
                // Reaching this at all means the queue of two billion was not worked off.
                assertEquals("item 10", error.message)
                if (workers == 1) assertEquals(0, afterwards.load())
            }
        }
    }

    @Test
    fun cancellationStopsAWorkerWithinARange() = runTest {
        for (workers in listOf(1, 3)) {
            var steps = 0
            val scan = launch {
                shareWork(1_000, 1_000 / workers, workers) { _, queue ->
                    val range = checkNotNull(queue.take())
                    for (i in range) {
                        queue.ensureActive()
                        steps++
                        if (i == 4) this@launch.coroutineContext.job.cancel(CancellationException("enough"))
                    }
                }
            }
            scan.join()
            assertTrue(scan.isCancelled)
            assertEquals(5, steps, "$workers workers")
            scan.cancelAndJoin()
        }
    }
}
