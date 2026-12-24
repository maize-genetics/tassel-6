package net.maizegenetics.tassel.association

import kotlinx.coroutines.async
import kotlinx.coroutines.awaitAll
import kotlinx.coroutines.coroutineScope
import kotlinx.coroutines.currentCoroutineContext
import kotlinx.coroutines.ensureActive
import kotlin.concurrent.atomics.AtomicInt
import kotlin.concurrent.atomics.ExperimentalAtomicApi
import kotlin.concurrent.atomics.fetchAndIncrement
import kotlin.coroutines.CoroutineContext

/**
 * `0 until count` in ranges of [size], the last one shorter, which workers take in order until none is left
 * (tassel-6#285). Which worker gets a range depends on their speed, so a result must depend only on the range.
 */
@OptIn(ExperimentalAtomicApi::class)
internal class WorkQueue(private val count: Int, private val size: Int, private val context: CoroutineContext) {
    private val taken = AtomicInt(0)

    /** The next range, or null when none is left. Throws once the run is cancelled ([ensureActive]). */
    fun take(): IntRange? {
        ensureActive()
        val start = taken.fetchAndIncrement().toLong() * size
        if (start >= count) return null
        return start.toInt() until minOf(start + size, count.toLong()).toInt()
    }

    /**
     * Throws a `CancellationException` if the run was cancelled or another of its workers failed. Workers never suspend,
     * so one that spends long on a range calls this as it goes.
     */
    fun ensureActive() = context.ensureActive()
}

/**
 * Runs [work] on up to [workers] coroutines of the caller's dispatcher, which share `0 until count` as a [WorkQueue] of
 * ranges of [size], and returns how many it ran: no more than there are ranges, and one inline. Ends once all have
 * ended; if one fails, the others stop at their next [WorkQueue.ensureActive] and the failure is thrown.
 */
internal suspend fun shareWork(
    count: Int,
    size: Int,
    workers: Int,
    work: (worker: Int, queue: WorkQueue) -> Unit,
): Int {
    val used = minOf(workers, dividedUp(count, size))
    if (used <= 1) {
        work(0, WorkQueue(count, size, currentCoroutineContext()))
        return 1
    }
    coroutineScope {
        val queue = WorkQueue(count, size, coroutineContext)
        List(used) { w -> async { work(w, queue) } }.awaitAll()
    }
    return used
}

/** [count] / [by], rounded up. */
internal fun dividedUp(count: Int, by: Int): Int = ((count.toLong() + by - 1) / by).toInt()
