package net.maizegenetics.tassel.association

import kotlin.coroutines.Continuation
import kotlin.coroutines.EmptyCoroutineContext
import kotlin.coroutines.startCoroutine

/*
 * Primitive columns that grow a segment at a time. A segment is allocated when the previous one fills and nothing is
 * ever copied, so growing a column never needs twice its memory, and a row costs exactly its cells.
 */

internal const val COLUMN_SEGMENT_SHIFT = 13
private const val SEGMENT_SIZE = 1 shl COLUMN_SEGMENT_SHIFT
private const val SEGMENT_MASK = SEGMENT_SIZE - 1

internal class DoubleColumn {
    private val segments = ArrayList<DoubleArray>()
    var size = 0
        private set

    fun add(value: Double) {
        val offset = size and SEGMENT_MASK
        if (offset == 0) segments.add(DoubleArray(SEGMENT_SIZE))
        segments[segments.size - 1][offset] = value
        size++
    }

    operator fun get(index: Int): Double = segments[index ushr COLUMN_SEGMENT_SHIFT][index and SEGMENT_MASK]

    operator fun set(index: Int, value: Double) {
        require(index in 0 until size) { "Cell $index of $size" }
        segments[index ushr COLUMN_SEGMENT_SHIFT][index and SEGMENT_MASK] = value
    }

    fun toArray(): DoubleArray = DoubleArray(size) { get(it) }

    fun seal() {
        val used = size and SEGMENT_MASK
        if (used != 0) segments[segments.size - 1] = segments[segments.size - 1].copyOf(used)
    }

    val bytes: Long get() = segments.sumOf { it.size.toLong() * Double.SIZE_BYTES }
}

internal class IntColumn {
    private val segments = ArrayList<IntArray>()
    var size = 0
        private set

    fun add(value: Int) {
        val offset = size and SEGMENT_MASK
        if (offset == 0) segments.add(IntArray(SEGMENT_SIZE))
        segments[segments.size - 1][offset] = value
        size++
    }

    operator fun get(index: Int): Int = segments[index ushr COLUMN_SEGMENT_SHIFT][index and SEGMENT_MASK]

    fun seal() {
        val used = size and SEGMENT_MASK
        if (used != 0) segments[segments.size - 1] = segments[segments.size - 1].copyOf(used)
    }

    val bytes: Long get() = segments.sumOf { it.size.toLong() * Int.SIZE_BYTES }
}

internal class ByteColumn {
    private val segments = ArrayList<ByteArray>()
    var size = 0
        private set

    fun add(value: Int) {
        val offset = size and SEGMENT_MASK
        if (offset == 0) segments.add(ByteArray(SEGMENT_SIZE))
        segments[segments.size - 1][offset] = value.toByte()
        size++
    }

    operator fun get(index: Int): Int = segments[index ushr COLUMN_SEGMENT_SHIFT][index and SEGMENT_MASK].toInt()

    fun seal() {
        val used = size and SEGMENT_MASK
        if (used != 0) segments[segments.size - 1] = segments[segments.size - 1].copyOf(used)
    }

    val bytes: Long get() = segments.sumOf { it.size.toLong() }
}

/** Each distinct string once, numbered in order of first use; the empty string is always 0. */
internal class StringDictionary {
    private val codes = HashMap<String, Int>()
    private val values = ArrayList<String>()

    init {
        code("")
    }

    fun code(value: String): Int = codes.getOrPut(value) {
        values.add(value)
        values.size - 1
    }

    operator fun get(code: Int): String = values[code]

    val size: Int get() = values.size

    /** A JVM-style estimate of the strings' memory: 48 bytes of object and map overhead plus two per character. */
    val estimatedBytes: Long get() = values.sumOf { 48L + 2L * it.length }
}

/**
 * Distinct codes in order of first appearance, noted one at a time. A code is an index into a [StringDictionary], so a
 * flag per code answers "seen?" without boxing, at one byte per code up to the largest code noted.
 */
internal class FirstSeen {
    private var seen = BooleanArray(16)
    private val order = ArrayList<Int>()

    val codes: List<Int> get() = order

    fun note(code: Int) {
        if (code >= seen.size) seen = seen.copyOf(maxOf(code + 1, seen.size * 2))
        if (!seen[code]) {
            seen[code] = true
            order.add(code)
        }
    }
}

/**
 * Rows a pass over a result reads between pauses (tassel-6#242), as [PLOT_POINTS_SLICE] is for the plots' points. A
 * pass that reads a few cells per row covers this many in a few milliseconds in the browser. At a quarter of this,
 * indexing a two-million-record report took 756 ms in Chromium, most of it the 120 pauses rather than the rows; at
 * this size it took 252 ms in 28 slices.
 */
internal const val ROW_SLICE: Int = 262_144

/** Calls [visit] with `0 until count`, and [pause] before each [ROW_SLICE]th index after the first. */
internal suspend inline fun forEachSliced(count: Int, pause: suspend () -> Unit, visit: (Int) -> Unit) {
    for (index in 0 until count) {
        if (index > 0 && index % ROW_SLICE == 0) pause()
        visit(index)
    }
}

/**
 * Runs [block] on this thread and returns its value, for a sliced pass whose pause does nothing: a caller that cannot
 * suspend gets the same pass in one piece.
 *
 * @throws IllegalStateException if [block] suspends after all.
 */
internal fun <T> runUnpaused(block: suspend () -> T): T {
    var outcome: Result<T>? = null
    block.startCoroutine(Continuation(EmptyCoroutineContext) { outcome = it })
    return checkNotNull(outcome) { "runUnpaused: the block suspended" }.getOrThrow()
}
