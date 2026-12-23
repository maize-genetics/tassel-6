package net.maizegenetics.tassel.app.chart

import kotlin.math.floor
import kotlin.math.min

/**
 * The pixel rectangle a plot draws in and the data ranges it shows: x from [xLow] to [xHigh] across [width] pixels,
 * y from 0 at the bottom of [height] pixels to [yHigh], [band] pixels below the top. Screen y grows downward.
 *
 * @property band height in pixels of the strip above [yHigh] for markers that fit the trait exactly ([isExactFit]), or
 *   0, which is no strip, when the plot has none.
 */
class PlotFrame(
    val width: Float,
    val height: Float,
    val xLow: Double,
    val xHigh: Double,
    val yHigh: Double,
    val band: Float = 0f,
) {
    /** Pixels from the left edge for data [x]; a flat range puts everything in the middle. */
    fun pixelX(x: Double): Float = if (xHigh <= xLow) width / 2f else ((x - xLow) / (xHigh - xLow) * width).toFloat()

    /** Pixels from the top edge for data [y]; an exact fit ([isExactFit]) is in the middle of the [band]. */
    fun pixelY(y: Double): Float = when {
        isExactFit(y) -> band / 2f
        yHigh <= 0.0 -> height
        else -> (height - y / yHigh * (height - band)).toFloat()
    }
}

/** Points [selectPoints] looks at between two calls of its `pause`. */
const val SELECT_SLICE: Int = 131_072

/**
 * The indices of the points to draw, in index order: every point whose [y] is at least [cutoff], and of the rest at
 * most one per [cellSize]-pixel square of [frame], the first one in index order.
 *
 * Two points in one 3-pixel square are one dot on screen, so drawing both is work with nothing to show for it, and a
 * million markers on a plot 1,500 pixels wide would otherwise be a million draws. Points at or above [cutoff] are the
 * ones a user hovers and exports ([alwaysDrawnAbove]), so they are never dropped, however many share a square; exact
 * fits, whose [y] is infinite, are always among them. This is [scatterSample]'s rule with that exception, and with a
 * flag per square instead of a hash set so a million points box nothing.
 *
 * [pause] is called every [SELECT_SLICE] points, so a caller on the browser's one thread can let it paint.
 */
suspend fun selectPoints(
    x: DoubleArray,
    y: DoubleArray,
    frame: PlotFrame,
    cutoff: Double,
    cellSize: Float = DEFAULT_SCATTER_CELL,
    pause: suspend () -> Unit = {},
): IntArray {
    require(x.size == y.size) { "${x.size} x values and ${y.size} y values" }
    if (x.isEmpty() || frame.width <= 0f || frame.height <= 0f) return IntArray(0)
    val columns = cells(frame.width, cellSize)
    val rows = cells(frame.height, cellSize)
    val taken = BooleanArray(columns * rows)
    val kept = IntList(min(x.size, columns * rows))
    var start = 0
    while (start < x.size) {
        val end = min(x.size, start + SELECT_SLICE)
        for (index in start until end) {
            if (y[index] >= cutoff) {
                kept.add(index)
                continue
            }
            val column = cell(frame.pixelX(x[index]), cellSize, columns)
            val row = cell(frame.pixelY(y[index]), cellSize, rows)
            val square = row * columns + column
            if (!taken[square]) {
                taken[square] = true
                kept.add(index)
            }
        }
        start = end
        if (start < x.size) pause()
    }
    return kept.toIntArray()
}

private fun cells(pixels: Float, cellSize: Float): Int = (pixels / cellSize).toInt().coerceAtLeast(1)

/** The cell a pixel coordinate falls in; the far edge belongs to the last cell. */
private fun cell(pixel: Float, cellSize: Float, cells: Int): Int =
    floor(pixel / cellSize).toInt().coerceIn(0, cells - 1)

/**
 * Drawn points bucketed by pixel square, to find the one under the pointer without looking at all of them.
 *
 * @param pixelX each drawn point's x in plot pixels.
 * @param pixelY each drawn point's y in plot pixels.
 * @param cellSize side of a bucket; a lookup searches the buckets within its radius.
 */
class PointIndex(
    private val pixelX: FloatArray,
    private val pixelY: FloatArray,
    width: Float,
    height: Float,
    private val cellSize: Float = HOVER_CELL,
) {
    private val columns = cells(width, cellSize)
    private val rows = cells(height, cellSize)

    /** Bucket b holds `members[starts[b] until starts[b + 1]]`, a counting sort of the points by bucket. */
    private val starts = IntArray(columns * rows + 1)
    private val members = IntArray(pixelX.size)

    init {
        require(pixelX.size == pixelY.size) { "${pixelX.size} x values and ${pixelY.size} y values" }
        val bucket = IntArray(pixelX.size) { bucketOf(pixelX[it], pixelY[it]) }
        for (b in bucket) starts[b + 1]++
        for (b in 1 until starts.size) starts[b] += starts[b - 1]
        val next = starts.copyOf()
        for (point in bucket.indices) members[next[bucket[point]]++] = point
    }

    private fun bucketOf(x: Float, y: Float): Int = cell(y, cellSize, rows) * columns + cell(x, cellSize, columns)

    /**
     * The drawn point nearest ([x], [y]) within [radius] pixels, as an index into the arrays this was built from, or
     * -1. Of two at the same distance, the one drawn first.
     */
    fun nearest(x: Float, y: Float, radius: Float = HOVER_RADIUS): Int {
        val reach = (radius / cellSize).toInt() + 1
        val column = floor(x / cellSize).toInt()
        val row = floor(y / cellSize).toInt()
        var best = -1
        var bestDistance = radius * radius
        for (r in (row - reach)..(row + reach)) {
            if (r !in 0 until rows) continue
            for (c in (column - reach)..(column + reach)) {
                if (c !in 0 until columns) continue
                val b = r * columns + c
                for (slot in starts[b] until starts[b + 1]) {
                    val point = members[slot]
                    val dx = pixelX[point] - x
                    val dy = pixelY[point] - y
                    val distance = dx * dx + dy * dy
                    if (distance < bestDistance || (distance == bestDistance && point < best)) {
                        best = point
                        bestDistance = distance
                    }
                }
            }
        }
        return best
    }
}

/** How close the pointer must be to a point to label it, in pixels. */
const val HOVER_RADIUS: Float = 6f

/** Bucket side of a [PointIndex]. */
const val HOVER_CELL: Float = 8f

/** Elements [sortSliced] sorts or merges between two calls of its `pause`. */
const val SORT_SLICE: Int = 65_536

/**
 * Sorts [values] ascending, calling [pause] after every [slice] elements of work, so sorting a million p-values for a
 * QQ plot does not hold the browser's one thread for the whole sort.
 *
 * Runs of [slice] values are sorted in place, then merged pairwise, a pass at a time, into a second array of the same
 * size. NaN is not expected: no point has one. The `-Infinity` of an exact fit sorts first.
 */
suspend fun sortSliced(values: DoubleArray, pause: suspend () -> Unit = {}, slice: Int = SORT_SLICE) {
    require(slice > 0) { "slice $slice" }
    val n = values.size
    var start = 0
    while (start < n) {
        val end = min(n, start + slice)
        values.sort(start, end)
        start = end
        if (start < n) pause()
    }
    if (n <= slice) return
    var source = values
    var target = DoubleArray(n)
    var run = slice
    while (run < n) {
        var low = 0
        while (low < n) {
            val merge = Merge(source, target, low, min(n, low + run), min(n, low + 2 * run))
            while (!merge.step(slice)) pause()
            pause()
            low = merge.high
        }
        val swap = source
        source = target
        target = swap
        run *= 2
    }
    if (source !== values) source.copyInto(values)
}

/** One merge of `source[low, middle)` and `source[middle, high)` into `target[low, high)`, a budget at a time. */
private class Merge(
    private val source: DoubleArray,
    private val target: DoubleArray,
    low: Int,
    private val middle: Int,
    val high: Int,
) {
    private var left = low
    private var right = middle
    private var out = low

    /** Writes up to [budget] values; true when the merge is done. */
    fun step(budget: Int): Boolean {
        val stop = min(high, out + budget)
        while (out < stop) {
            target[out++] = if (right >= high || (left < middle && source[left] <= source[right])) {
                source[left++]
            } else {
                source[right++]
            }
        }
        return out == high
    }
}

/** A growable list of ints, so collecting a million indices boxes none of them. */
internal class IntList(capacity: Int = 16) {
    private var values = IntArray(capacity.coerceAtLeast(1))

    var size: Int = 0
        private set

    fun add(value: Int) {
        if (size == values.size) values = values.copyOf(values.size * 2)
        values[size++] = value
    }

    fun toIntArray(): IntArray = values.copyOf(size)
}
