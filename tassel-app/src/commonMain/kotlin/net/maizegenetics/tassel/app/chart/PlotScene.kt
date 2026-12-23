package net.maizegenetics.tassel.app.chart

import kotlin.math.max
import kotlin.math.min

/**
 * One plot at one size, ready to draw: the frame, the axes, the lines, and the points to draw in pixels. The canvas
 * and the SVG export both draw a scene, so an exported plot is the one on screen.
 *
 * @property points the drawn points, as indices into the plot's own arrays (a trait's points for a Manhattan plot,
 *   ranks for a QQ plot), in drawing order.
 * @property pixelX each drawn point's x, in pixels from the drawing area's left edge.
 * @property pixelY each drawn point's y, in pixels from the drawing area's top edge.
 * @property colorIndex each drawn point's color, an index into [net.maizegenetics.tassel.app.theme.PlotColors.points].
 * @property exactFit whether each drawn point is a marker that fits the trait exactly ([isExactFit]), drawn as an upward
 *   triangle ([exactFitTriangle]) in the frame's band and labeled [EXACT_FIT_TICK] on the y axis, not as a dot.
 * @property xTicks x axis labels and where they go, in data units.
 * @property yTicks y axis ticks, in data units, labeled with [yDigits] decimals.
 * @property lines lines over the points, in data units.
 */
class PlotScene(
    val frame: PlotFrame,
    val points: IntArray,
    val pixelX: FloatArray,
    val pixelY: FloatArray,
    val colorIndex: ByteArray,
    val exactFit: BooleanArray,
    val xTicks: List<Tick>,
    val yTicks: DoubleArray,
    val yDigits: Int,
    val lines: List<PlotLine>,
) {
    val size: Int get() = points.size
}

/** The y axis label of the band of exact fits. */
internal const val EXACT_FIT_TICK = "p = 0"

/**
 * Height of the band of exact fits, in dp on screen and in pixels in an export: room for its label to clear the top
 * tick's.
 */
internal const val EXACT_FIT_BAND = 24f

/** How far an exact fit's triangle reaches from its center, in point radii, so it stands out among the dots. */
internal const val EXACT_FIT_REACH = 2f

/**
 * The corners of the upward triangle for an exact fit centered at ([x], [y]), for points of [radius]: the top, then the
 * bottom right, then the bottom left, as x and y in turn.
 */
internal fun exactFitTriangle(x: Float, y: Float, radius: Float): FloatArray {
    val reach = EXACT_FIT_REACH * radius
    val half = reach * HALF_SQRT_3
    return floatArrayOf(x, y - reach, x + half, y + reach / 2f, x - half, y + reach / 2f)
}

/** Half the side of an equilateral triangle whose corners are 1 from its center. */
private const val HALF_SQRT_3 = 0.8660254f

/** The band for a plot [height] pixels high: [wanted] pixels, or less on a plot too low for it; 0 without exact fits. */
private fun bandHeight(anyExactFit: Boolean, wanted: Float, height: Float): Float =
    if (anyExactFit) min(wanted, height / 4f) else 0f

/** A label on an axis at [at], in data units. */
data class Tick(val at: Double, val label: String)

/** A straight line from ([x1], [y1]) to ([x2], [y2]) in data units, with an optional [label] at its right end. */
data class PlotLine(
    val x1: Double,
    val y1: Double,
    val x2: Double,
    val y2: Double,
    val dashed: Boolean,
    val label: String? = null,
)

/**
 * A Manhattan plot of [points] in a [width] by [height] pixel drawing area: every chromosome along x ([layout]),
 * `-log10 p` on y up to a round tick past the highest finite point and the Bonferroni line, which is drawn when the
 * points are every test. Points are chosen by [selectPoints] with cells of [cellSize] pixels. Markers that fit the trait
 * exactly, `p = 0`, are at their own x in a band [exactFitBand] pixels high above the top tick, which a plot without any
 * does not have (tassel-6#325).
 */
suspend fun manhattanScene(
    points: TraitPoints,
    layout: ManhattanLayout,
    width: Float,
    height: Float,
    cellSize: Float,
    exactFitBand: Float,
    pause: suspend () -> Unit = {},
): PlotScene {
    val line = if (points.complete && points.size > 0) bonferroniLine(points.size) else Double.NaN
    val highest = highestFinite(points.minusLog10P)
    val yTicks = ticks(HEADROOM * if (line.isNaN()) highest else max(highest, line))
    val frame = PlotFrame(
        width = width,
        height = height,
        xLow = -layout.gap / 2.0,
        xHigh = layout.length + layout.gap / 2.0,
        yHigh = yTicks.last(),
        band = bandHeight(points.minusLog10P.any(::isExactFit), exactFitBand, height),
    )
    val cutoff = if (points.size > 0) alwaysDrawnAbove(points.size) else 0.0
    val drawn = selectPoints(layout.x, points.minusLog10P, frame, cutoff, cellSize, pause)
    val palette = PALETTE_SIZE
    return PlotScene(
        frame = frame,
        points = drawn,
        pixelX = FloatArray(drawn.size) { frame.pixelX(layout.x[drawn[it]]) },
        pixelY = FloatArray(drawn.size) { frame.pixelY(points.minusLog10P[drawn[it]]) },
        colorIndex = ByteArray(drawn.size) { (points.chromosome[drawn[it]] % palette).toByte() },
        exactFit = BooleanArray(drawn.size) { isExactFit(points.minusLog10P[drawn[it]]) },
        xTicks = layout.chromosomes.mapIndexed { index, name -> Tick(layout.center(index), name) },
        yTicks = yTicks,
        yDigits = tickDigits(yTicks[1] - yTicks[0]),
        lines = if (line.isNaN()) {
            emptyList()
        } else {
            listOf(PlotLine(frame.xLow, line, frame.xHigh, line, dashed = true, label = "Bonferroni"))
        },
    )
}

/**
 * A QQ plot of [qq] in a [width] by [height] pixel drawing area: expected `-log10 p` on x, observed on y, each up to a
 * round tick, with the `y = x` line. The number of points sets the cutoff above which every point is drawn
 * ([alwaysDrawnAbove]). Exact fits are at their expected values, the highest, in a band above the top tick, as in
 * [manhattanScene].
 */
suspend fun qqScene(
    qq: QqPoints,
    width: Float,
    height: Float,
    cellSize: Float,
    exactFitBand: Float,
    pause: suspend () -> Unit = {},
): PlotScene {
    val highestExpected = qq.expected.firstOrNull() ?: 0.0
    val highestObserved = highestFinite(qq.observed)
    val xTicks = ticks(highestExpected)
    // y reaches at least as far as x, so the reference line runs corner to corner when nothing is inflated.
    val yTicks = ticks(max(HEADROOM * highestObserved, xTicks.last()))
    val frame = PlotFrame(
        width = width,
        height = height,
        xLow = 0.0,
        xHigh = xTicks.last(),
        yHigh = yTicks.last(),
        band = bandHeight(qq.observed.any(::isExactFit), exactFitBand, height),
    )
    val cutoff = if (qq.size > 0) alwaysDrawnAbove(qq.size) else 0.0
    val drawn = selectPoints(qq.expected, qq.observed, frame, cutoff, cellSize, pause)
    val reach = min(frame.xHigh, frame.yHigh)
    val xDigits = tickDigits(xTicks[1] - xTicks[0])
    return PlotScene(
        frame = frame,
        points = drawn,
        pixelX = FloatArray(drawn.size) { frame.pixelX(qq.expected[drawn[it]]) },
        pixelY = FloatArray(drawn.size) { frame.pixelY(qq.observed[drawn[it]]) },
        colorIndex = ByteArray(drawn.size),
        exactFit = BooleanArray(drawn.size) { isExactFit(qq.observed[drawn[it]]) },
        xTicks = xTicks.map { Tick(it, decimals(it, xDigits)) },
        yTicks = yTicks,
        yDigits = tickDigits(yTicks[1] - yTicks[0]),
        lines = listOf(PlotLine(0.0, 0.0, reach, reach, dashed = false)),
    )
}

/** Room above the highest point, so a point at a round value is not drawn on the frame's top edge. */
private const val HEADROOM = 1.05

/** How many point colors a Manhattan plot alternates between; see `PlotColors.points`. */
const val PALETTE_SIZE: Int = 2
