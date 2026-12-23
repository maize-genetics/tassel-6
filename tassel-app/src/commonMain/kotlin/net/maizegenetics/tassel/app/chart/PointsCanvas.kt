package net.maizegenetics.tassel.app.chart

import androidx.compose.foundation.Canvas
import androidx.compose.foundation.layout.fillMaxSize
import androidx.compose.material3.MaterialTheme
import androidx.compose.runtime.Composable
import androidx.compose.runtime.LaunchedEffect
import androidx.compose.runtime.getValue
import androidx.compose.runtime.mutableIntStateOf
import androidx.compose.runtime.remember
import androidx.compose.runtime.setValue
import androidx.compose.ui.Modifier
import androidx.compose.ui.geometry.Offset
import androidx.compose.ui.geometry.Size
import androidx.compose.ui.graphics.Canvas
import androidx.compose.ui.graphics.Color
import androidx.compose.ui.graphics.ImageBitmap
import androidx.compose.ui.graphics.Paint
import androidx.compose.ui.graphics.Path
import androidx.compose.ui.graphics.PathEffect
import androidx.compose.ui.graphics.PointMode
import androidx.compose.ui.graphics.StrokeCap
import androidx.compose.ui.graphics.drawscope.DrawScope
import androidx.compose.ui.graphics.drawscope.Stroke
import androidx.compose.ui.graphics.drawscope.rotate
import androidx.compose.ui.input.pointer.PointerEventType
import androidx.compose.ui.input.pointer.pointerInput
import androidx.compose.ui.layout.onSizeChanged
import androidx.compose.ui.text.TextMeasurer
import androidx.compose.ui.text.TextStyle
import androidx.compose.ui.text.drawText
import androidx.compose.ui.text.rememberTextMeasurer
import androidx.compose.ui.unit.Density
import androidx.compose.ui.unit.IntSize
import androidx.compose.ui.unit.dp
import net.maizegenetics.tassel.app.theme.PlotColors
import net.maizegenetics.tassel.app.yieldToEventLoop
import kotlin.math.ceil
import kotlin.math.max
import kotlin.math.min

/** Room around a plot's drawing area for its axes, in pixels. */
data class PlotMargins(val left: Float, val top: Float, val right: Float, val bottom: Float) {
    val horizontal: Float get() = left + right
    val vertical: Float get() = top + bottom

    companion object {
        /** The margins on screen at [density]. */
        fun of(density: Density): PlotMargins = with(density) {
            PlotMargins(left = 52.dp.toPx(), top = 12.dp.toPx(), right = 12.dp.toPx(), bottom = 40.dp.toPx())
        }
    }
}

/** Radius of a plotted point. Points are thinned in squares of this side (see [selectPoints]). */
val PLOT_POINT_RADIUS = 2.dp

/**
 * Points drawn into the bitmap between yields. A slice is a few thousand dots, well under the 100 ms that reads as a
 * freeze in the browser (`docs/poc/benchmarks.md`), as `KinshipHeatmap`'s rows are.
 */
private const val PAINT_SLICE = 8192

/** How close the pointer must be to a point to label it, so it is the same reach on any screen density. */
private val HOVER_REACH = 6.dp

/** Gap between an axis label and the axis, in pixels. */
private const val LABEL_GAP = 4f

/** Gap between two x labels before the second is skipped, in pixels. */
private const val LABEL_SPACING = 6f

/**
 * A [PlotScene] on one [Canvas]: grid lines, axis labels, the points (dots, and triangles for exact fits), the scene's
 * lines, and a label for the point under the pointer.
 *
 * The points are painted once into a bitmap, [PAINT_SLICE] at a time with a yield between slices, so a plot of a
 * hundred thousand dots neither freezes the page while it fills nor redraws them all when the pointer moves. Until a
 * scene exists, [placeholder] is shown instead.
 *
 * @param hoverText the lines of the label for a drawn point, given its index in the plot's own arrays.
 * @param onViewport the canvas's size in pixels, so the caller can build a scene that fills it.
 */
@Composable
internal fun PointsCanvas(
    scene: PlotScene?,
    colors: PlotColors,
    radius: Float,
    margins: PlotMargins,
    xTitle: String,
    yTitle: String,
    placeholder: String,
    hoverText: (point: Int) -> List<String>,
    onViewport: (IntSize) -> Unit,
    modifier: Modifier = Modifier,
) {
    val measurer = rememberTextMeasurer(cacheSize = 64)
    val style = MaterialTheme.typography.labelSmall.copy(color = colors.label)
    // A triangle reaches past the drawing area's edge, farther than a dot, so the bitmap has that much room all round.
    val pad = ceil(EXACT_FIT_REACH * radius)
    val bitmap = remember(scene) {
        scene?.let { ImageBitmap(ceil(it.frame.width + 2 * pad).toInt(), ceil(it.frame.height + 2 * pad).toInt()) }
    }
    var painted by remember(scene) { mutableIntStateOf(0) }
    LaunchedEffect(scene, bitmap, colors) {
        if (scene != null && bitmap != null) paintPoints(scene, bitmap, colors.points, radius, pad) { painted = it }
    }
    val index = remember(scene) { scene?.let { PointIndex(it.pixelX, it.pixelY, it.frame.width, it.frame.height) } }
    var hover by remember(scene) { mutableIntStateOf(-1) }
    val ready = scene != null && painted == scene.size

    Canvas(
        modifier = modifier.fillMaxSize().onSizeChanged(onViewport).pointerInput(index, ready) {
            if (index == null || !ready) return@pointerInput
            awaitPointerEventScope {
                while (true) {
                    val event = awaitPointerEvent()
                    val position = event.changes.firstOrNull()?.position ?: continue
                    hover = if (event.type == PointerEventType.Exit) {
                        -1
                    } else {
                        index.nearest(position.x - margins.left, position.y - margins.top, HOVER_REACH.toPx())
                    }
                }
            }
        },
    ) {
        if (scene == null || bitmap == null) {
            drawText(measurer, placeholder, Offset(margins.left, margins.top), style, maxLines = 1)
            return@Canvas
        }
        drawAxes(scene, margins, colors, measurer, style, xTitle, yTitle)
        if (painted > 0) drawImage(bitmap, topLeft = Offset(margins.left - pad, margins.top - pad))
        drawLines(scene, margins, colors, measurer, style)
        val shown = hover
        if (ready && shown in 0 until scene.size) {
            drawHover(scene, shown, hoverText(scene.points[shown]), margins, colors, radius, measurer, style)
        }
    }
}

/**
 * Paints [scene]'s points into [bitmap], dots and the triangles of exact fits, a slice at a time, reporting how many are
 * painted after each.
 */
private suspend fun paintPoints(
    scene: PlotScene,
    bitmap: ImageBitmap,
    palette: List<Color>,
    radius: Float,
    pad: Float,
    onPainted: (Int) -> Unit,
) {
    val canvas = Canvas(bitmap)
    val paints = palette.map { color ->
        Paint().apply {
            this.color = color
            strokeWidth = 2 * radius
            strokeCap = StrokeCap.Round
            isAntiAlias = true
        }
    }
    val buffers = palette.map { FloatArray(2 * PAINT_SLICE) }
    var start = 0
    while (start < scene.size) {
        val end = min(scene.size, start + PAINT_SLICE)
        val counts = IntArray(palette.size)
        val triangles = arrayOfNulls<Path>(palette.size)
        for (point in start until end) {
            val color = scene.colorIndex[point] % palette.size
            if (scene.exactFit[point]) {
                val path = triangles[color] ?: Path().also { triangles[color] = it }
                path.addTriangle(exactFitTriangle(scene.pixelX[point] + pad, scene.pixelY[point] + pad, radius))
                continue
            }
            val buffer = buffers[color]
            buffer[2 * counts[color]] = scene.pixelX[point] + pad
            buffer[2 * counts[color] + 1] = scene.pixelY[point] + pad
            counts[color]++
        }
        for (color in palette.indices) {
            if (counts[color] > 0) {
                canvas.drawRawPoints(PointMode.Points, buffers[color].copyOf(2 * counts[color]), paints[color])
            }
            triangles[color]?.let { canvas.drawPath(it, paints[color]) }
        }
        start = end
        onPainted(start)
        if (start < scene.size) yieldToEventLoop()
    }
}

/** Adds the triangle with [corners], x and y in turn ([exactFitTriangle]). */
private fun Path.addTriangle(corners: FloatArray) {
    moveTo(corners[0], corners[1])
    lineTo(corners[2], corners[3])
    lineTo(corners[4], corners[5])
    close()
}

/** Grid lines and labels for y, the label of the band of exact fits, labels for x, and both axis titles. */
@Suppress("LongParameterList")
private fun DrawScope.drawAxes(
    scene: PlotScene,
    margins: PlotMargins,
    colors: PlotColors,
    measurer: TextMeasurer,
    style: TextStyle,
    xTitle: String,
    yTitle: String,
) {
    val frame = scene.frame
    val left = margins.left
    val top = margins.top
    val bottom = top + frame.height
    fun yLabel(text: String, y: Float) {
        val label = measurer.measure(text, style, maxLines = 1)
        drawText(label, topLeft = Offset(left - LABEL_GAP - label.size.width, y - label.size.height / 2f))
    }
    for (tick in scene.yTicks) {
        val y = top + frame.pixelY(tick)
        drawLine(colors.grid, Offset(left, y), Offset(left + frame.width, y), strokeWidth = 1f)
        yLabel(decimals(tick, scene.yDigits), y)
    }
    if (frame.band > 0f) yLabel(EXACT_FIT_TICK, top + frame.band / 2f)
    drawLine(colors.reference, Offset(left, top), Offset(left, bottom), strokeWidth = 1f)
    drawLine(colors.reference, Offset(left, bottom), Offset(left + frame.width, bottom), strokeWidth = 1f)

    var lastRight = Float.NEGATIVE_INFINITY
    var labelHeight = 0f
    for (tick in scene.xTicks) {
        val label = measurer.measure(tick.label, style, maxLines = 1)
        val x = left + frame.pixelX(tick.at) - label.size.width / 2f
        labelHeight = max(labelHeight, label.size.height.toFloat())
        // Many short contigs would print over each other; keep the ones that fit.
        if (x < lastRight + LABEL_SPACING) continue
        drawText(label, topLeft = Offset(x, bottom + LABEL_GAP))
        lastRight = x + label.size.width
    }
    val xLabel = measurer.measure(xTitle, style, maxLines = 1)
    drawText(
        xLabel,
        topLeft = Offset(left + (frame.width - xLabel.size.width) / 2f, bottom + 2 * LABEL_GAP + labelHeight),
    )
    val title = measurer.measure(yTitle, style, maxLines = 1)
    val pivot = Offset(title.size.height / 2f + 1f, top + frame.height / 2f)
    rotate(degrees = -90f, pivot = pivot) {
        drawText(title, topLeft = Offset(pivot.x - title.size.width / 2f, pivot.y - title.size.height / 2f))
    }
}

/** The scene's lines, dashed or solid, each with its label at its right end. */
private fun DrawScope.drawLines(
    scene: PlotScene,
    margins: PlotMargins,
    colors: PlotColors,
    measurer: TextMeasurer,
    style: TextStyle,
) {
    val frame = scene.frame
    for (line in scene.lines) {
        val start = Offset(margins.left + frame.pixelX(line.x1), margins.top + frame.pixelY(line.y1))
        val end = Offset(margins.left + frame.pixelX(line.x2), margins.top + frame.pixelY(line.y2))
        drawLine(
            color = if (line.dashed) colors.line else colors.reference,
            start = start,
            end = end,
            strokeWidth = 1.5f,
            pathEffect = if (line.dashed) PathEffect.dashPathEffect(floatArrayOf(6f, 4f)) else null,
        )
        val label = line.label ?: continue
        val measured = measurer.measure(label, style.copy(color = colors.line), maxLines = 1)
        drawText(measured, topLeft = Offset(end.x - measured.size.width - 2f, end.y - measured.size.height - 1f))
    }
}

/** A ring around drawn point [shown] and a box with [lines] beside it, kept inside the canvas. */
@Suppress("LongParameterList")
private fun DrawScope.drawHover(
    scene: PlotScene,
    shown: Int,
    lines: List<String>,
    margins: PlotMargins,
    colors: PlotColors,
    radius: Float,
    measurer: TextMeasurer,
    style: TextStyle,
) {
    val center = Offset(margins.left + scene.pixelX[shown], margins.top + scene.pixelY[shown])
    val ring = if (scene.exactFit[shown]) radius * (EXACT_FIT_REACH + 1f) else radius * 2f
    drawCircle(colors.line, radius = ring, center = center, style = Stroke(width = 1.5f))
    val measured = lines.map { measurer.measure(it, style, maxLines = 1) }
    val padding = 6f
    val width = measured.maxOf { it.size.width } + 2 * padding
    val height = measured.sumOf { it.size.height }.toFloat() + 2 * padding
    val offset = 10f
    var x = center.x + offset
    if (x + width > size.width) x = center.x - offset - width
    var y = center.y - offset - height
    if (y < 0f) y = center.y + offset
    x = x.coerceIn(0f, max(0f, size.width - width))
    y = y.coerceIn(0f, max(0f, size.height - height))
    drawRect(colors.background, topLeft = Offset(x, y), size = Size(width, height))
    drawRect(colors.grid, topLeft = Offset(x, y), size = Size(width, height), style = Stroke(width = 1f))
    var lineTop = y + padding
    for (line in measured) {
        drawText(line, topLeft = Offset(x + padding, lineTop))
        lineTop += line.size.height
    }
}
