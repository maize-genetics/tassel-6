package net.maizegenetics.tassel.app.chart

import androidx.compose.ui.graphics.Color
import androidx.compose.ui.graphics.toArgb
import net.maizegenetics.tassel.app.theme.PlotColors

/** An exported plot's size in pixels, margins included. */
private const val MANHATTAN_WIDTH = 1200
private const val MANHATTAN_HEIGHT = 450
private const val QQ_SIDE = 520

/** Point radius in an export, in pixels, which is also the side of the squares points are thinned in. */
private const val EXPORT_RADIUS = 2f

/** Margins of an exported plot, with room above for the trait's name. */
private val EXPORT_MARGINS = PlotMargins(left = 60f, top = 32f, right = 16f, bottom = 48f)

/** Font size of an export's labels, and a rough width per character to keep x labels from overlapping. */
private const val FONT_SIZE = 11
private const val CHAR_WIDTH = 6.2f

/** Points written between pauses. */
private const val WRITE_SLICE = 16_384

/**
 * Writes [kind] of [points] as a standalone SVG document: the same scene the canvas draws ([manhattanScene],
 * [qqScene]) at a fixed size, in [colors], with the trait's name on top and, on a QQ plot, lambda GC ([lambdaLabel]):
 * the run's own over every tested marker when the core has one (tassel-6#207), else that of the points.
 *
 * A marker that fits the trait exactly is a triangle, a `polygon`, where every other point is a `circle`.
 *
 * Text is placed by anchor rather than measured, so an SVG viewer's font decides its exact width. [pause] runs while
 * the scene is built and every [WRITE_SLICE] points, so a large export does not hold the browser's thread.
 */
suspend fun writePlotSvg(
    kind: PlotKind,
    points: TraitPoints,
    out: Appendable,
    colors: PlotColors = PlotColors.Export,
    pause: suspend () -> Unit = {},
) {
    val margins = EXPORT_MARGINS
    val (width, height) = when (kind) {
        PlotKind.Manhattan -> MANHATTAN_WIDTH to MANHATTAN_HEIGHT
        PlotKind.QQ -> QQ_SIDE to QQ_SIDE
    }
    val plotWidth = width - margins.horizontal
    val plotHeight = height - margins.vertical
    val scene = when (kind) {
        PlotKind.Manhattan ->
            manhattanScene(
                points,
                ManhattanLayout(points),
                plotWidth,
                plotHeight,
                EXPORT_RADIUS,
                EXACT_FIT_BAND,
                pause,
            )
        PlotKind.QQ ->
            qqScene(
                QqPoints.of(points.minusLog10P, pause),
                plotWidth,
                plotHeight,
                EXPORT_RADIUS,
                EXACT_FIT_BAND,
                pause,
            )
    }
    val (xTitle, yTitle) = when (kind) {
        PlotKind.Manhattan -> CHROMOSOME to MINUS_LOG10_P
        PlotKind.QQ -> EXPECTED to OBSERVED
    }
    val label = hex(colors.label)
    out.append("""<svg xmlns="http://www.w3.org/2000/svg" width="$width" height="$height" """)
    out.append("""viewBox="0 0 $width $height" font-family="sans-serif" font-size="$FONT_SIZE">""").append('\n')
    out.append("""<rect width="$width" height="$height" fill="${hex(colors.background)}"/>""").append('\n')
    text(out, margins.left, margins.top - 12f, points.trait, label, size = FONT_SIZE + 2)
    val lambda = if (kind == PlotKind.QQ) lambdaLabel(points) else null
    if (lambda != null) text(out, width - margins.right, margins.top - 12f, lambda, label, anchor = "end")
    writeAxes(out, scene, margins, colors, xTitle, yTitle)
    writePoints(out, scene, margins, colors, pause)
    writeLines(out, scene, margins, colors)
    out.append("</svg>\n")
}

/** The name an exported plot is offered under: the report's file name, the trait, and the kind of plot. */
fun plotFileName(reportFileName: String, trait: String, kind: PlotKind): String {
    val stem = reportFileName.substringBeforeLast('.')
    val safeTrait = trait.map { if (it.isLetterOrDigit() || it in "._-") it else '_' }.joinToString("")
    val suffix = when (kind) {
        PlotKind.Manhattan -> "manhattan"
        PlotKind.QQ -> "qq"
    }
    return "$stem.$safeTrait.$suffix.svg"
}

private fun writeAxes(
    out: Appendable,
    scene: PlotScene,
    margins: PlotMargins,
    colors: PlotColors,
    xTitle: String,
    yTitle: String,
) {
    val frame = scene.frame
    val left = margins.left
    val top = margins.top
    val right = left + frame.width
    val bottom = top + frame.height
    val label = hex(colors.label)
    out.append("""<g stroke="${hex(colors.grid)}" stroke-width="1">""").append('\n')
    for (tick in scene.yTicks) line(out, left, top + frame.pixelY(tick), right, top + frame.pixelY(tick))
    out.append("</g>\n")
    for (tick in scene.yTicks) {
        text(out, left - 4f, top + frame.pixelY(tick) + 4f, decimals(tick, scene.yDigits), label, anchor = "end")
    }
    if (frame.band > 0f) text(out, left - 4f, top + frame.band / 2f + 4f, EXACT_FIT_TICK, label, anchor = "end")
    out.append("""<g stroke="${hex(colors.reference)}" stroke-width="1">""").append('\n')
    line(out, left, top, left, bottom)
    line(out, left, bottom, right, bottom)
    out.append("</g>\n")
    var lastRight = Float.NEGATIVE_INFINITY
    for (tick in scene.xTicks) {
        val x = left + frame.pixelX(tick.at)
        val half = tick.label.length * CHAR_WIDTH / 2f
        if (x - half < lastRight + 6f) continue
        text(out, x, bottom + 16f, tick.label, label, anchor = "middle")
        lastRight = x + half
    }
    text(out, left + frame.width / 2f, bottom + 36f, xTitle, label, anchor = "middle")
    val middle = top + frame.height / 2f
    out.append("""<text transform="translate(16,${px(middle)}) rotate(-90)" text-anchor="middle" fill="$label">""")
    out.append(escape(yTitle)).append("</text>\n")
}

private suspend fun writePoints(
    out: Appendable,
    scene: PlotScene,
    margins: PlotMargins,
    colors: PlotColors,
    pause: suspend () -> Unit,
) {
    out.append("""<g transform="translate(${px(margins.left)},${px(margins.top)})">""").append('\n')
    var written = 0
    for (color in colors.points.indices) {
        out.append("""<g fill="${hex(colors.points[color])}">""").append('\n')
        for (point in 0 until scene.size) {
            if (scene.colorIndex[point] % colors.points.size != color) continue
            if (scene.exactFit[point]) {
                val corners = exactFitTriangle(scene.pixelX[point], scene.pixelY[point], EXPORT_RADIUS)
                out.append("""<polygon points="${corners.joinToString(" ", transform = ::px)}"/>""").append('\n')
            } else {
                out.append("""<circle cx="${px(scene.pixelX[point])}" cy="${px(scene.pixelY[point])}" """)
                out.append("""r="${px(EXPORT_RADIUS)}"/>""").append('\n')
            }
            if (++written % WRITE_SLICE == 0) pause()
        }
        out.append("</g>\n")
    }
    out.append("</g>\n")
}

private fun writeLines(out: Appendable, scene: PlotScene, margins: PlotMargins, colors: PlotColors) {
    val frame = scene.frame
    for (each in scene.lines) {
        val x1 = margins.left + frame.pixelX(each.x1)
        val y1 = margins.top + frame.pixelY(each.y1)
        val x2 = margins.left + frame.pixelX(each.x2)
        val y2 = margins.top + frame.pixelY(each.y2)
        val stroke = hex(if (each.dashed) colors.line else colors.reference)
        val dash = if (each.dashed) """ stroke-dasharray="6 4"""" else ""
        out.append("""<line x1="${px(x1)}" y1="${px(y1)}" x2="${px(x2)}" y2="${px(y2)}" """)
        out.append("""stroke="$stroke" stroke-width="1.5"$dash/>""").append('\n')
        val label = each.label ?: continue
        text(out, x2 - 2f, y2 - 4f, label, hex(colors.line), anchor = "end")
    }
}

private fun line(out: Appendable, x1: Float, y1: Float, x2: Float, y2: Float) {
    out.append("""<line x1="${px(x1)}" y1="${px(y1)}" x2="${px(x2)}" y2="${px(y2)}"/>""").append('\n')
}

private fun text(
    out: Appendable,
    x: Float,
    y: Float,
    value: String,
    fill: String,
    anchor: String = "start",
    size: Int = FONT_SIZE,
) {
    out.append("""<text x="${px(x)}" y="${px(y)}" fill="$fill"""")
    if (anchor != "start") out.append(""" text-anchor="$anchor"""")
    if (size != FONT_SIZE) out.append(""" font-size="$size"""")
    out.append('>').append(escape(value)).append("</text>\n")
}

/** A pixel coordinate to a tenth of a pixel, spelled the same on every platform. */
private fun px(value: Float): String = decimals(value.toDouble(), 1)

/** `#rrggbb`; the plot colors are opaque. */
internal fun hex(color: Color): String = "#" + ((color.toArgb() and 0xFFFFFF) or 0x1000000).toString(16).substring(1)

/** [value] safe inside SVG text or an attribute. */
internal fun escape(value: String): String = buildString(value.length) {
    for (char in value) {
        when (char) {
            '&' -> append("&amp;")
            '<' -> append("&lt;")
            '>' -> append("&gt;")
            '"' -> append("&quot;")
            '\'' -> append("&apos;")
            else -> append(char)
        }
    }
}
