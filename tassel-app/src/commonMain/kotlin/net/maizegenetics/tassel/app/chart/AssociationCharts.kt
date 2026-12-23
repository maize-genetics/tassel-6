package net.maizegenetics.tassel.app.chart

import androidx.compose.runtime.Composable
import androidx.compose.runtime.getValue
import androidx.compose.runtime.mutableStateOf
import androidx.compose.runtime.produceState
import androidx.compose.runtime.remember
import androidx.compose.runtime.setValue
import androidx.compose.ui.Modifier
import androidx.compose.ui.platform.LocalDensity
import androidx.compose.ui.unit.IntSize
import androidx.compose.ui.unit.dp
import net.maizegenetics.tassel.app.theme.PlotColors
import net.maizegenetics.tassel.app.yieldToEventLoop

/** The two pictures of an association result's statistics. */
enum class PlotKind { Manhattan, QQ }

/** Axis titles, shared by the canvas and the SVG export. */
internal const val MINUS_LOG10_P = "-log10 p"
internal const val CHROMOSOME = "Chromosome"
internal const val EXPECTED = "Expected -log10 p"
internal const val OBSERVED = "Observed -log10 p"

/** What a hovered marker that fits the trait exactly shows in place of its `-log10 p`, which is infinite. */
internal const val EXACT_FIT = "p = 0 (exact fit)"

/** The hover label of [point] on a Manhattan plot, as TASSEL 5 labels it, but for an exact fit's [EXACT_FIT]. */
internal fun manhattanLabel(points: TraitPoints, point: Int): List<String> {
    val value = points.minusLog10P[point]
    return listOf(
        points.marker(point),
        "Chr ${points.chromosomes[points.chromosome[point]]}: ${grouped(points.position[point].toLong())}",
        if (isExactFit(value)) EXACT_FIT else "$MINUS_LOG10_P ${decimals(value, 3)}",
    )
}

/** The hover label of the point at [rank], from 0, on a QQ plot. */
internal fun qqLabel(qq: QqPoints, rank: Int): List<String> {
    val value = qq.observed[rank]
    return listOf(
        "Rank ${grouped(rank + 1L)} of ${grouped(qq.size.toLong())}",
        "Expected ${decimals(qq.expected[rank], 3)}",
        "Observed ${if (isExactFit(value)) EXACT_FIT else decimals(value, 3)}",
    )
}

/**
 * A Manhattan plot of one trait: every tested marker's `-log10 p` along the genome, chromosomes in alternating colors,
 * the Bonferroni line when the result holds every test, and the marker under the pointer labeled as TASSEL 5 labels
 * it (marker, chromosome and position, `-log10 p` to three decimals). A marker that fits the trait exactly, `p = 0`, is
 * a triangle in a band above the axis ([manhattanScene]).
 *
 * @see net.maizegenetics.analysis.chart.ManhattanDisplayPlugin
 */
@Composable
internal fun ManhattanPlot(points: TraitPoints, colors: PlotColors, modifier: Modifier = Modifier) {
    val density = LocalDensity.current
    val margins = remember(density) { PlotMargins.of(density) }
    val radius = with(density) { PLOT_POINT_RADIUS.toPx() }
    val band = with(density) { EXACT_FIT_BAND.dp.toPx() }
    var viewport by remember { mutableStateOf(IntSize.Zero) }
    val scene = rememberScene(points, viewport, margins) { width, height ->
        val layout = ManhattanLayout(points)
        manhattanScene(points, layout, width, height, radius, band) { yieldToEventLoop() }
    }
    PointsCanvas(
        scene = scene,
        colors = colors,
        radius = radius,
        margins = margins,
        xTitle = CHROMOSOME,
        yTitle = MINUS_LOG10_P,
        placeholder = "Drawing ${grouped(points.size.toLong())} markers…",
        hoverText = { point -> manhattanLabel(points, point) },
        onViewport = { viewport = it },
        modifier = modifier,
    )
}

/**
 * A QQ plot of one trait: observed against expected `-log10 p` with the `y = x` line. The points are sorted in slices
 * first ([QqPoints.of]); hovering shows a point's two values, since TASSEL 5's QQ plot labels no points.
 *
 * @see net.maizegenetics.analysis.chart.QQDisplayPlugin
 */
@Composable
internal fun QqPlot(points: TraitPoints, colors: PlotColors, modifier: Modifier = Modifier) {
    val density = LocalDensity.current
    val margins = remember(density) { PlotMargins.of(density) }
    val radius = with(density) { PLOT_POINT_RADIUS.toPx() }
    val band = with(density) { EXACT_FIT_BAND.dp.toPx() }
    var viewport by remember { mutableStateOf(IntSize.Zero) }
    val qq by produceState<QqPoints?>(null, points) {
        value = null
        value = QqPoints.of(points.minusLog10P) { yieldToEventLoop() }
    }
    val sorted = qq
    val scene = rememberScene(sorted, viewport, margins) { width, height ->
        qqScene(checkNotNull(sorted), width, height, radius, band) { yieldToEventLoop() }
    }
    PointsCanvas(
        scene = scene,
        colors = colors,
        radius = radius,
        margins = margins,
        xTitle = EXPECTED,
        yTitle = OBSERVED,
        placeholder = if (sorted == null) "Sorting ${grouped(points.size.toLong())} p-values…" else "Drawing…",
        hoverText = { rank -> qqLabel(checkNotNull(sorted), rank) },
        onViewport = { viewport = it },
        modifier = modifier,
    )
}

/** A scene and what it was built from, so a scene of the last trait is never shown, or hovered, for the next. */
private class Drawn(val source: Any, val scene: PlotScene)

/**
 * The scene [build] makes for [source] in the canvas's [viewport], rebuilt when either changes. After a resize the old
 * scene stays up until the new one is ready; after a change of [source] nothing is shown until it is.
 */
@Composable
private fun rememberScene(
    source: Any?,
    viewport: IntSize,
    margins: PlotMargins,
    build: suspend (width: Float, height: Float) -> PlotScene,
): PlotScene? {
    val drawn by produceState<Drawn?>(null, source, viewport, margins) {
        if (value?.source !== source) value = null
        val width = viewport.width - margins.horizontal
        val height = viewport.height - margins.vertical
        if (source == null || width <= 0f || height <= 0f) return@produceState
        value = Drawn(source, build(width, height))
    }
    return drawn?.scene
}
