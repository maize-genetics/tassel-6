package net.maizegenetics.tassel.app.theme

import androidx.compose.material3.ColorScheme
import androidx.compose.material3.lightColorScheme
import androidx.compose.ui.graphics.Color

/**
 * The colors a Manhattan or QQ plot draws with, taken from a Material color scheme so the plots follow the app theme
 * (`.cursor/rules/compose-ui.mdc`), and so an SVG export, which has no theme, can name the same ones.
 *
 * @property points alternating point colors: chromosome by chromosome on a Manhattan plot, the first on a QQ plot.
 * @property line the significance line and the hovered point.
 * @property reference the QQ plot's `y = x` line.
 * @property grid the tick lines behind the points.
 * @property label axis labels and captions.
 * @property background what the plot is drawn on.
 */
data class PlotColors(
    val points: List<Color>,
    val line: Color,
    val reference: Color,
    val grid: Color,
    val label: Color,
    val background: Color,
) {
    init {
        require(points.isNotEmpty()) { "a plot needs a point color" }
    }

    companion object {
        /** The plot colors of [scheme]. */
        fun of(scheme: ColorScheme): PlotColors = PlotColors(
            points = listOf(scheme.primary, scheme.tertiary),
            line = scheme.error,
            reference = scheme.outline,
            grid = scheme.outlineVariant,
            label = scheme.onSurfaceVariant,
            background = scheme.surface,
        )

        /** What an exported plot is drawn with: the light scheme, on white, whatever the app shows. */
        val Export: PlotColors = of(lightColorScheme()).copy(background = Color.White)
    }
}
