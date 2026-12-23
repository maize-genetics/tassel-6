package net.maizegenetics.tassel.app.chart

import androidx.compose.ui.graphics.Color
import kotlinx.coroutines.test.runTest
import kotlin.test.Test
import kotlin.test.assertEquals
import kotlin.test.assertFalse
import kotlin.test.assertTrue

/** The SVG export of the Manhattan and QQ plots (tassel-6#202). */
class PlotSvgTest {
    private val points = TraitPoints(
        trait = "Ear<HT>",
        chromosomes = listOf("1", "2"),
        chromosome = intArrayOf(0, 0, 1),
        position = intArrayOf(100, 900, 50),
        minusLog10P = doubleArrayOf(0.5, 7.25, 1.0),
        marker = { "m$it" },
        genomicInflation = 1.0234,
    )

    private suspend fun svg(kind: PlotKind, of: TraitPoints = points) = buildString { writePlotSvg(kind, of, this) }

    @Test
    fun aManhattanExportDrawsEveryPointTheLineAndTheChromosomes() = runTest {
        val svg = svg(PlotKind.Manhattan)
        assertTrue(svg.startsWith("<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"1200\" height=\"450\""))
        assertTrue(svg.trimEnd().endsWith("</svg>"))
        assertEquals(3, Regex("<circle ").findAll(svg).count())
        assertTrue("stroke-dasharray" in svg)
        assertTrue(">Bonferroni</text>" in svg)
        assertTrue(">Ear&lt;HT&gt;</text>" in svg)
        assertTrue(">1</text>" in svg && ">2</text>" in svg)
        assertFalse("λGC" in svg)
    }

    @Test
    fun aQqExportHasTheReferenceLineAndLambda() = runTest {
        val svg = svg(PlotKind.QQ)
        assertTrue("width=\"520\" height=\"520\"" in svg)
        assertEquals(3, Regex("<circle ").findAll(svg).count())
        assertFalse("stroke-dasharray" in svg)
        assertTrue(">λGC = 1.023</text>" in svg)
    }

    @Test
    fun aQqExportWithoutALambdaHasNoLambdaCaption() = runTest {
        // A fast-association run that kept only some tests has no lambda; the export says nothing rather than NaN.
        val unknown = TraitPoints(
            trait = points.trait,
            chromosomes = points.chromosomes,
            chromosome = points.chromosome,
            position = points.position,
            minusLog10P = points.minusLog10P,
            marker = points.marker,
        )
        val svg = svg(PlotKind.QQ, unknown)
        assertEquals(3, Regex("<circle ").findAll(svg).count())
        assertFalse("λGC" in svg)
        assertFalse("NaN" in svg)
    }

    @Test
    fun aRunFilteredByMaxPHasNoBonferroniLine() = runTest {
        val filtered = TraitPoints(
            trait = "EarHT",
            chromosomes = listOf("1"),
            chromosome = intArrayOf(0),
            position = intArrayOf(5),
            minusLog10P = doubleArrayOf(4.0),
            marker = { "m$it" },
            maxP = 1e-3,
        )
        assertFalse("Bonferroni" in svg(PlotKind.Manhattan, filtered))
    }

    @Test
    fun exactFitsAreTrianglesInALabeledBand() = runTest {
        val exact = TraitPoints(
            trait = "EarHT",
            chromosomes = listOf("1", "2"),
            chromosome = intArrayOf(0, 0, 1, 1),
            position = intArrayOf(100, 900, 50, 700),
            minusLog10P = doubleArrayOf(0.5, Double.POSITIVE_INFINITY, 1.0, Double.POSITIVE_INFINITY),
            marker = { "m$it" },
        )
        val plots = listOf(
            PlotKind.Manhattan to exact,
            PlotKind.QQ to exact,
            PlotKind.Manhattan to TraitPoints(
                exact.trait,
                exact.chromosomes,
                exact.chromosome,
                exact.position,
                exact.minusLog10P,
                exact.marker,
                maxP = 1e-3,
            ),
        )
        for ((kind, points) in plots) {
            val svg = svg(kind, points)
            val triangles = Regex("<polygon points=\"([^\"]*)\"/>").findAll(svg).map { it.groupValues[1] }.toList()
            assertEquals(2, triangles.size, "$kind")
            // Three corners each: the top 4 pixels above the middle of the 24-pixel band, the others 2 below it.
            for (triangle in triangles) {
                val corners = triangle.split(' ').map { it.toDouble() }
                assertEquals(6, corners.size, triangle)
                assertEquals(listOf(8.0, 14.0, 14.0), listOf(corners[1], corners[3], corners[5]), triangle)
            }
            assertEquals(2, Regex("<circle ").findAll(svg).count(), "$kind")
            assertEquals(1, Regex(">p = 0</text>").findAll(svg).count(), "$kind")
            assertFalse("Infinity" in svg || "NaN" in svg, "$kind")
        }
        assertFalse("p = 0" in svg(PlotKind.Manhattan) || "<polygon" in svg(PlotKind.QQ), "no exact fit, no band")
    }

    @Test
    fun exportsAreNamedAfterTheReportAndTheTrait() {
        assertEquals(
            "g.glm.glm_stats.EarHT.manhattan.svg",
            plotFileName("g.glm.glm_stats.txt", "EarHT", PlotKind.Manhattan),
        )
        assertEquals(
            "g.glm.association.Ear_HT_2.qq.svg",
            plotFileName("g.glm.association.tsv", "Ear HT/2", PlotKind.QQ),
        )
    }

    @Test
    fun colorsAndTextAreSpelledForSvg() {
        assertEquals("#ffffff", hex(Color.White))
        assertEquals("#0a0b0c", hex(Color(0xFF0A0B0C)))
        assertEquals("a &amp; &quot;b&quot; &apos;c&apos;", escape("a & \"b\" 'c'"))
    }
}
