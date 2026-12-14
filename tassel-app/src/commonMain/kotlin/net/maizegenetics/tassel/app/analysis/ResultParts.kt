package net.maizegenetics.tassel.app.analysis

import kotlinx.io.Sink
import net.maizegenetics.tassel.analysis.GenotypeSummary
import net.maizegenetics.tassel.analysis.PhenotypeSummary
import net.maizegenetics.tassel.analysis.PhenotypeTransformResult
import net.maizegenetics.tassel.analysis.PrincipalComponentsResult
import net.maizegenetics.tassel.app.export.appendText
import net.maizegenetics.tassel.app.yieldToEventLoop
import net.maizegenetics.tassel.association.AssociationPlotPoints
import net.maizegenetics.tassel.association.AssociationReportPart
import net.maizegenetics.tassel.association.AssociationTable
import net.maizegenetics.tassel.association.ReportTable
import net.maizegenetics.tassel.association.plotPoints
import net.maizegenetics.tassel.association.reportParts
import net.maizegenetics.tassel.distance.DistanceMatrix
import net.maizegenetics.tassel.genotype.GenotypeTable
import net.maizegenetics.tassel.join.GenotypePhenotype
import net.maizegenetics.tassel.phenotype.AttributeType
import net.maizegenetics.tassel.phenotype.NumericAttribute
import net.maizegenetics.tassel.phenotype.PhenotypeTable
import net.maizegenetics.tassel.table.ResultTable
import net.maizegenetics.tassel.table.floatToString

/** TASSEL 5's extension for a table, matrix, or phenotype export, as `tassel-cli` uses it. */
private const val TEXT_EXTENSION = ".txt"

/**
 * Read-only access to any table the app shows, whatever core type it came from, with cells already spelled the way
 * the exported file spells them. One renderer then draws a genotype summary, a set of eigenvalues, and a kinship
 * matrix without knowing which is which.
 */
interface TableView {
    val columnNames: List<String>

    val rowCount: Int

    /** The cell at [row] and [column], formatted as TASSEL 5 writes it. */
    fun cell(row: Int, column: Int): String

    /**
     * Does now, calling [pause] between slices, whatever the first [rowCount] or [cell] would otherwise do in one
     * piece, so the first frame of a million-row table does not wait on it (tassel-6#242). Most tables have nothing to
     * do.
     */
    suspend fun prepare(pause: suspend () -> Unit) = Unit
}

/** A picture drawn beside a table. */
sealed interface Chart {
    /** A square symmetric matrix, drawn as a heatmap of [size] by [size] cells. */
    data class Heatmap(val size: Int, val labels: List<String>, val value: (Int, Int) -> Float) : Chart

    /** Two columns of one table, drawn as points. */
    data class Scatter(val xLabel: String, val yLabel: String, val x: FloatArray, val y: FloatArray) : Chart {
        init {
            require(x.size == y.size) { "scatter has ${x.size} x values and ${y.size} y values" }
        }

        override fun equals(other: Any?): Boolean = other is Scatter &&
            xLabel == other.xLabel &&
            yLabel == other.yLabel &&
            x.contentEquals(other.x) &&
            y.contentEquals(other.y)

        override fun hashCode(): Int = 31 * (31 * xLabel.hashCode() + yLabel.hashCode()) + x.contentHashCode()
    }

    /** An association result's `-log10 p` along the genome, one trait at a time (tassel-6#202). */
    class Manhattan(val plots: AssociationPlots) : Chart

    /** The same `-log10 p` against the quantiles of no association, with lambda GC (tassel-6#202). */
    class QQ(val plots: AssociationPlots) : Chart
}

/**
 * An association result's points for each trait ([AssociationPlotPoints]), read from the result the first time a plot
 * asks for them, so a result whose statistics tab is never opened never pays for them. The Manhattan and QQ plots of
 * one result share one, and with it the selected trait.
 */
class AssociationPlots(private val read: suspend () -> List<AssociationPlotPoints>) {
    private var cached: List<AssociationPlotPoints>? = null

    /** Every trait's points, read once. The read pauses between slices of rows (see `plotPoints`). */
    suspend fun traits(): List<AssociationPlotPoints> = cached ?: read().also { cached = it }
}

/**
 * One pane of a result: a table to show, pictures of it, and the bytes to export.
 *
 * @property title what the tab is called, which is the core type's own title where it has one.
 * @property fileName the name the save dialog offers, following `tassel-cli`'s extensions.
 * @property table the rows and columns to render.
 * @property charts pictures of the same data, drawn side by side above the table; often none.
 * @property write fills a sink with the TASSEL 5 text of this part.
 */
class ResultPart(
    val title: String,
    val fileName: String,
    val table: TableView,
    val charts: List<Chart> = emptyList(),
    val write: (Sink) -> Unit,
)

/**
 * The panes [result] becomes.
 *
 * Like `tassel-cli`'s `outputParts`, this switches on the *output type*, never on the operation, so an operation
 * added to the registry whose output is one of these types needs no change here. [GenotypeTable] is missing on
 * purpose: a filtered genotype table goes back into the data tree as a dataset rather than into a result pane, and
 * [genotypeTablePart] exports it from there.
 *
 * @param baseName file-name stem for the exported files, normally `<dataset>.<operation>`.
 * @throws IllegalArgumentException for a type nothing knows how to show.
 */
fun resultParts(result: Any, baseName: String): List<ResultPart> = when (result) {
    is ResultTable -> listOf(tablePart(result, baseName, null))
    is PhenotypeTable -> listOf(phenotypePart(result, baseName, null))
    is PhenotypeTransformResult -> listOf(phenotypePart(result.table, baseName, null))
    // The aligned phenotype: observations without a genotype are the ones a union keeps (ADR-0024).
    is GenotypePhenotype -> listOf(phenotypePart(result.phenotype, baseName, null))
    is PhenotypeSummary -> listOf(
        tablePart(result.attributes, baseName, "attributes"),
        tablePart(result.factorLevels, baseName, "levels"),
        tablePart(result.taxa, baseName, "taxa"),
    )
    is DistanceMatrix -> listOf(matrixPart(result, baseName))
    is GenotypeSummary -> result.tables.map { tablePart(it, baseName, partName(it.title)) }
    is PrincipalComponentsResult -> listOf(
        // TASSEL 5 exports the components themselves as "pcs"; see testdata/golden/MANIFEST [pca].
        phenotypePart(result.principalComponents, baseName, "pcs", scatterOf(result.principalComponents)),
    ) + result.tables.map { tablePart(it, baseName, partName(it.title)) }
    // glm, mlm, and fast-association: one pane per report, named and written as tassel-cli writes them (ADR-0027). A
    // report the run streamed to a file of its own is not among them. The statistics reports carry the plots.
    is AssociationTable -> {
        val plots = AssociationPlots { result.plotPoints { yieldToEventLoop() } }
        result.reportParts().map { reportPart(it, baseName, plots) }
    }
    else -> throw IllegalArgumentException(
        "no view for a ${result::class.simpleName} result; add one to resultParts()",
    )
}

private fun tablePart(table: ResultTable, baseName: String, part: String?) = ResultPart(
    title = table.title,
    fileName = fileName(baseName, part),
    table = ResultTableView(table),
    write = { sink -> sink.appendText { table.writeDelimited(it) } },
)

private fun phenotypePart(table: PhenotypeTable, baseName: String, part: String?, chart: Chart? = null) = ResultPart(
    title = if (part == null) "Phenotype" else "Principal Components",
    fileName = fileName(baseName, part),
    table = PhenotypeTableView(table),
    charts = listOfNotNull(chart),
    write = { sink -> sink.appendText { table.writeDelimited(it) } },
)

private fun matrixPart(matrix: DistanceMatrix, baseName: String) = ResultPart(
    title = matrix.annotations[DistanceMatrix.MATRIX_TYPE] ?: "Distance Matrix",
    fileName = fileName(baseName, null),
    table = DistanceMatrixView(matrix),
    charts = listOfNotNull(heatmapOf(matrix)),
    write = { sink -> sink.appendText { matrix.writeDelimited(it) } },
)

/**
 * One report of an association result: its rows drawn as they come into view, its file written by the core writer,
 * and, for a statistics report, the Manhattan and QQ plots of [plots].
 */
private fun reportPart(report: AssociationReportPart, baseName: String, plots: AssociationPlots) = ResultPart(
    title = reportTitle(report),
    fileName = "$baseName.${report.name}${report.extension}",
    table = ReportTableView(report.table),
    charts = if (report.name in STATISTICS_REPORTS) listOf(Chart.Manhattan(plots), Chart.QQ(plots)) else emptyList(),
    write = { sink -> sink.appendText { report.write(it) } },
)

/** The reports with a row per tested marker and its `p`, which TASSEL 5's Manhattan and QQ plugins ask for. */
private val STATISTICS_REPORTS = setOf("glm_stats", "mlm_statistics", "fast_association", "association")

/**
 * The tab's name: TASSEL 5's data set name without the input's name (`GLM_Stats_…` is `GLM Stats`), and a residuals
 * report named after its trait as TASSEL 5 names it (`Residuals for EarHT`).
 */
private fun reportTitle(report: AssociationReportPart): String = when (report.name) {
    "glm_stats" -> "GLM Stats"
    "glm_genotypes" -> "GLM Genotypes"
    "mlm_statistics" -> "MLM Statistics"
    "mlm_effects" -> "MLM Effects"
    "mlm_compression" -> "MLM Compression"
    "fast_association" -> "Fast Association"
    "association" -> "Association"
    "association_effects" -> "Association Effects"
    else -> if (report.name.startsWith(RESIDUALS)) {
        // The residuals are a phenotype of the taxa and the trait's residual, named after the trait.
        "Residuals for " + (report.table.columnNames.getOrNull(1) ?: report.name.removePrefix(RESIDUALS))
    } else {
        report.name
    }
}

private const val RESIDUALS = "residuals_"

/** [matrix] drawn as a heatmap, or null when it has no taxa. */
internal fun heatmapOf(matrix: DistanceMatrix): Chart.Heatmap? = if (matrix.numberOfTaxa == 0) {
    null
} else {
    Chart.Heatmap(matrix.numberOfTaxa, matrix.taxa.names) { row, column -> matrix.distance(row, column) }
}

/** `run.sites.txt`, the way `tassel-cli`'s `outputPath` names one part of a multi-part result. */
private fun fileName(baseName: String, part: String?): String =
    if (part == null) baseName + TEXT_EXTENSION else "$baseName.$part$TEXT_EXTENSION"

/** `Site Summary` becomes `site_summary`, so a title the app never saw still makes a usable file name. */
private fun partName(title: String): String =
    title.lowercase().map { if (it.isLetterOrDigit()) it else '_' }.joinToString("").trim('_')

/** PC1 against PC2, when the components table has both. */
private fun scatterOf(components: PhenotypeTable): Chart.Scatter? {
    val numeric = components.attributes(AttributeType.covariate).filterIsInstance<NumericAttribute>()
    if (numeric.size < 2) return null
    return Chart.Scatter(
        xLabel = numeric[0].name,
        yLabel = numeric[1].name,
        x = numeric[0].toFloatArray(),
        y = numeric[1].toFloatArray(),
    )
}

private class ResultTableView(private val table: ResultTable) : TableView {
    override val columnNames: List<String> get() = table.columnNames
    override val rowCount: Int get() = table.rowCount
    override fun cell(row: Int, column: Int): String = ResultTable.formatCell(table[row, column])
}

/** A phenotype table read cell by cell, spelled as the exported file spells it. */
internal class PhenotypeTableView(private val table: PhenotypeTable) : TableView {
    override val columnNames: List<String> = table.attributes.map { it.name }
    override val rowCount: Int get() = table.numberOfObservations
    override fun cell(row: Int, column: Int): String = table.attributes[column].format(row)
}

/**
 * A report read row by row. Drawing one row asks for each of its cells in turn, so the last row built is kept: a row
 * is rebuilt from the result's columns once per draw, not once per cell.
 */
private class ReportTableView(private val table: ReportTable) : TableView {
    override val columnNames: List<String> get() = table.columnNames
    override val rowCount: Int get() = table.rowCount
    private var lastRow = -1
    private var lastCells: List<String> = emptyList()

    override suspend fun prepare(pause: suspend () -> Unit) = table.prepare(pause)

    override fun cell(row: Int, column: Int): String {
        if (row != lastRow) {
            lastCells = table.cells(row)
            lastRow = row
        }
        return lastCells.getOrElse(column) { "" }
    }
}

/** The square matrix as TASSEL 5 writes it: the taxon name, then its whole row. */
internal class DistanceMatrixView(private val matrix: DistanceMatrix) : TableView {
    override val columnNames: List<String> = listOf("Taxa") + matrix.taxa.names
    override val rowCount: Int get() = matrix.numberOfTaxa
    override fun cell(row: Int, column: Int): String = if (column == 0) {
        matrix.taxa[row].name
    } else {
        floatToString(matrix.distance(row, column - 1))
    }
}
