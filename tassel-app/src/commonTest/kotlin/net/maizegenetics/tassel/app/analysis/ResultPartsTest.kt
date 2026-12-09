package net.maizegenetics.tassel.app.analysis

import kotlinx.coroutines.test.runTest
import net.maizegenetics.tassel.analysis.genotypeSummary
import net.maizegenetics.tassel.analysis.principalComponents
import net.maizegenetics.tassel.app.data.readGenotypes
import net.maizegenetics.tassel.app.data.readPhenotype
import net.maizegenetics.tassel.app.testing.TextGenotypeFile
import net.maizegenetics.tassel.app.testing.hapMapText
import net.maizegenetics.tassel.app.testing.phenotypeText
import net.maizegenetics.tassel.app.testing.testEngine
import net.maizegenetics.tassel.app.testing.testTable
import net.maizegenetics.tassel.app.testing.written
import net.maizegenetics.tassel.association.AssociationTable
import net.maizegenetics.tassel.association.PhenotypeLmResult
import net.maizegenetics.tassel.association.reportParts
import net.maizegenetics.tassel.dataset.DataSet
import net.maizegenetics.tassel.distance.DistanceMatrix
import net.maizegenetics.tassel.engine.RunRequest
import net.maizegenetics.tassel.ops.ProgressReporter
import net.maizegenetics.tassel.phenotype.NumericAttribute
import net.maizegenetics.tassel.phenotype.PhenotypeTable
import net.maizegenetics.tassel.table.resultTable
import net.maizegenetics.tassel.taxa.TaxaList
import kotlin.test.Test
import kotlin.test.assertEquals
import kotlin.test.assertFailsWith
import kotlin.test.assertIs
import kotlin.test.assertNull
import kotlin.test.assertTrue

/**
 * Turning an operation's output into panes the UI can show and export.
 *
 * Every assertion about exported text compares against the core writer's own `toDelimitedString`, so the app can
 * never drift from the TASSEL 5 format by reformatting something on the way out.
 */
class ResultPartsTest {
    private val matrix = DistanceMatrix(
        taxa = TaxaList.of(listOf("B73", "Mo17", "CML247")),
        lowerTriangle = floatArrayOf(2f, 0.5f, 2f, -0.25f, 0.75f, 2f),
        annotations = mapOf(DistanceMatrix.MATRIX_TYPE to "Centered_IBS"),
    )

    @Test
    fun aResultTableIsOnePaneAndExportsExactlyWhatTheCoreWriterWrites() = runTest {
        val table = resultTable("Overall Summary", listOf("Stat Type", "Value")) {
            row("Number of Taxa", 3.0)
        }

        val parts = resultParts(table, "mdp.summary")

        assertEquals(1, parts.size)
        assertEquals("Overall Summary", parts[0].title)
        assertEquals("mdp.summary.txt", parts[0].fileName)
        assertNull(parts[0].chart)
        assertEquals(table.toDelimitedString(), written(parts[0].write))
    }

    @Test
    fun aGenotypeSummaryBecomesOnePanePerTableWithFileNamesFromTheirTitles() = runTest {
        val summary = genotypeSummary(testTable(numberOfTaxa = 3, numberOfSites = 4))

        val parts = resultParts(summary, "mdp.summary")

        assertEquals(summary.tables.map { it.title }, parts.map { it.title })
        assertEquals(
            listOf(
                "mdp.summary.overall_summary.txt",
                "mdp.summary.allele_summary.txt",
                "mdp.summary.site_summary.txt",
                "mdp.summary.taxa_summary.txt",
            ),
            parts.map { it.fileName },
        )
        summary.tables.forEachIndexed { index, table ->
            assertEquals(table.toDelimitedString(), written(parts[index].write), table.title)
        }
    }

    @Test
    fun aDistanceMatrixGetsAHeatmapAndTheSquareMatrixAsItsTable() = runTest {
        val parts = resultParts(matrix, "mdp.kinship")

        assertEquals(1, parts.size)
        assertEquals("Centered_IBS", parts[0].title)
        assertEquals("mdp.kinship.txt", parts[0].fileName)
        assertEquals(matrix.toDelimitedString(), written(parts[0].write))

        val heatmap = assertIs<Chart.Heatmap>(parts[0].chart)
        assertEquals(3, heatmap.size)
        assertEquals(listOf("B73", "Mo17", "CML247"), heatmap.labels)
        // The chart reads the matrix itself, in either order, so nothing is copied for it.
        assertEquals(0.5f, heatmap.value(1, 0))
        assertEquals(0.5f, heatmap.value(0, 1))
    }

    @Test
    fun theMatrixTableIsTheNameThenTheWholeRow() = runTest {
        val table = resultParts(matrix, "mdp.kinship")[0].table

        assertEquals(listOf("Taxa", "B73", "Mo17", "CML247"), table.columnNames)
        assertEquals(3, table.rowCount)
        assertEquals("Mo17", table.cell(1, 0))
        assertEquals("0.5", table.cell(1, 1))
        assertEquals("-0.25", table.cell(2, 1))
    }

    @Test
    fun principalComponentsGiveTheComponentsFirstWithAScatterOfTheFirstTwo() = runTest {
        val result = principalComponents(testTable(numberOfTaxa = 4, numberOfSites = 6), numberOfComponents = 3)

        val parts = resultParts(result, "mdp.pca")

        // TASSEL 5 exports the components as "pcs", then the eigenvalues, then the eigenvectors.
        assertEquals(
            listOf("mdp.pca.pcs.txt", "mdp.pca.proportion_of_variance_explained.txt", "mdp.pca.eigenvectors.txt"),
            parts.map { it.fileName },
        )
        assertEquals(result.principalComponents.toDelimitedString(), written(parts[0].write))

        val scatter = assertIs<Chart.Scatter>(parts[0].chart)
        assertEquals("PC1", scatter.xLabel)
        assertEquals("PC2", scatter.yLabel)
        assertEquals(4, scatter.x.size)
        assertEquals(4, scatter.y.size)
    }

    @Test
    fun theComponentsTableShowsTheTaxonNameAndTheFloatsTasselWrites() = runTest {
        val result = principalComponents(testTable(numberOfTaxa = 4, numberOfSites = 6), numberOfComponents = 2)

        val table = resultParts(result, "mdp.pca")[0].table

        assertEquals(listOf("Taxa", "PC1", "PC2"), table.columnNames)
        assertEquals("taxon0", table.cell(0, 0))
        assertEquals(
            result.principalComponents.attributes[1].format(0),
            table.cell(0, 1),
        )
    }

    @Test
    fun aPhenotypeWithOneCovariateHasNothingToPlotAgainst() = runTest {
        val phenotype = PhenotypeTable(
            listOf(PhenotypeTable.taxa(listOf("B73", "Mo17")), NumericAttribute("PC1", floatArrayOf(1f, 2f))),
        )

        val parts = resultParts(phenotype, "mdp.pca")

        assertEquals(1, parts.size)
        assertNull(parts[0].chart)
        assertEquals(phenotype.toDelimitedString(), written(parts[0].write))
    }

    /** `glm` on twelve taxa and three sites through a real engine, as the app runs it. */
    private suspend fun glm(parameters: Map<String, String> = emptyMap()): AssociationTable {
        val taxa = List(12) { "t$it" }
        val genotypes = TextGenotypeFile(
            "g.hmp.txt",
            hapMapText(taxa, listOf("AAAAAACCCCCC", "ACACACACACAC", "AAAACCCCACAC")),
        ).readGenotypes()
        val values = listOf("1.5", "2.0", "2.5", "1.0", "3.0", "2.2", "4.1", "3.9", "5.2", "4.4", "NA", "4.8")
        val phenotype = TextGenotypeFile("p.txt", phenotypeText(mapOf("EarHT" to values), taxa)).readPhenotype()
        val engine = testEngine()
        val handle = engine.put(DataSet.of(genotypes, phenotype))
        return engine.result(
            engine.run(RunRequest("glm", handle, parameters), ProgressReporter.None),
        ) as AssociationTable
    }

    @Test
    fun anAssociationResultIsOnePanePerReportNamedAndWrittenAsTheCliWritesThem() = runTest {
        val result = glm(mapOf("report" to "both"))

        val parts = resultParts(result, "g.glm")

        assertEquals(
            listOf("GLM Stats", "GLM Genotypes", "Association", "Association Effects"),
            parts.map { it.title },
        )
        // tassel-cli's names for the same run with --output g.glm.
        assertEquals(
            listOf(
                "g.glm.glm_stats.txt",
                "g.glm.glm_genotypes.txt",
                "g.glm.association.tsv",
                "g.glm.association_effects.tsv",
            ),
            parts.map { it.fileName },
        )
        result.reportParts().zip(parts).forEach { (report, part) ->
            assertEquals(buildString { report.write(this) }, written(part.write), report.name)
            assertNull(part.chart)
        }
    }

    @Test
    fun anAssociationPaneShowsTheRowsTheReportWrites() = runTest {
        for (part in resultParts(glm(), "g.glm")) assertPaneShowsItsFile(part)
    }

    /** `blues` on four taxa, two of them measured twice so the ANOVA has an error term, as the app runs it. */
    private suspend fun blues(): PhenotypeLmResult {
        val taxa = listOf("B73", "Mo17", "B73", "Mo17", "CML247", "Oh43")
        val traits = mapOf(
            "EarHT" to listOf("64.75", "54.5", "66.25", "51.0", "NA", "72.5"),
            "dpoll" to listOf("71", "79.5", "69", "81", "73", "NA"),
        )
        val phenotype = TextGenotypeFile("p.txt", phenotypeText(traits, taxa)).readPhenotype()
        val engine = testEngine()
        val handle = engine.put(phenotype)
        return engine.result(engine.run(RunRequest("blues", handle, emptyMap()), ProgressReporter.None))
            as PhenotypeLmResult
    }

    @Test
    fun aBluesResultIsTheBluesAndTheAnovaNamedAndWrittenAsTheCliWritesThem() = runTest {
        val result = blues()

        val parts = resultParts(result, "p.blues")

        // TASSEL 5's BLUEs_… and Phenotype_ANOVA_… data sets, without the input's name.
        assertEquals(listOf("BLUEs", "Phenotype ANOVA"), parts.map { it.title })
        // tassel-cli's names for the same run with --output p.blues.
        assertEquals(listOf("p.blues.blues.txt", "p.blues.phenotype_anova.txt"), parts.map { it.fileName })
        assertEquals(result.blues.toDelimitedString(), written(parts[0].write))
        assertEquals(buildString { result.writeAnova(this) }, written(parts[1].write))
        parts.forEach { assertNull(it.chart, it.title) }
    }

    @Test
    fun theBluesPanesShowTheRowsTheirFilesHold() = runTest {
        val (blues, anova) = resultParts(blues(), "p.blues")

        // A phenotype file opens with `<Phenotype>` and a line of attribute types, which are not rows.
        assertPaneShowsItsFile(blues, linesAboveTheHeader = 2)
        // The taxa keep the input's column name, as the BLUEs phenotype does.
        assertEquals(listOf("Taxon", "EarHT", "dpoll"), blues.table.columnNames)
        assertEquals(listOf("B73", "Mo17", "CML247", "Oh43"), List(blues.table.rowCount) { blues.table.cell(it, 0) })
        assertPaneShowsItsFile(anova)
        assertEquals(listOf("EarHT", "dpoll"), List(anova.table.rowCount) { anova.table.cell(it, 0) })
    }

    /**
     * [part]'s table is its exported file: the header after [linesAboveTheHeader] lines, then every row, cell for cell.
     * Rows are read from the last up, a column at a time, so a view that keeps its last row refills it and stays right.
     */
    private fun assertPaneShowsItsFile(part: ResultPart, linesAboveTheHeader: Int = 0) {
        val lines = written(part.write).lines().drop(linesAboveTheHeader).filter { it.isNotEmpty() }
        val table = part.table

        assertEquals(lines[0], table.columnNames.joinToString("\t"), part.title)
        assertEquals(lines.size - 1, table.rowCount, part.title)
        assertTrue(table.rowCount > 0, part.title)
        for (column in table.columnNames.indices) {
            for (row in table.rowCount - 1 downTo 0) {
                assertEquals(lines[row + 1].split('\t')[column], table.cell(row, column), "${part.title} $row")
            }
        }
    }

    @Test
    fun anOutputTypeNothingKnowsHowToShowSaysSoRatherThanDrawingNothing() = runTest {
        val failure = assertFailsWith<IllegalArgumentException> { resultParts("a bare string", "mdp.mystery") }

        assertTrue(failure.message!!.contains("resultParts"), failure.message!!)
    }
}
