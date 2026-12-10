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
        assertTrue(parts[0].charts.isEmpty())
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

        val heatmap = assertIs<Chart.Heatmap>(parts[0].charts.single())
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

        val scatter = assertIs<Chart.Scatter>(parts[0].charts.single())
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
        assertTrue(parts[0].charts.isEmpty())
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
        }
        // The statistics reports carry the Manhattan and QQ plots, all four over the one set of points.
        assertEquals(listOf(2, 0, 2, 0), parts.map { it.charts.size })
        val manhattans = listOf(parts[0], parts[2]).map { assertIs<Chart.Manhattan>(it.charts[0]).plots }
        val qqs = listOf(parts[0], parts[2]).map { assertIs<Chart.QQ>(it.charts[1]).plots }
        assertTrue((manhattans + qqs).all { it === manhattans[0] })
        val trait = manhattans[0].traits().single()
        assertEquals("EarHT", trait.trait)
        assertEquals(3, trait.size)
    }

    @Test
    fun anAssociationPaneShowsTheRowsTheReportWrites() = runTest {
        for (part in resultParts(glm(), "g.glm")) {
            val lines = written(part.write).lines().filter { it.isNotEmpty() }
            val table = part.table

            assertEquals(lines[0], table.columnNames.joinToString("\t"), part.title)
            assertEquals(lines.size - 1, table.rowCount, part.title)
            assertTrue(table.rowCount > 0, part.title)
            // Read from the last row up, a column at a time, so the one-row cache is refilled and still right.
            for (column in table.columnNames.indices) {
                for (row in table.rowCount - 1 downTo 0) {
                    assertEquals(lines[row + 1].split('\t')[column], table.cell(row, column), "${part.title} $row")
                }
            }
        }
    }

    @Test
    fun anOutputTypeNothingKnowsHowToShowSaysSoRatherThanDrawingNothing() = runTest {
        val failure = assertFailsWith<IllegalArgumentException> { resultParts("a bare string", "mdp.mystery") }

        assertTrue(failure.message!!.contains("resultParts"), failure.message!!)
    }
}
