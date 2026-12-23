package net.maizegenetics.tassel.app.analysis

import kotlinx.coroutines.test.runTest
import net.maizegenetics.tassel.analysis.genotypeSummary
import net.maizegenetics.tassel.analysis.principalComponents
import net.maizegenetics.tassel.app.chart.TraitPoints
import net.maizegenetics.tassel.app.chart.isExactFit
import net.maizegenetics.tassel.app.chart.keptOnlyMessage
import net.maizegenetics.tassel.app.chart.lambdaLabel
import net.maizegenetics.tassel.app.chart.manhattanLabel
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
import kotlin.math.abs
import kotlin.math.pow
import kotlin.math.sqrt
import kotlin.test.Test
import kotlin.test.assertEquals
import kotlin.test.assertFailsWith
import kotlin.test.assertFalse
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

    /**
     * `fast-association` on twelve taxa, three sites, and two traits through a real engine, as the app runs it. Every
     * trait has a value for every taxon, which the scan requires.
     */
    private suspend fun fastAssociation(parameters: Map<String, String> = emptyMap()): AssociationTable {
        val taxa = List(12) { "t$it" }
        val genotypes = TextGenotypeFile(
            "g.hmp.txt",
            hapMapText(taxa, listOf("AAAAAACCCCCC", "ACACACACACAC", "AAAACCCCACAC")),
        ).readGenotypes()
        val traits = mapOf(
            "EarHT" to listOf("1.5", "2.0", "2.5", "1.0", "3.0", "2.2", "4.1", "3.9", "5.2", "4.4", "4.0", "4.8"),
            "dpoll" to listOf("70", "72", "69", "75", "71", "74", "68", "73", "70", "76", "69", "77"),
        )
        val phenotype = TextGenotypeFile("p.txt", phenotypeText(traits, taxa)).readPhenotype()
        val engine = testEngine()
        val handle = engine.put(DataSet.of(genotypes, phenotype))
        return engine.result(
            engine.run(RunRequest("fast-association", handle, parameters), ProgressReporter.None),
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
    fun aFastAssociationResultIsTheFastAssociationReportWithTheManhattanAndQqPlots() = runTest {
        // maxP 1 keeps every pair, so each trait has a point at every marker.
        val result = fastAssociation(mapOf("maxP" to "1.0"))

        val part = resultParts(result, "g.fast-association").single()

        // TASSEL 5's data set is `Fast Association_<data set>`; tassel-cli's name for --output g.fast-association.
        assertEquals("Fast Association", part.title)
        assertEquals("g.fast-association.fast_association.txt", part.fileName)
        assertEquals(buildString { result.reportParts().single().write(this) }, written(part.write))
        val plots = assertIs<Chart.Manhattan>(part.charts[0]).plots
        assertTrue(assertIs<Chart.QQ>(part.charts[1]).plots === plots)
        assertEquals(2, part.charts.size)

        // The report interleaves the traits marker by marker; the plots take each trait's rows in marker order, with
        // the chromosome, position, and p the report writes for them.
        val lines = written(part.write).lines().drop(1).filter { it.isNotEmpty() }.map { it.split('\t') }
        val traits = plots.traits()
        assertEquals(listOf("EarHT", "dpoll"), traits.map { it.trait })
        for (trait in traits) {
            val rows = lines.filter { it[0] == trait.trait }
            assertEquals(3, trait.size, trait.trait)
            assertTrue(trait.complete, trait.trait)
            assertEquals(rows.map { it[2] }.distinct(), trait.chromosomes, trait.trait)
            for (point in 0 until trait.size) {
                val row = rows[point]
                assertEquals(row[1], trait.marker(point), trait.trait)
                assertEquals(row[2], trait.chromosomes[trait.chromosome(point)], trait.trait)
                assertEquals(row[3].toInt(), trait.position(point), trait.trait)
                // The report rounds p as TASSEL 5's -export does; the point holds it at full precision.
                val p = 10.0.pow(trait.log10P(point))
                assertTrue(abs(p - row[6].toDouble()) <= 1e-4 * p, "${trait.trait} ${row[1]}: $p, ${row[6]}")
            }
        }
    }

    @Test
    fun aFastAssociationRunAtTheDefaultMaxPPlotsOnlyTheKeptPairsAndSaysSo() = runTest {
        // The default maxP, 0.001, keeps a subset of the pairs, so neither plot may treat the points as every test.
        val part = resultParts(fastAssociation(), "g.fast-association").single()

        val traits = assertIs<Chart.Manhattan>(part.charts[0]).plots.traits()
        assertEquals(listOf("EarHT", "dpoll"), traits.map { it.trait })
        assertTrue(traits.none { it.complete })
        // fast-association has no lambda of its own over every test (tassel-6#207), and the kept pairs give none.
        assertTrue(traits.all { it.genomicInflation.isNaN() })
        assertEquals(written(part.write).lines().count { it.isNotEmpty() } - 1, traits.sumOf { it.size })
    }

    @Test
    fun aGlmRunFilteredByMaxPStillShowsTheLambdaOfEveryTestedMarker() = runTest {
        suspend fun plotted(result: AssociationTable) =
            assertIs<Chart.QQ>(resultParts(result, "g.glm").first().charts[1]).plots.traits().single()
        val all = plotted(glm())
        assertTrue(all.complete)
        assertEquals(3, all.size)
        assertTrue(all.genomicInflation > 0.0)

        // A maxP between the two smallest p keeps one marker of three.
        val p = (0 until all.size).map { 10.0.pow(all.log10P(it)) }.sorted()
        val maxP = sqrt(p[0] * p[1])
        val kept = plotted(glm(mapOf("maxP" to maxP.toString())))
        assertEquals(1, kept.size)
        assertFalse(kept.complete)

        // The core counts lambda over all three before maxP keeps one, so the caption has the unfiltered run's value.
        assertEquals(all.genomicInflation, kept.genomicInflation)
        val lambda = lambdaLabel(TraitPoints.of(all))!!
        assertEquals(lambda, lambdaLabel(TraitPoints.of(kept)))
        assertTrue(keptOnlyMessage(TraitPoints.of(kept)).endsWith("Over every tested marker, $lambda."))
    }

    /** A marker that fits a trait exactly is on the plots of both scans, and counts as a test (tassel-6#325). */
    @Test
    fun anExactFitIsAPointOfAGlmAndAFastAssociationResult() = runTest {
        val taxa = List(12) { "t$it" }
        val genotypes = TextGenotypeFile(
            "g.hmp.txt",
            hapMapText(taxa, listOf("AAAAAACCCCCC", "ACACACACACAC", "AAAACCCCACAC")),
        ).readGenotypes()
        // The first site's dosage.
        val values = List(12) { if (it < 6) "3.0" else "1.0" }
        val phenotype = TextGenotypeFile("p.txt", phenotypeText(mapOf("EarHT" to values), taxa)).readPhenotype()
        val engine = testEngine()
        val handle = engine.put(DataSet.of(genotypes, phenotype))
        val runs = listOf("glm" to emptyMap(), "fast-association" to mapOf("maxP" to "1.0"))
        for ((operation, parameters) in runs) {
            val result = engine.result(
                engine.run(RunRequest(operation, handle, parameters), ProgressReporter.None),
            ) as AssociationTable
            val plots = assertIs<Chart.Manhattan>(resultParts(result, "g").first().charts[0]).plots
            val points = TraitPoints.of(plots.traits().single())
            assertEquals(3, points.size, operation)
            val exact = (0 until points.size).filter { isExactFit(points.minusLog10P[it]) }
            assertEquals(listOf(0), exact, operation)
            assertEquals("p = 0 (exact fit)", manhattanLabel(points, 0).last(), operation)
        }
    }

    @Test
    fun anAssociationPaneShowsTheRowsTheReportWrites() = runTest {
        val parts = resultParts(glm(), "g.glm") +
            resultParts(fastAssociation(mapOf("maxP" to "1.0")), "g.fast-association")
        for (part in parts) {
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
