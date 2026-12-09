package net.maizegenetics.tassel.association

import kotlinx.coroutines.test.runTest
import net.maizegenetics.tassel.dataset.DataSet
import net.maizegenetics.tassel.stats.mixed.MixedModelInputs
import kotlin.test.Test
import kotlin.test.assertEquals
import kotlin.test.assertFailsWith
import kotlin.test.assertTrue
import kotlin.time.Duration.Companion.minutes

/**
 * [AssociationReportPart.table]: a front end that shows a report row by row sees exactly the cells the report writes
 * (#201), for every report `glm` and `mlm` make.
 */
class AssociationReportTableTest {
    /** The report as its table spells it: the header and every row, tab separated, each line ending in `\n`. */
    private fun ReportTable.text() = buildString {
        appendLine(columnNames, '\t')
        for (row in 0 until rowCount) appendLine(cells(row), '\t')
    }

    private fun assertTablesMatchTheReports(table: AssociationTable, everyReportHasRows: Boolean = true) {
        val parts = table.reportParts()
        assertTrue(parts.isNotEmpty())
        for (part in parts) {
            val written = buildString { part.write(this) }
            val expected = when {
                // The schema and provenance lines above the header are not rows.
                part.extension == MODERN_EXTENSION -> written.lines().dropWhile { it.startsWith("#") }
                // writeDelimited's `<Phenotype>` line and the attribute types are not rows either.
                part.name.startsWith("residuals_") -> written.lines().drop(2)
                else -> written.lines()
            }.joinToString("\n")
            assertEquals(expected, part.table.text(), part.name)
            if (everyReportHasRows) assertTrue(part.table.rowCount > 0, part.name)
        }
    }

    @Test
    fun glmTablesAreTheReports() = runTest {
        val input = DataSet.of(MixedModelInputs.synthetic(), MixedModelInputs.syntheticTraits())
        val parameters = mapOf(
            "report" to "both",
            "appendAddDom" to "true",
            "permute" to "true",
            "numberOfPermutations" to "3",
        )
        val table = glmOperation.run(input, glmOperation.bind(parameters + ("seed" to "7")))
        assertEquals(
            listOf("glm_stats", "glm_genotypes", "association", "association_effects"),
            table.reportParts().map { it.name },
        )
        assertTablesMatchTheReports(table)

        // TASSEL 5 writes no row for a marker its filters drop, and neither does the table.
        val filtered = glmOperation.run(input, glmOperation.bind(mapOf("minClassSize" to "5")))
        assertTablesMatchTheReports(filtered, everyReportHasRows = false)
        val dosage = glmOperation.run(input, glmOperation.bind(mapOf("genotypeComponent" to "ReferenceProbability")))
        assertTablesMatchTheReports(dosage)
    }

    @Test
    fun mlmTablesAreTheReports() = runTest(timeout = 5.minutes) {
        val input = DataSet.of(
            MixedModelInputs.synthetic(),
            MixedModelInputs.syntheticTraits(),
            MixedModelInputs.syntheticKinship(),
        )
        val table = mlmOperation.run(input, mlmOperation.bind(mapOf("compression" to "Optimum", "report" to "both")))
        val names = table.reportParts().map { it.name }
        assertEquals(listOf("mlm_statistics", "mlm_effects", "mlm_compression"), names.take(3))
        assertTrue(names.any { it.startsWith("residuals_") }, names.toString())
        assertTablesMatchTheReports(table)
    }

    @Test
    fun aRowOutsideTheTableIsRefused() = runTest {
        val input = DataSet.of(MixedModelInputs.synthetic(), MixedModelInputs.syntheticTraits())
        val statistics = glmOperation.run(input, glmOperation.bind(emptyMap())).reportParts().first().table
        assertFailsWith<IllegalArgumentException> { statistics.cells(statistics.rowCount) }
        assertFailsWith<IllegalArgumentException> { statistics.cells(-1) }
    }
}
