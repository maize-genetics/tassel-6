package net.maizegenetics.tassel.association

import kotlinx.coroutines.test.runTest
import kotlinx.io.Buffer
import net.maizegenetics.tassel.phenotype.PhenotypeFiles
import net.maizegenetics.tassel.phenotype.PhenotypeTable
import kotlin.test.Test
import kotlin.test.assertEquals
import kotlin.test.assertTrue

/**
 * `blues` under GLM's zero-residual rule (tassel-6#261, [GLM_ZERO_RESIDUAL]), on hand-made traits whose fits are exact
 * in exact arithmetic, so that every sum of squares the rule sets aside is rounding. Without the rule these traits are
 * reported with an `F` and `p` computed from that rounding (`F = 2.4e31`, or an ordinary-looking `F = 0.63, p = 0.68`
 * for a constant trait), which also changes with row order.
 *
 * Every value is exact as a `Float`, or the same `Float` throughout a taxon or a factor level, so the traits are what
 * they look like once read (ADR-0023).
 */
class PhenotypeBluesExactFitTest {
    /** Six taxa, replicated 3, 2, 2, 3, 2, and 2 times: n = 14, and the taxa model alone has error df 8. */
    private val layout = listOf("A", "A", "A", "B", "B", "C", "C", "D", "D", "D", "E", "E", "F", "F")

    /** A different value per taxon, the same for each of its replicates. */
    private val taxonValue = mapOf("A" to 12.3, "B" to 45.6, "C" to 7.89, "D" to 101.1, "E" to 33.3, "F" to 0.7)

    /** A two-level factor alternating along [layout], so every taxon is observed at both levels. */
    private val environment = layout.indices.map { if (it % 2 == 0) "e1" else "e2" }

    private suspend fun anova(kinds: String, header: String, rows: List<List<Any>>): PhenotypeAnovaRow {
        val text = buildString {
            append("<Phenotype>\n").append(kinds).append('\n').append(header).append('\n')
            for (row in rows) append(row.joinToString("\t")).append('\n')
        }
        val table: PhenotypeTable = PhenotypeFiles.read(Buffer().also { it.write(text.encodeToByteArray()) }).table
        return phenotypeLm(table).anova.single()
    }

    /** The orders every case is run in: as listed, reversed, and rotated by five rows. */
    private fun <T> orders(rows: List<T>): Map<String, List<T>> =
        mapOf("as listed" to rows, "reversed" to rows.reversed(), "rotated" to rows.drop(5) + rows.take(5))

    private fun assertPerfectFit(row: PhenotypeAnovaRow, errorDf: Double, label: String) {
        assertEquals(5.0, row.taxaDf, "$label: taxaDF")
        assertEquals(errorDf, row.errorDf, "$label: errorDF")
        assertEquals(Double.POSITIVE_INFINITY, row.f, "$label: F")
        assertEquals(0.0, row.p, "$label: p")
        assertEquals(0.0, row.errorMs, "$label: errorMS")
        assertTrue(row.taxaMs.isFinite() && row.taxaMs > 0.0, "$label: taxaMS ${row.taxaMs}")
    }

    /** No taxa test: `NaN` for every statistic computed from the residual; the df and the model term are kept. */
    private fun assertNoTest(row: PhenotypeAnovaRow, errorDf: Double, modelDf: Double, label: String) {
        assertTrue(row.f.isNaN(), "$label: F ${row.f}")
        assertTrue(row.p.isNaN(), "$label: p ${row.p}")
        assertTrue(row.taxaMs.isNaN(), "$label: taxaMS ${row.taxaMs}")
        assertTrue(row.errorMs.isNaN(), "$label: errorMS ${row.errorMs}")
        assertEquals(5.0, row.taxaDf, "$label: taxaDF")
        assertEquals(errorDf, row.errorDf, "$label: errorDF")
        assertEquals(modelDf, row.modelDf, "$label: modelDF")
        assertTrue(!row.modelMs.isNaN(), "$label: modelMS ${row.modelMs}")
    }

    // --- the taxa fit the trait exactly: a perfect fit ---------------------------------------------------------------

    @Test
    fun identicalReplicatesWithinEachTaxonAreAPerfectFit() = runTest {
        val rows = layout.map { listOf(it, taxonValue.getValue(it)) }
        for ((order, ordered) in orders(rows)) {
            val row = anova("taxa\tdata", "Taxa\ty", ordered)
            assertPerfectFit(row, errorDf = 8.0, label = order)
            // taxaSS = Σ n_t (ȳ_t - ȳ)², by hand from the Float values the file holds.
            val values = layout.map { taxonValue.getValue(it).toFloat().toDouble() }
            val mean = values.average()
            val taxaSs = layout.distinct().sumOf { taxon ->
                val count = layout.count { it == taxon }
                val y = taxonValue.getValue(taxon).toFloat().toDouble()
                count * (y - mean) * (y - mean)
            }
            assertEquals(taxaSs / 5, row.taxaMs, 1e-10 * taxaSs, "$order: taxaMS")
            assertEquals(taxaSs / 5, row.modelMs, 1e-10 * taxaSs, "$order: modelMS")
        }
    }

    @Test
    fun identicalReplicatesWithACovariateAreAPerfectFit() = runTest {
        // The covariate varies within taxa and the trait does not, so the taxa still fit it exactly.
        val rows = layout.mapIndexed { i, taxon -> listOf(taxon, 0.37 * i + 1.1 * (i % 3), taxonValue.getValue(taxon)) }
        for ((order, ordered) in orders(rows)) {
            assertPerfectFit(anova("taxa\tcovariate\tdata", "Taxa\tx\ty", ordered), errorDf = 7.0, label = order)
        }
    }

    // --- the fixed effects fit the trait exactly: no taxa test -------------------------------------------------------

    @Test
    fun aTraitACovariateFitsExactlyHasNoTaxaTest() = runTest {
        // y = 2 + 3x, both exact as Floats, with x varying within taxa.
        val xs = layout.indices.map { 0.5 * it + 0.25 * (it % 3) }
        val rows = layout.mapIndexed { i, taxon -> listOf(taxon, xs[i], 2.0 + 3.0 * xs[i]) }
        for ((order, ordered) in orders(rows)) {
            assertNoTest(anova("taxa\tcovariate\tdata", "Taxa\tx\ty", ordered), 7.0, 6.0, order)
        }
    }

    @Test
    fun aTraitAFactorFitsExactlyHasNoTaxaTestInAnyRowOrder() = runTest {
        // The trait is the environment's value alone; without the rule its F depended on the row order.
        val rows = layout.mapIndexed { i, taxon ->
            listOf(taxon, environment[i], if (environment[i] == "e1") 10.7 else 25.9)
        }
        for ((order, ordered) in orders(rows)) {
            assertNoTest(anova("taxa\tfactor\tdata", "Taxa\tenv\ty", ordered), 7.0, 6.0, order)
        }
    }

    @Test
    fun aConstantTraitHasNoTaxaTest() = runTest {
        // 123.456 and 0.1 leave rounding in every sum; 5.3 and 7.1 happen to leave none, and gave NaN as 0 / 0.
        for (value in listOf(123.456, 0.1, 5.3, 7.1)) {
            for ((order, ordered) in orders(layout.map { listOf(it, value) })) {
                assertNoTest(anova("taxa\tdata", "Taxa\ty", ordered), 8.0, 5.0, "$value, $order")
            }
        }
    }

    // --- the rule leaves the rest alone ------------------------------------------------------------------------------

    @Test
    fun unreplicatedTaxaKeepTheirNaNWithoutAnExactFit() = runTest {
        // Error df 0: the error sum of squares is an empty sum, exactly 0, and F and errorMS stay NaN (D5); the taxa
        // still explain the trait, so taxaMS is kept.
        val row = anova("taxa\tdata", "Taxa\ty", taxonValue.map { (taxon, value) -> listOf(taxon, value) })
        assertEquals(0.0, row.errorDf)
        assertTrue(row.f.isNaN() && row.p.isNaN() && row.errorMs.isNaN(), "${row.f} ${row.p} ${row.errorMs}")
        assertTrue(row.taxaMs.isFinite() && row.taxaMs > 0.0, "taxaMS ${row.taxaMs}")
    }

    @Test
    fun replicatesThatDifferAreAnOrdinaryTest() = runTest {
        // The same taxa and environments, with replicates that differ by 0.5: an ordinary finite F and p.
        val rows = layout.mapIndexed { i, taxon ->
            listOf(taxon, environment[i], taxonValue.getValue(taxon) + 0.5 * (i % 3))
        }
        for ((order, ordered) in orders(rows)) {
            val row = anova("taxa\tfactor\tdata", "Taxa\tenv\ty", ordered)
            assertTrue(row.f.isFinite() && row.f > 0.0, "$order: F ${row.f}")
            assertTrue(row.p > 0.0 && row.p < 1.0, "$order: p ${row.p}")
            assertTrue(row.errorMs > 0.0 && row.taxaMs > 0.0, "$order: ${row.errorMs} ${row.taxaMs}")
        }
    }
}
