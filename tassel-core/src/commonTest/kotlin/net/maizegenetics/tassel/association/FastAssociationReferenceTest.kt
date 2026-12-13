package net.maizegenetics.tassel.association

import net.maizegenetics.tassel.testing.OracleManifest
import net.maizegenetics.tassel.testing.TestData
import net.maizegenetics.tassel.testing.Tolerance
import net.maizegenetics.tassel.testing.goldenManifest
import kotlin.math.abs
import kotlin.test.Test
import kotlin.test.assertEquals
import kotlin.test.assertTrue
import kotlin.test.fail

/**
 * TASSEL 5's FastAssociation reference results (#244), checked against themselves and against an independent OLS fit
 * (`testdata/oracle/models/fast-association.tests.tsv`, ADR-0029 kind 2) before there is a TASSEL 6 port (#245) to
 * compare with them. They pin down the compact report's header and column order, which trait and marker pairs TASSEL 5
 * tests, the marker df, inclusion at the reporting threshold, and `r2` and `p`. TASSEL 5 writes rows in an order that
 * follows its thread scheduling, so rows are matched by (Trait, Marker) throughout. The `fast-association-dominance-*`
 * reports (#248) are `EqtlAssociationPlugin`'s additive + dominance scan, checked the same way against
 * `fast-association-dominance.tests.tsv`.
 */
class FastAssociationReferenceTest {
    /** A compact report: the header and the data rows, split into cells. */
    private class Report(val path: String) {
        val lines: List<String> = TestData.readText(path).trimEnd('\n').split('\n').map { it.trimEnd('\r') }
        val header: List<String> = lines.first().split('\t')
        val rows: List<List<String>> = lines.drop(1).map { it.split('\t') }
        val byKey: Map<Pair<String, String>, List<String>> = rows.associateBy { it[0] to it[1] }

        fun markers(): Set<String> = rows.map { it[1] }.toSet()

        fun r2(trait: String, marker: String): Double = byKey.getValue(trait to marker)[R2].toDouble()
    }

    private val rules = goldenManifest.section("fast-association-columns")

    private fun reports(): List<String> = goldenManifest.outputs.keys.filter {
        it.startsWith("golden/fast-association-") && !it.endsWith("README.md")
    }

    @Test
    fun everyReportHasTheCompactHeaderAndOneRowPerTraitAndMarker() {
        val reports = reports()
        assertEquals(26, reports.size, "FastAssociation report count")
        for (path in reports) {
            val report = Report(path)
            assertEquals(HEADER, report.header, path)
            assertTrue(report.rows.isNotEmpty(), "$path has no rows")
            for (row in report.rows) {
                assertEquals(HEADER.size, row.size, "$path: $row")
                // EqtlAssociationPlugin writes 1 for its 2-df tests too: departure F1.
                assertEquals("1", row[DF], "$path: marker df of $row")
                assertTrue(row[POS].toIntOrNull() != null, "$path: position of $row")
            }
            assertEquals(report.rows.size, report.byKey.size, "$path repeats a (Trait, Marker) pair")
            val tolerance = if (".full." in path) "rel 1e-8 rows-unordered" else "format rows-unordered"
            assertEquals(Tolerance.parse(tolerance), goldenManifest.tolerance(path), path)
        }
        // The rounded report and its full-precision twin come from separate runs with one site tester each: the same
        // rows in the same order, differing only in how r2 and p are written.
        for (path in reports.filter { ".full." in it }) {
            val full = Report(path)
            val rounded = Report(path.replace(".full.txt", ".txt"))
            assertEquals(full.rows.map { it.take(R2) }, rounded.rows.map { it.take(R2) }, path)
        }
    }

    /** ADR-0029's per-column rules, which a file's single tolerance cannot state, are recorded for the port to apply. */
    @Test
    fun manifestRecordsARuleForEveryColumn() {
        assertEquals(listOf("Trait", "Marker"), rules["key"].split(','))
        val twin = reports().filter { ".full." in it }.map { goldenManifest.tolerance(it) }.toSet()
        assertEquals(setOf(Tolerance.Relative(1e-8, rowsUnordered = true)), twin)
        for (column in HEADER) {
            val rule = Tolerance.parse(rules["column.$column"])
            val identity = column in listOf("Trait", "Marker", "Chr", "Pos", "df")
            val expected = if (identity) Tolerance.Exact() else Tolerance.Relative(1e-8)
            assertEquals(expected, rule, "$column: ${rules["column.$column"]}")
        }
        assertEquals(0.001, rules["default_max_p"].toDouble())
        // The only departure (#248) is the df of the additive + dominance reports, and only where TASSEL 5 says 1 and
        // TASSEL 6 says 2.
        assertEquals("fast-association-departures", rules["departures"])
        val dominance = reports().filter { "-dominance-" in it && ".full." in it }.map { it.removePrefix("golden/") }
        assertEquals(dominance.toSet(), FastAssociationDepartures.files)
        for (rule in FastAssociationDepartures.skips) {
            val fields = listOf(rule.id, rule.rows, rule.column, rule.tassel5, rule.tassel6)
            assertEquals(listOf("F1", "*", "df", "1", "2"), fields, rule.file)
        }
    }

    @Test
    fun defaultThresholdKeepsExactlyThePairsAtOrBelowTheMaximumP() {
        val maxP = rules["default_max_p"].toDouble()
        val runs = listOf("fast-association-tutorial/complete", "fast-association-synthetic/intersect") +
            listOf("fast-association-dominance-tutorial/complete", "fast-association-dominance-synthetic/intersect")
        for (run in runs) {
            val all = Report("golden/$run.max-p-1.full.txt")
            val kept = Report("golden/$run.default.full.txt")
            val (inside, outside) = all.rows.partition { it[P].toDouble() <= maxP }
            assertEquals(inside, kept.rows, "$run: the default run keeps the unfiltered rows with p <= $maxP")
            assertTrue(inside.isNotEmpty() && outside.isNotEmpty(), "$run: the threshold separates nothing")
            // TASSEL 5 keeps a row when r2 reaches the R^2 that corresponds to maxP; with one error df per run that is
            // the same cut, and no row sits on it. An additive + dominance run has a cut for each df.
            if ("-dominance-" !in run) {
                assertTrue(inside.minOf { it[R2].toDouble() } > outside.maxOf { it[R2].toDouble() }, run)
            }
            val roundedAll = Report("golden/$run.max-p-1.txt")
            val roundedKept = Report("golden/$run.default.txt")
            assertEquals(kept.rows.map { roundedAll.byKey.getValue(it[TRAIT] to it[MARKER]) }, roundedKept.rows, run)
        }
    }

    /**
     * The independent fit tests the same pairs, with the same chromosome and position, and agrees on `r2` and `p` at the
     * oracle MANIFEST's tolerance. Every pair of the complete tutorial run is complete and biallelic, where the fit is the
     * textbook partial F test; the other runs check TASSEL 5's mean imputation and major-allele coding.
     */
    @Test
    fun agreesWithAnIndependentOlsFit() {
        val oracle = agreesWithTheOracle("oracle/models/fast-association.tests.tsv")
        assertEquals(
            setOf(
                "fast-association-tutorial/complete.max-p-1",
                "fast-association-tutorial/missing.max-p-1",
                "fast-association-synthetic/intersect.max-p-1",
                "fast-association-synthetic/union.max-p-1",
            ),
            oracle.keys,
        )
    }

    /**
     * The additive + dominance goldens (#248) against their independent fit: the same pairs, `r2` and `p` within the
     * oracle's tolerance, and so the fit's df, 1 or 2, is the df TASSEL 5's `p` uses, though its report writes 1 on every
     * row (departure F1). Every df occurs in every unfiltered run except the edge run, where both do too.
     */
    @Test
    fun additiveDominanceAgreesWithAnIndependentFit() {
        val oracle = agreesWithTheOracle("oracle/models/fast-association-dominance.tests.tsv")
        val runs = listOf(
            "tutorial/complete",
            "tutorial/missing",
            "synthetic/intersect",
            "synthetic/union",
            "synthetic/edges",
        )
        assertEquals(runs.map { "fast-association-dominance-$it.max-p-1" }.toSet(), oracle.keys)
        for ((run, df) in oracle) assertEquals(setOf("1", "2"), df.toSet(), "$run: marker df")
        // The joins impute a missing call at the tested observations' mean, so TASSEL 5 writes the same rows in both.
        assertEquals(
            Report("golden/fast-association-dominance-synthetic/intersect.max-p-1.full.txt").rows,
            Report("golden/fast-association-dominance-synthetic/union.max-p-1.full.txt").rows,
        )
    }

    /**
     * Checks every run of the oracle file [name] against its full-precision golden: the same pairs, chromosome, and
     * position, and `r2` and `p` within the oracle MANIFEST's tolerance. Returns each run's `marker_df` cells, if the
     * file has that column.
     */
    private fun agreesWithTheOracle(name: String): Map<String, List<String>> {
        val tolerance = OracleManifest.load().tolerance(name) as Tolerance.Relative
        val lines = TestData.readText(name).trimEnd('\n').split('\n')
        val columns = lines.first().split('\t').withIndex().associate { (i, c) -> c to i }
        val oracle = lines.drop(1).map { it.split('\t') }.groupBy { it[columns.getValue("run")] }
        for ((run, rows) in oracle) {
            val golden = Report("golden/$run.full.txt")
            fun cell(row: List<String>, column: String) = row[columns.getValue(column)]
            val keys = rows.map { cell(it, "trait") to cell(it, "marker") }
            assertEquals(keys.size, keys.toSet().size, "$run: the oracle repeats a pair")
            assertEquals(golden.byKey.keys, keys.toSet(), "$run: tested pairs")
            for (row in rows) {
                val key = cell(row, "trait") to cell(row, "marker")
                val tassel = golden.byKey.getValue(key)
                assertEquals(listOf(cell(row, "chr"), cell(row, "pos")), listOf(tassel[CHR], tassel[POS]), "$run $key")
                for ((column, index) in listOf("r2" to R2, "p" to P)) {
                    val expected = cell(row, column).toDouble()
                    val actual = tassel[index].toDouble()
                    if (abs(expected - actual) > tolerance.value * abs(expected)) {
                        fail("$run $key $column: TASSEL 5 $actual, OLS $expected, allowed rel ${tolerance.value}")
                    }
                }
            }
            if (run == "fast-association-tutorial/complete.max-p-1") {
                assertTrue(rows.all { cell(it, "missing") == "0" && cell(it, "alleles") == "2" }, "$run is complete")
            }
        }
        val df = columns["marker_df"] ?: return oracle.mapValues { emptyList() }
        return oracle.mapValues { (_, rows) -> rows.map { it[df] } }
    }

    /**
     * Which markers TASSEL 5 tests on the synthetic genotypes: never the monomorphic site, and `mostly_missing`, whose
     * only called genotype among the phenotyped taxa is AA, only in the union join, where its missing calls are imputed
     * at the frequency of all 40 genotyped taxa. A complete site gives the same `r2` in both joins; `missing_calls` does not.
     */
    @Test
    fun theJoinDecidesTheImputationFrequency() {
        val sites = TestData.readText("association/glm_synthetic.hmp.txt").trimEnd('\n').split('\n').drop(1)
            .map { it.substringBefore('\t') }.toSet()
        val intersect = Report("golden/fast-association-synthetic/intersect.max-p-1.full.txt")
        val union = Report("golden/fast-association-synthetic/union.max-p-1.full.txt")
        assertEquals(sites - "monomorphic" - "mostly_missing", intersect.markers())
        assertEquals(sites - "monomorphic", union.markers())
        for (report in listOf(intersect, union)) {
            assertEquals(report.markers().size * 3, report.rows.size, report.path)
            assertEquals(setOf("y1", "y2", "y3"), report.rows.map { it[TRAIT] }.toSet(), report.path)
        }
        for (trait in listOf("y1", "y2", "y3")) {
            val complete = intersect.r2(trait, "common_biallelic")
            assertTrue(abs(complete - union.r2(trait, "common_biallelic")) <= 1e-12 * complete, trait)
            assertTrue(intersect.r2(trait, "missing_calls") != union.r2(trait, "missing_calls"), trait)
        }
    }

    /**
     * A missing covariate or trait value makes TASSEL 5 refuse the scan before any marker, naming the column; the
     * MANIFEST keeps the command and the message, which the generator checked against TASSEL 5's log.
     */
    @Test
    fun missingValuesAreRefused() {
        val expected = mapOf(
            "fast-association-missing-covariate" to "There is missing data in the covariate c1",
            "fast-association-missing-trait" to "There is missing data in the phenotype dpoll",
        )
        for ((name, message) in expected) {
            val section = goldenManifest.section(name)
            assertEquals(1, section.commands.size, name)
            assertTrue("-FastMultithreadedAssociationPlugin" in section.commands.single(), name)
            assertTrue(section.outputs.isEmpty(), name)
            assertEquals(message, section["error"], name)
        }
    }

    private companion object {
        val HEADER = listOf("Trait", "Marker", "Chr", "Pos", "df", "r2", "p")
        const val TRAIT = 0
        const val MARKER = 1
        const val CHR = 2
        const val POS = 3
        const val DF = 4
        const val R2 = 5
        const val P = 6
    }
}
