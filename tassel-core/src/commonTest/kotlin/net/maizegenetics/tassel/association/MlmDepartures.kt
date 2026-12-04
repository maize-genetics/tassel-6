package net.maizegenetics.tassel.association

import net.maizegenetics.tassel.testing.assertMatchesGolden
import net.maizegenetics.tassel.testing.goldenManifest
import net.maizegenetics.tassel.testing.goldenText
import net.maizegenetics.tassel.testing.normalizeLineEndings
import kotlin.math.abs
import kotlin.test.fail

/**
 * The departures from TASSEL 5 in the MLM goldens, read from the `[mlm-departures]` section of `testdata/golden/MANIFEST`
 * (ADR-0029). A full-precision report is compared with its golden at the MANIFEST tolerance after the cells a `skip`
 * rule names are replaced by the golden's text; a rule that sets aside no cell that differs is stale and fails. Rows are
 * every row (`*`) or a marker's (`marker=<name>`).
 *
 * An `omit` rule names compression levels TASSEL 6 reports and TASSEL 5 has no row for ([withoutOmitted]): `id | file |
 * trait | groups,...`.
 */
internal object MlmDepartures {
    private class Skip(val id: String, val file: String, val rows: String, val columns: Set<String>) {
        fun matches(row: List<String>): Boolean = rows == "*" || rows == "marker=${row.getOrNull(1)}"
    }

    private class Omit(val id: String, val file: String, val trait: String, val groups: List<Int>)

    private val skips = ArrayList<Skip>()
    private val omits = ArrayList<Omit>()

    init {
        for ((key, value) in goldenManifest.section("mlm-departures").properties) {
            val fields = value.split('|').map { it.trim() }
            when {
                key.startsWith("skip.") -> skips += Skip(fields[0], fields[1], fields[2], fields[3].split(',').toSet())
                key.startsWith("omit.") ->
                    omits += Omit(fields[0], fields[1], fields[2], fields[3].split(',').map { it.trim().toInt() })
                key == "description" -> Unit
                else -> error("Unknown departure rule '$key'")
            }
        }
    }

    /** The ids of the rules, for the departure table. */
    val ids: Set<String> get() = (skips.map { it.id } + omits.map { it.id }).toSet()

    /** The columns rule [id] sets aside in [file], or empty. */
    fun columns(id: String, file: String): Set<String> =
        skips.filter { it.id == id && it.file == file }.flatMap { it.columns }.toSet()

    /** The compression levels, by trait, that `omit` rules name for [file] (a full-precision compression report). */
    fun omitted(file: String): Map<String, List<Int>> =
        omits.filter { it.file == file }.groupBy { it.trait }.mapValues { (_, rules) -> rules.flatMap { it.groups } }

    /**
     * [actual], a compression report, without the rows the `omit` rules for [file] name, for comparison with the
     * golden at [goldenPath] (the full-precision file or its rounded twin). Each named row must be in [actual] and not
     * in the golden, or the rule is wrong or stale.
     */
    fun withoutOmitted(file: String, goldenPath: String, actual: String): String {
        val omitted = omitted(file).flatMap { (trait, groups) -> groups.map { "$trait:$it" } }.toSet()
        val golden = normalizeLineEndings(goldenText(goldenPath)).trim().split('\n').drop(1)
            .map { it.split('\t').let { row -> "${row[0]}:${row[1]}" } }.toSet()
        val lines = normalizeLineEndings(actual).split('\n')
        val kept = ArrayList<String>()
        val seen = HashSet<String>()
        for ((index, line) in lines.withIndex()) {
            val cells = line.split('\t')
            val key = if (index == 0 || cells.size < 2) null else "${cells[0]}:${cells[1]}"
            if (key != null && key in omitted) {
                if (key in golden) fail("Departure for $file omits $key, which TASSEL 5 reports")
                seen += key
            } else {
                kept += line
            }
        }
        for (key in omitted - seen) fail("Departure for $file omits $key, which TASSEL 6 does not report: stale")
        return kept.joinToString("\n")
    }

    fun assertFullMatches(label: String, kind: String, actual: String) {
        val file = "$label.$kind.full.txt"
        val path = "golden/$file"
        val golden = normalizeLineEndings(goldenText(path)).split('\n').map { it.split('\t') }
        val rows = normalizeLineEndings(actual).split('\n').map { it.split('\t') }
        val header = golden[0]
        val applying = skips.filter { it.file == file }
        val exercised = HashSet<Skip>()
        val adjusted = rows.mapIndexed { r, row ->
            if (r == 0 || r >= golden.size || row.size != golden[r].size) return@mapIndexed row
            row.mapIndexed { c, cell ->
                val expected = golden[r][c]
                if (cell == expected) return@mapIndexed cell
                val rule =
                    applying.firstOrNull { header[c] in it.columns && it.matches(golden[r]) } ?: return@mapIndexed cell
                if (differs(expected, cell)) exercised += rule
                expected
            }
        }
        for (rule in applying) {
            if (rule !in exercised) fail("Departure ${rule.id} in $file names no cell that differs: the rule is stale")
        }
        assertMatchesGolden(path, adjusted.joinToString("\n") { it.joinToString("\t") })
    }

    private fun differs(expected: String, actual: String): Boolean {
        val e = expected.toDoubleOrNull()
        val a = actual.toDoubleOrNull()
        if (e == null || a == null) return expected != actual
        if (e.isNaN() || a.isNaN()) return e.isNaN() != a.isNaN()
        return abs(e - a) > 1e-8 * abs(e)
    }
}
