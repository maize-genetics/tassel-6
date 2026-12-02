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
 * rule names are replaced by the golden's text; a rule that sets aside no cell that differs is stale and fails.
 */
internal object MlmDepartures {
    private class Skip(val id: String, val file: String, val rows: String, val columns: Set<String>)

    private val skips = ArrayList<Skip>()

    init {
        for ((key, value) in goldenManifest.section("mlm-departures").properties) {
            val fields = value.split('|').map { it.trim() }
            when {
                key.startsWith("skip.") -> skips += Skip(fields[0], fields[1], fields[2], fields[3].split(',').toSet())
                key == "description" -> Unit
                else -> error("Unknown departure rule '$key'")
            }
        }
    }

    /** The ids of the rules, for the departure table. */
    val ids: Set<String> get() = skips.map { it.id }.toSet()

    /** The columns rule [id] sets aside in [file], or empty. */
    fun columns(id: String, file: String): Set<String> =
        skips.filter { it.id == id && it.file == file }.flatMap { it.columns }.toSet()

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
            val marker = golden[r].getOrNull(1)
            row.mapIndexed { c, cell ->
                val expected = golden[r][c]
                if (cell == expected) return@mapIndexed cell
                val rule = applying.firstOrNull {
                    header[c] in it.columns && (it.rows == "*" || it.rows == "marker=$marker")
                } ?: return@mapIndexed cell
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
