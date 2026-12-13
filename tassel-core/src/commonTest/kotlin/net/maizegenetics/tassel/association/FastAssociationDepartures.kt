package net.maizegenetics.tassel.association

import net.maizegenetics.tassel.testing.assertMatchesGolden
import net.maizegenetics.tassel.testing.goldenManifest
import net.maizegenetics.tassel.testing.goldenText
import net.maizegenetics.tassel.testing.normalizeLineEndings
import kotlin.test.fail

/**
 * The departures from TASSEL 5 in the fast-association goldens, read from the `[fast-association-departures]` section of
 * `testdata/golden/MANIFEST` (ADR-0029, #248). A rule names a full-precision golden, its rows, a column, and the texts
 * TASSEL 5 and TASSEL 6 write there. [assertFullMatches] compares a report with the golden at its MANIFEST tolerance
 * after replacing exactly the cells that hold that pair with the golden's text. A rule that replaces no cell is stale and
 * fails.
 */
internal object FastAssociationDepartures {
    class Skip(
        val id: String,
        val file: String,
        val rows: String,
        val column: String,
        val tassel5: String,
        val tassel6: String,
    )

    val skips: List<Skip> = goldenManifest.section("fast-association-departures").properties.mapNotNull { rule ->
        val (key, value) = rule
        when {
            key == "description" -> null
            key.startsWith("skip.") -> {
                val fields = value.split('|').map { it.trim() }
                val (tassel5, tassel6) = fields[4].split("->").map { it.trim() }
                Skip(fields[0], fields[1], fields[2], fields[3], tassel5, tassel6)
            }
            else -> error("Unknown departure rule '$key'")
        }
    }

    /** The files the rules name, relative to `golden/`. */
    val files: Set<String> get() = skips.map { it.file }.toSet()

    /** Asserts that [actual] matches the full-precision golden at [goldenPath] once the departing cells are set aside. */
    fun assertFullMatches(goldenPath: String, actual: String) {
        val file = goldenPath.removePrefix("golden/")
        val golden = normalizeLineEndings(goldenText(goldenPath)).trimEnd('\n').split('\n').drop(1)
            .map { it.split('\t') }.associateBy { it[0] to it[1] }
        val lines = normalizeLineEndings(actual).trimEnd('\n').split('\n').map { it.split('\t') }
        val header = lines.first()
        val applying = skips.filter { it.file == file }
        val exercised = HashSet<Skip>()
        val adjusted = lines.mapIndexed { r, row ->
            val expected = golden[row[0] to row.getOrElse(1) { "" }]
            if (r == 0 || expected == null || expected.size != row.size) return@mapIndexed row
            row.mapIndexed { c, cell ->
                val rule = applying.firstOrNull {
                    it.column == header[c] &&
                        (it.rows == "*" || it.rows == "marker=${row[1]}") &&
                        expected[c] == it.tassel5 &&
                        cell == it.tassel6
                }
                if (rule == null) return@mapIndexed cell
                exercised += rule
                expected[c]
            }
        }
        for (rule in applying) {
            if (rule !in exercised) fail("Departure ${rule.id} in $file names no cell that differs: the rule is stale")
        }
        assertMatchesGolden(goldenPath, adjusted.joinToString("\n", postfix = "\n") { it.joinToString("\t") })
    }
}
