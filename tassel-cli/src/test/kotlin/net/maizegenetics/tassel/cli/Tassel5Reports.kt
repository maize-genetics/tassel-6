package net.maizegenetics.tassel.cli

import net.maizegenetics.tassel.table.DoubleFormat
import kotlin.math.abs
import kotlin.test.assertEquals
import kotlin.test.fail

/**
 * Compares the TASSEL 5-compatible reports the CLI writes with the TASSEL 5 goldens, at the tolerances and with the
 * departures that `testdata/golden/MANIFEST` records (ADR-0009, ADR-0029). The core's golden tests hold the kernels to
 * the full-precision goldens; these hold the files the command line writes, which are rounded as TASSEL 5's `-export`
 * rounds them ([DoubleFormat]).
 */
internal object Tassel5Reports {
    private val manifest: List<String> by lazy { testDataText("golden/MANIFEST").lines() }

    /**
     * A departure rule: cells of [file] (relative to `golden/`) in [columns], on every row or on [marker]'s, and, for a
     * `[fast-association-departures]` rule, only where the golden and the written cell are the [texts] it names.
     */
    private class Skip(
        val file: String,
        val marker: String?,
        val columns: Set<String>,
        val texts: Pair<String, String>? = null,
    )

    private val skips: List<Skip> by lazy {
        listOf("glm-departures", "mlm-departures", "fast-association-departures").flatMap { sectionLines(it) }
            .filter { it.startsWith("skip.") }
            .map { line ->
                val fields = line.substringAfter('=').split('|').map { it.trim() }
                Skip(
                    fields[1],
                    fields[2].removePrefix("marker=").takeIf {
                        fields[2] != "*"
                    },
                    fields[3].split(',').toSet(),
                    fields.getOrNull(4)?.split("->")?.map { it.trim() }?.let { (golden, written) -> golden to written },
                )
            }
    }

    private fun sectionLines(name: String): List<String> =
        manifest.dropWhile { it.trim() != "[$name]" }.drop(1).takeWhile { !it.startsWith("[") }

    /** The tolerance MANIFEST records for `golden/<file>`, as its words (`rel 1e-8`, `phenotype rel 1e-6 rows-unordered`). */
    private fun tolerance(file: String): List<String> =
        manifest.singleOrNull { it.startsWith("golden/$file = ") }?.substringAfter(" = ")?.split(' ')
            ?: fail("MANIFEST has no tolerance for golden/$file")

    private fun relative(file: String): Double {
        val words = tolerance(file)
        val at = words.indexOf("rel")
        if (at < 0) fail("golden/$file has no relative tolerance: $words")
        return words[at + 1].toDouble()
    }

    /**
     * Asserts that [actual] is TASSEL 5's report [label] (`glm-tutorial/mdp_traits.stats`) as `-export` writes it: the
     * header, rows, and cells of the rounded golden `<label>.txt`, where a numeric cell that differs must be the
     * [DoubleFormat] rounding of a value within the MANIFEST tolerance of the full-precision golden's
     * (`<label>.full.txt`). That lets a last digit flip at a rounding boundary and nothing more. The cells a departure
     * rule names for the full-precision golden are set aside, as the core's golden tests set them aside.
     */
    fun assertMatches(label: String, actual: String) {
        val fullFile = "$label.full.txt"
        val tolerance = relative(fullFile)
        val rounded = rows(testDataText("golden/$label.txt"))
        val full = rows(testDataText("golden/$fullFile"))
        val written = rows(actual)
        assertEquals(rounded[0], written[0], "$label: header")
        assertEquals(rounded.size, written.size, "$label: line count")
        val header = rounded[0]
        val departures = skips.filter { it.file == fullFile }
        val mismatches = ArrayList<String>()
        for (row in 1 until rounded.size) {
            assertEquals(rounded[row].size, written[row].size, "$label line ${row + 1}: cells")
            for (column in header.indices) {
                val expected = rounded[row][column]
                val cell = written[row][column]
                if (cell == expected) continue
                val name = header[column]
                val marker = rounded[row].getOrNull(1)
                val departs = departures.any {
                    name in it.columns &&
                        (it.marker == null || it.marker == marker) &&
                        (it.texts == null || it.texts == expected to cell)
                }
                if (departs) continue
                val tassel5 = full[row][column].toDoubleOrNull()
                val agrees = tassel5 != null &&
                    (
                        cell == DoubleFormat.format(tassel5 * (1 - tolerance)) ||
                            cell == DoubleFormat.format(tassel5 * (1 + tolerance))
                        )
                if (!agrees) mismatches += "line ${row + 1} ($marker) $name: wrote $cell, TASSEL 5 ${full[row][column]}"
            }
        }
        if (mismatches.isNotEmpty()) {
            fail("$label: ${mismatches.size} cells differ, first ${mismatches.take(10)}")
        }
    }

    /**
     * Asserts that [actual], a residuals phenotype for [trait], matches the residuals golden of [label]
     * (`mlm-p3d/mdp_kinship.q`) that holds that trait, at its MANIFEST tolerance, rows in any order. TASSEL 5's
     * recipes name the residual files in the reverse of the order it makes them, so the golden is found by the trait
     * in its header, as `MlmGoldenTest` finds it.
     */
    fun assertResidualsMatch(label: String, traits: List<String>, trait: String, actual: String) {
        val candidates = traits.map { "$label.residuals.$it.txt" }
            .filter { testDataText("golden/$it").lines()[2].split('\t')[1] == trait }
        val file = candidates.singleOrNull() ?: fail("$label: residual goldens holding $trait: $candidates")
        assertPhenotypeMatches(file, actual)
    }

    /**
     * Asserts that [actual], a `<Phenotype>` file the CLI wrote, matches the phenotype golden [file] (relative to
     * `golden/`, such as `glm-phenotype-only/synthetic.blues.txt`) at its MANIFEST tolerance, as the core's `phenotype`
     * comparison does: the tag and types lines exactly and the names line outside the taxa column (the taxa attribute
     * keeps the input's name, ADR-0023, where TASSEL 5 writes `Taxa`), the same taxa with one row each in any order
     * (TASSEL 5 sorts the taxa of some results), and every value within the relative tolerance, with a missing value
     * (`NaN`) only where the golden has one.
     */
    fun assertPhenotypeMatches(file: String, actual: String) {
        val tolerance = relative(file)
        val expected = testDataText("golden/$file").trimEnd().lines()
        val written = actual.trimEnd().lines()
        assertEquals(expected.take(2), written.take(2), "$file: tag and types")
        val types = expected[1].split('\t')
        fun names(line: String) = line.split('\t').mapIndexed { column, name ->
            if (types.getOrNull(column) == "taxa") "<taxa>" else name
        }
        assertEquals(names(expected[2]), names(written[2]), "$file: names")
        assertEquals(expected.size, written.size, "$file: line count")
        fun byTaxon(lines: List<String>) = lines.drop(3).map { it.split('\t') }.associate { it[0] to it.drop(1) }
        val values = byTaxon(expected)
        val got = byTaxon(written)
        assertEquals(values.keys, got.keys, "$file: taxa")
        val mismatches = ArrayList<String>()
        for ((taxon, cells) in values) {
            val row = got.getValue(taxon)
            assertEquals(cells.size, row.size, "$file: $taxon: cells")
            for (column in cells.indices) {
                val value = cells[column].toDouble()
                val wrote = row[column].toDouble()
                val agrees = if (value.isNaN()) wrote.isNaN() else abs(wrote - value) <= tolerance * abs(value)
                if (!agrees) mismatches += "$taxon value ${column + 1}: wrote ${row[column]}, TASSEL 5 ${cells[column]}"
            }
        }
        if (mismatches.isNotEmpty()) fail("$file: ${mismatches.size} values differ, first ${mismatches.take(10)}")
    }

    private fun rows(text: String): List<List<String>> = text.trimEnd('\n').split('\n').map { it.split('\t') }
}
