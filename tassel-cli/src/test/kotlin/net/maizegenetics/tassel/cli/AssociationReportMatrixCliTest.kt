package net.maizegenetics.tassel.cli

import com.github.ajalt.clikt.testing.test
import net.maizegenetics.tassel.table.DoubleFormat
import net.maizegenetics.tassel.tasselVersion
import java.nio.file.Path
import kotlin.io.path.createDirectory
import kotlin.io.path.listDirectoryEntries
import kotlin.io.path.name
import kotlin.io.path.readBytes
import kotlin.io.path.readText
import kotlin.io.path.writeText
import kotlin.test.Test
import kotlin.test.assertContains
import kotlin.test.assertContentEquals
import kotlin.test.assertEquals
import kotlin.test.assertFalse
import kotlin.test.assertTrue

/**
 * The association report matrix on the command line (tassel-6#277): what a correction changes, which header lines vary
 * between runs, the streamed TASSEL 5 reports against the rounded exports of the same run, and refused and failed runs,
 * which leave earlier reports as they were. Files are read as bytes, without the line-ending normalization of
 * [outputText], so `\n` is pinned too.
 */
class AssociationReportMatrixCliTest {
    private val chr9and10 = testDataPath("tutorial/mdp_genotype_chr9_10.hmp.txt")
    private val traits = testDataPath("tutorial/mdp_traits.txt")
    private val centeredIbs = testDataPath("golden/kinship/centered_ibs.txt")

    private fun run(args: String) = tasselCommand().test("--quiet $args")

    private fun files(directory: Path) = directory.listDirectoryEntries().map { it.name }.sorted()

    /** A file's text as written, which ends with `\n` and has no `\r`. */
    private fun raw(path: Path): String {
        val text = path.readText()
        assertFalse('\r' in text, "$path has \\n line endings only")
        assertTrue(text.endsWith('\n'), "$path ends with a line break")
        return text
    }

    private fun rows(path: Path) = raw(path).trimEnd('\n').split('\n').map { it.split('\t') }

    @Test
    fun aCorrectionChangesOnlyTheModernStatistics() {
        val corrected = tempDirectory("tassel-277-bh")
        val plain = tempDirectory("tassel-277-none")
        val glm = "glm --input $chr9and10 --input $traits --report both"
        assertEquals(0, run("$glm --correction bh --output ${corrected.resolve("run")}").statusCode)
        assertEquals(0, run("$glm --output ${plain.resolve("run")}").statusCode)
        val names =
            listOf("run.association.tsv", "run.association_effects.tsv", "run.glm_genotypes.txt", "run.glm_stats.txt")
        assertEquals(names, files(corrected))
        assertEquals(names, files(plain))

        // TASSEL 5's reports have no adjusted p-values.
        for (name in listOf("run.glm_stats.txt", "run.glm_genotypes.txt")) {
            raw(plain.resolve(name))
            assertContentEquals(plain.resolve(name).readBytes(), corrected.resolve(name).readBytes(), name)
        }
        // The modern reports name every parameter, the correction among them.
        fun uncorrected(lines: List<String>) = lines.map {
            if (it ==
                "##parameter.correction=bh"
            ) {
                "##parameter.correction=none"
            } else {
                it
            }
        }
        val effects = raw(corrected.resolve("run.association_effects.tsv")).lines()
        assertTrue("##parameter.correction=bh" in effects)
        assertEquals(raw(plain.resolve("run.association_effects.tsv")).lines(), uncorrected(effects))
        val statistics = raw(corrected.resolve("run.association.tsv")).lines()
        val unadjusted = raw(plain.resolve("run.association.tsv")).lines()

        // Each trait's lambda GC is in both; the rows differ only in the adjusted cells, which only BH fills.
        val header = unadjusted.first { it.startsWith("trait\t") }.split('\t')
        val adjusted = listOf(header.indexOf("p_adjusted"), header.indexOf("log10_p_adjusted"))
        val withoutCorrection = uncorrected(statistics)
        assertEquals(unadjusted.size, withoutCorrection.size)
        assertEquals(3, unadjusted.count { it.startsWith("##lambda_gc.") })
        var filled = 0
        for ((index, line) in unadjusted.withIndex()) {
            if (line.startsWith("#") || line.startsWith("trait\t") || line.isEmpty()) {
                assertEquals(line, withoutCorrection[index])
                continue
            }
            val before = line.split('\t')
            val after = withoutCorrection[index].split('\t')
            assertEquals(
                before.filterIndexed { i, _ ->
                    i !in adjusted
                },
                after.filterIndexed { i, _ -> i !in adjusted },
            )
            assertTrue(adjusted.all { before[it].isEmpty() }, "no correction, no adjusted cells: line ${index + 1}")
            if (after[header.indexOf("status")] == "ok" && after[header.indexOf("log10_p")].isNotEmpty()) {
                assertTrue(adjusted.all { after[it].isNotEmpty() }, "line ${index + 1}")
                filled++
            }
        }
        assertTrue(filled > 1000, "BH adjusted $filled tests")
    }

    @Test
    fun theOnlyMetadataThatVariesIsTheVersionAndTheFilePaths() {
        val first = tempDirectory("tassel-277-a")
        val second = tempDirectory("tassel-277-b")
        for (directory in listOf(first, second)) {
            val result = run(
                "glm --input $chr9and10 --input $traits --report both --save-to-file " +
                    "--site-file ${directory.resolve("sites")} --allele-file ${directory.resolve("alleles")}",
            )
            assertEquals(0, result.statusCode, result.output)
        }
        assertEquals(listOf("alleles.tsv", "alleles.txt", "sites.tsv", "sites.txt"), files(first))
        for (name in listOf("sites.txt", "alleles.txt")) {
            assertContentEquals(first.resolve(name).readBytes(), second.resolve(name).readBytes(), name)
        }
        for (name in listOf("sites.tsv", "alleles.tsv")) {
            val text = raw(first.resolve(name))
            assertContains(text, "##tassel_version=${tasselVersion()}\n")
            assertContains(text, "##parameter.siteFile=${first.resolve("sites")}\n")
            assertContains(text, "##parameter.alleleFile=${first.resolve("alleles")}\n")
            assertEquals(raw(second.resolve(name)), text.replace(first.toString(), second.toString()), name)
        }
    }

    /**
     * Whether [full], a cell of a report written in full precision, is [rounded], the same cell of TASSEL 5's
     * `-export`: the same text (names, counts, and integers), or a number that rounds to it.
     */
    private fun roundsTo(full: String, rounded: String): Boolean =
        full == rounded || full.toDoubleOrNull()?.let { DoubleFormat.format(it) == rounded } == true

    private fun assertRoundsTo(full: Path, rounded: Path) {
        val written = rows(full)
        val exported = rows(rounded)
        assertEquals(exported.size, written.size, "$full rows")
        assertEquals(exported[0], written[0], "$full header")
        for (row in 1 until written.size) {
            assertEquals(exported[row].size, written[row].size, "$full line ${row + 1}")
            for (column in written[row].indices) {
                assertTrue(
                    roundsTo(written[row][column], exported[row][column]),
                    "$full line ${row + 1} column ${column + 1}: ${written[row][column]} is not " +
                        exported[row][column],
                )
            }
        }
    }

    @Test
    fun streamedTassel5ReportsAreTheExportsInFullPrecision() {
        val directory = tempDirectory("tassel-277-full")
        val mlm = "mlm --input $chr9and10 --input $traits --input $centeredIbs --max-p 0.5"
        assertEquals(0, run("$mlm --output-file ${directory.resolve("streamed")}").statusCode)
        assertEquals(0, run("$mlm --output ${directory.resolve("exported")}").statusCode)
        val glm = "glm --input $chr9and10 --input $traits"
        assertEquals(0, run("$glm --save-to-file --site-file ${directory.resolve("sites")}").statusCode)
        assertEquals(0, run("$glm --output ${directory.resolve("glm")}").statusCode)

        assertRoundsTo(
            directory.resolve("streamed.mlm_statistics.txt"),
            directory.resolve("exported.mlm_statistics.txt"),
        )
        assertRoundsTo(directory.resolve("streamed.mlm_effects.txt"), directory.resolve("exported.mlm_effects.txt"))
        assertRoundsTo(directory.resolve("sites.txt"), directory.resolve("glm.glm_stats.txt"))
        assertTrue(rows(directory.resolve("streamed.mlm_statistics.txt")).any { row -> row.any { 'E' in it } })
        // The residuals have one spelling.
        for (trait in listOf("EarHT", "dpoll", "EarDia")) {
            val name = "residuals_$trait.txt"
            raw(directory.resolve("streamed.$name"))
            assertContentEquals(
                directory.resolve("exported.$name").readBytes(),
                directory.resolve("streamed.$name").readBytes(),
                name,
            )
        }
    }

    @Test
    fun fastAssociationAtTheDefaultThresholdStreamsTheRowsItExports() {
        val directory = tempDirectory("tassel-277-fast")
        val inputs = "--input $chr9and10 --input ${testDataPath("phenotype/mdp_traits_nomissing.txt")} " +
            "--input ${testDataPath("tutorial/mdp_population_structure.txt")} --covariates Q1,Q2"
        assertEquals(0, run("fast-association $inputs --output ${directory.resolve("run")}").statusCode)
        assertEquals(
            0,
            run("fast-association $inputs --write-to-file --output-file ${directory.resolve("sparse")}").statusCode,
        )
        assertRoundsTo(directory.resolve("sparse.txt"), directory.resolve("run.fast_association.txt"))
        val kept = rows(directory.resolve("sparse.txt")).drop(1)
        assertTrue(kept.size > 1, "maxP 0.001 keeps ${kept.size} pairs")
        assertTrue(kept.all { it[6].toDouble() <= 0.001 })
    }

    @Test
    fun aRefusedRunLeavesTheDirectoryAsItWas() {
        val directory = tempDirectory("tassel-277-refused")
        // An unrelated file and earlier reports at every path the two runs claim (tassel-6#304).
        val before = mapOf(
            "notes.txt" to "keep\n",
            "x.txt" to "an earlier x.txt\n",
            "out.tsv.txt" to "an earlier out.tsv.txt\n",
            "out.tsv" to "an earlier out.tsv\n",
            "out.txt" to "an earlier out.txt\n",
        )
        for ((name, text) in before) directory.resolve(name).writeText(text)
        fun assertAsItWas() {
            assertEquals(before.keys.sorted(), files(directory))
            for ((name, text) in before) assertEquals(text, directory.resolve(name).readText(), name)
        }

        // Both TASSEL 5 reports would go to x.txt.
        val legacy = run(
            "glm --input $chr9and10 --input $traits --save-to-file --site-file ${directory.resolve("x")} " +
                "--allele-file ${directory.resolve("x.txt")}",
        )
        assertEquals(EXIT_USER_ERROR, legacy.statusCode, legacy.output)
        assertContains(legacy.output, "Two reports would be written to ${directory.resolve("x.txt")}")
        assertAsItWas()

        // The modern statistics and effects would both go to out.tsv.
        val modern = run(
            "glm --input $chr9and10 --input $traits --report both --save-to-file " +
                "--site-file ${directory.resolve("out.tsv")} --allele-file ${directory.resolve("out")}",
        )
        assertEquals(EXIT_USER_ERROR, modern.statusCode, modern.output)
        assertContains(modern.output, "Two reports would be written to ${directory.resolve("out.tsv")}")
        assertAsItWas()
    }

    @Test
    fun aFailedRunKeepsEarlierReports() {
        val directory = tempDirectory("tassel-308-failed")
        // Earlier reports at paths both runs write, the first trait's residuals among them (tassel-6#308).
        val before = mapOf(
            "sites.txt" to "an earlier sites.txt\n",
            "run.mlm_statistics.txt" to "an earlier run.mlm_statistics.txt\n",
            "run.association.tsv" to "an earlier run.association.tsv\n",
            "run.residuals_EarHT.txt" to "an earlier run.residuals_EarHT.txt\n",
        )
        for ((name, text) in before) directory.resolve(name).writeText(text)
        val alleles = directory.resolve("alleles.txt").createDirectory()
        val residuals = directory.resolve("run.residuals_dpoll.txt").createDirectory()
        fun assertKept() {
            assertEquals((before.keys + listOf(alleles.name, residuals.name)).sorted(), files(directory))
            for ((name, text) in before) assertEquals(text, directory.resolve(name).readText(), name)
        }

        // A directory at a report path refuses the run before it reads a marker.
        val refused = run(
            "glm --input $chr9and10 --input $traits --save-to-file --site-file ${directory.resolve("sites")} " +
                "--allele-file ${directory.resolve("alleles")}",
        )
        assertEquals(EXIT_USER_ERROR, refused.statusCode, refused.output)
        assertContains(refused.output, "Cannot write a report to $alleles, which is a directory")
        assertKept()

        // The second trait's residuals cannot replace a directory, so the run fails as that trait's null model
        // arrives, after it has written the first trait's rows and residuals to temporary files.
        val failed = run(
            "mlm --input $chr9and10 --input $traits --input $centeredIbs --report both " +
                "--output-file ${directory.resolve("run")}",
        )
        assertEquals(EXIT_USER_ERROR, failed.statusCode, failed.output)
        assertContains(failed.output, "Cannot write a report to $residuals, which is a directory")
        assertKept()
    }
}
