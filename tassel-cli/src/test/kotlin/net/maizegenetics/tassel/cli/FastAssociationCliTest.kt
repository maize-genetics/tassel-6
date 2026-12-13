package net.maizegenetics.tassel.cli

import com.github.ajalt.clikt.testing.test
import net.maizegenetics.tassel.table.DoubleFormat
import java.io.ByteArrayOutputStream
import java.io.PrintStream
import java.nio.file.Path
import kotlin.io.path.listDirectoryEntries
import kotlin.io.path.name
import kotlin.test.Test
import kotlin.test.assertContains
import kotlin.test.assertEquals

/**
 * `tassel fast-association` end to end (#246): the repeated `--input` of genotypes, phenotypes, and covariates, the
 * in-memory report written against TASSEL 5's `fast-association-tutorial/missing.max-p-1` golden through
 * [Tassel5Reports], and `--write-to-file`, which streams the same rows at full precision; and the same with
 * `--encoding additive-dominance` against `fast-association-dominance-tutorial/missing.max-p-1` (#248).
 */
class FastAssociationCliTest {
    private val genotypes = testDataPath("tutorial/mdp_genotype_chr9_10.hmp.txt")
    private val traits = testDataPath("phenotype/mdp_traits_nomissing.txt")
    private val structure = testDataPath("tutorial/mdp_population_structure.txt")

    // -excludeLastTrait drops Q3 in the TASSEL 5 recipe, since Q1 + Q2 + Q3 = 1.
    private val inputs = "--input $genotypes --input $traits --input $structure --covariates Q1,Q2"

    private val header = "Trait\tMarker\tChr\tPos\tdf\tr2\tp"

    private fun run(args: String) = tasselCommand().test("--quiet fast-association $inputs $args")

    private fun files(directory: Path) = directory.listDirectoryEntries().map { it.name }.sorted()

    private fun rows(path: Path) = outputText(path).trimEnd('\n').split('\n').map { it.split('\t') }

    @Test
    fun theHelpNamesTheOptions() {
        val help = flat(tasselCommand().test("fast-association --help").output)
        val options = listOf(
            "--input",
            "--traits",
            "--covariates",
            "--factors",
            "--encoding",
            "--missing-genotypes",
            "--max-p",
            "--write-to-file",
            "--output-file",
            "--max-threads",
            "--output",
        )
        for (option in options) assertContains(help, option)
    }

    @Test
    fun aMultiTraitScanStreamsTheRowsItHoldsInMemory() {
        val directory = tempDirectory("tassel-fast")
        val memory = run("--max-p 1 --output ${directory.resolve("run")}")
        assertEquals(0, memory.statusCode, memory.output)
        val held = directory.resolve("run.fast_association.txt")
        Tassel5Reports.assertMatches("fast-association-tutorial/missing.max-p-1", outputText(held))

        val stderr = captureStderr {
            val streamed = tasselCommand().test(
                "fast-association $inputs --max-p 1 --write-to-file --output-file ${directory.resolve("stream")}",
            )
            assertEquals(0, streamed.statusCode, streamed.output)
            // The report went to its file as the scan ran, so nothing is left for standard output.
            assertEquals("", streamed.stdout)
        }
        assertContains(stderr, "tassel: wrote ${directory.resolve("stream.txt")}")
        assertEquals(listOf("run.fast_association.txt", "stream.txt"), files(directory))

        val inMemory = rows(held)
        val written = rows(directory.resolve("stream.txt"))
        assertEquals(header, written.first().joinToString("\t"))
        assertEquals(
            testDataText("golden/fast-association-tutorial/missing.max-p-1.full.txt").lines().first(),
            written.first().joinToString("\t"),
        )
        assertEquals(listOf("EarHT", "dpoll", "EarDia"), inMemory.drop(1).map { it[0] }.distinct())
        assertEquals(inMemory.size, written.size)
        // writeToFile writes r2 and p in full, as TASSEL 5 does; -export rounds them.
        for (row in 1 until inMemory.size) {
            assertEquals(inMemory[row].take(5), written[row].take(5), "line ${row + 1}")
            for (column in 5..6) {
                val rounded = DoubleFormat.format(written[row][column].toDouble())
                assertEquals(inMemory[row][column], rounded, "line ${row + 1}")
            }
        }
    }

    /**
     * TASSEL 5's EqtlAssociationPlugin scan (#248): its report in memory, where `df` is the df each test uses (TASSEL 5
     * writes 1, departure F1), and the same rows streamed at full precision.
     */
    @Test
    fun anAdditiveDominanceScanStreamsTheRowsItHoldsInMemory() {
        val directory = tempDirectory("tassel-fast-dominance")
        val model = "--encoding additive-dominance --max-p 1"
        val memory = run("$model --output ${directory.resolve("run")}")
        assertEquals(0, memory.statusCode, memory.output)
        val held = directory.resolve("run.fast_association.txt")
        Tassel5Reports.assertMatches("fast-association-dominance-tutorial/missing.max-p-1", outputText(held))
        val streamed = run("$model --write-to-file --output-file ${directory.resolve("stream")}")
        assertEquals(0, streamed.statusCode, streamed.output)
        assertEquals(listOf("run.fast_association.txt", "stream.txt"), files(directory))

        val inMemory = rows(held)
        val written = rows(directory.resolve("stream.txt"))
        assertEquals(inMemory.size, written.size)
        assertEquals(setOf("1", "2"), written.drop(1).map { it[4] }.toSet())
        for (row in 1 until inMemory.size) {
            assertEquals(inMemory[row].take(5), written[row].take(5), "line ${row + 1}")
            for (column in 5..6) {
                val rounded = DoubleFormat.format(written[row][column].toDouble())
                assertEquals(inMemory[row][column], rounded, "line ${row + 1}")
            }
        }
    }

    @Test
    fun aThresholdThatKeepsNoRowsStillWritesTheHeader() {
        val directory = tempDirectory("tassel-fast-none")
        // The smallest p of this scan is about 2e-5.
        val memory = run("--max-p 1e-6 --output ${directory.resolve("run")}")
        assertEquals(0, memory.statusCode, memory.output)
        val streamed = run("--max-p 1e-6 --write-to-file --output-file ${directory.resolve("stream.txt")}")
        assertEquals(0, streamed.statusCode, streamed.output)

        assertEquals(listOf("run.fast_association.txt", "stream.txt"), files(directory))
        assertEquals("$header\n", outputText(directory.resolve("run.fast_association.txt")))
        assertEquals("$header\n", outputText(directory.resolve("stream.txt")))
    }

    @Test
    fun theOptionsAreChecked() {
        val noFile = run("--write-to-file --output ${tempDirectory("x").resolve("run")}")
        assertEquals(EXIT_USER_ERROR, noFile.statusCode, noFile.output)
        assertContains(noFile.output, "writeToFile writes the results to outputFile")

        val drop = run("--missing-genotypes drop --output ${tempDirectory("x").resolve("run")}")
        assertEquals(EXIT_USER_ERROR, drop.statusCode, drop.output)
        assertContains(drop.output, "use glm with encoding = additive")

        val genotype = run("--encoding genotype --output ${tempDirectory("x").resolve("run")}")
        assertEquals(EXIT_USER_ERROR, genotype.statusCode, genotype.output)
        assertContains(genotype.output, "For encoding = genotype, use glm")

        // Without writeToFile, TASSEL 5 ignores outputFile; so does TASSEL 6, and says so.
        val directory = tempDirectory("tassel-fast-ignored")
        val stderr = captureStderr {
            val result = run("--output-file ${directory.resolve("s")} --output ${directory.resolve("run")}")
            assertEquals(0, result.statusCode, result.output)
        }
        assertContains(stderr, "fast-association: outputFile is written only with writeToFile")
        assertEquals(listOf("run.fast_association.txt"), files(directory))
    }

    private fun flat(text: String) = text.replace(Regex("\\s+"), " ")

    /** [CliLog.warn] writes to [System.err], which Clikt's test recorder does not capture. */
    private fun captureStderr(block: () -> Unit): String {
        val previous = System.err
        val buffer = ByteArrayOutputStream()
        System.setErr(PrintStream(buffer, true, Charsets.UTF_8))
        try {
            block()
            return buffer.toString(Charsets.UTF_8)
        } finally {
            System.setErr(previous)
        }
    }
}
