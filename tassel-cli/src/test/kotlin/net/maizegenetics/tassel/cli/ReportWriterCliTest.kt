package net.maizegenetics.tassel.cli

import com.github.ajalt.clikt.testing.test
import java.nio.file.Files
import java.nio.file.Path
import kotlin.io.path.isDirectory
import kotlin.io.path.listDirectoryEntries
import kotlin.io.path.name
import kotlin.test.Test
import kotlin.test.assertContentEquals
import kotlin.test.assertEquals
import kotlin.test.assertNotEquals
import kotlin.test.assertTrue

/**
 * The root command's `--report-writer` (tassel-6#280): GLM, MLM, and FastAssociation write the same report bytes with
 * the reports written on the scan's thread (`sync`), beside the scan (`overlapped`), and by default; only `overlapped`
 * waits for a writer; and a run refused for a report path leaves the directory as it was either way.
 */
class ReportWriterCliTest {
    private val directory = tempDirectory("tassel-report-writer")
    private val genotypes = testDataPath("tutorial/mdp_genotype_chr9_10.hmp.txt")
    private val traits = testDataPath("tutorial/mdp_traits.txt")
    private val structure = testDataPath("tutorial/mdp_population_structure.txt")
    private val phenotypes = "-i $genotypes -i $traits -i $structure --covariates Q1,Q2"

    private fun files(run: Path): Map<String, ByteArray> =
        run.listDirectoryEntries().filter { !it.isDirectory() }.sortedBy { it.name }
            .associate { it.name to Files.readAllBytes(it) }

    /**
     * Runs [command] (with OUT for its output directory) by default and with each writer, and checks that all three
     * wrote the same bytes to at least [reports] files, and that only `overlapped` waited for a writer.
     */
    private fun sameEveryWay(command: String, reports: Int = 2) {
        val written = listOf("", "--report-writer sync", "--report-writer overlapped").associateWith { flag ->
            val out = directory.resolve("out")
            out.toFile().deleteRecursively()
            val profile = directory.resolve("profile.tsv")
            val result = tasselCommand().test(
                "--quiet $flag --stage-profile $profile ${command.replace("OUT", out.toString())}",
            )
            assertEquals(0, result.statusCode, "$flag: ${result.output}")
            val waits = Files.readAllLines(profile).map { it.split('\t') }.single { it[0] == "wait" }[3].toLong()
            when (flag) {
                "--report-writer sync" -> assertEquals(0, waits, "a synchronous run waited for a writer")
                "--report-writer overlapped" -> assertTrue(waits > 0, "an overlapped run never waited for its writer")
            }
            files(out)
        }
        val first = written.values.first()
        assertTrue(first.size >= reports, first.keys.toString())
        for ((flag, files) in written) {
            assertEquals(first.keys, files.keys, flag)
            first.forEach { (name, bytes) -> assertContentEquals(bytes, files.getValue(name), "$flag: $name") }
        }
    }

    @Test
    fun glmWritesTheSameReportsEitherWay() = sameEveryWay(
        "glm $phenotypes --report both --correction bh --save-to-file --site-file OUT/glm.txt " +
            "--allele-file OUT/glm_effects.txt",
    )

    @Test
    fun mlmWritesTheSameReportsEitherWay() {
        val kinship = directory.resolve("kinship.txt")
        val made = tasselCommand().test("--quiet kinship -i $genotypes -o $kinship")
        assertEquals(0, made.statusCode, made.output)
        sameEveryWay(
            "mlm $phenotypes -i $kinship --kinship-tolerance 0.01 --report both --correction bh --output-file OUT/mlm",
        )
    }

    @Test
    fun fastAssociationWritesTheSameReportEitherWay() {
        // FastAssociation takes complete traits only.
        val complete = testDataPath("phenotype/mdp_traits_nomissing.txt")
        sameEveryWay(
            "fast-association -i $genotypes -i $complete -i $structure --covariates Q1,Q2 --max-p 1 --write-to-file " +
                "--output-file OUT/fast.txt",
            reports = 1,
        )
    }

    @Test
    fun aRunRefusedForAReportPathLeavesTheDirectoryAsItWasEitherWay() {
        for (writer in listOf("sync", "overlapped")) {
            val out = directory.resolve("refused-$writer")
            Files.createDirectories(out.resolve("glm_effects.txt"))
            Files.writeString(out.resolve("glm.txt"), "an earlier report\n")
            val result = tasselCommand().test(
                "--quiet --report-writer $writer glm $phenotypes --save-to-file --site-file $out/glm.txt " +
                    "--allele-file $out/glm_effects.txt",
            )
            assertNotEquals(0, result.statusCode, writer)
            assertEquals(listOf("glm.txt", "glm_effects.txt"), out.listDirectoryEntries().map { it.name }.sorted())
            assertEquals("an earlier report\n", Files.readString(out.resolve("glm.txt")), writer)
            assertEquals(emptyList(), out.resolve("glm_effects.txt").listDirectoryEntries(), writer)
        }
    }
}
