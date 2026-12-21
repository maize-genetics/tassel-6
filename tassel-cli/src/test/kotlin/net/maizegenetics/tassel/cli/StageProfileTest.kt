package net.maizegenetics.tassel.cli

import com.github.ajalt.clikt.testing.test
import java.nio.file.Files
import java.nio.file.Path
import kotlin.io.path.listDirectoryEntries
import kotlin.io.path.name
import kotlin.test.Test
import kotlin.test.assertContentEquals
import kotlin.test.assertEquals
import kotlin.test.assertTrue

/**
 * The root command's `--stage-profile` (#276): the same files with it as without, for streamed reports and for a result
 * the CLI writes, and a profile whose stages add up and whose bytes are the files'.
 */
class StageProfileTest {
    private val directory = tempDirectory("tassel-stage-profile")
    private val genotypes = directory.resolve("sim.hmp.txt")
    private val phenotype = directory.resolve("sim.phenotype.txt")

    /**
     * Runs `glm` with [output] (the options naming where it writes, under OUT) without and then with a profile. Both
     * write to the same paths: the modern reports' header records them.
     */
    private fun bothWays(output: String): Map<String, Double> {
        val profile = directory.resolve("profile.tsv")
        val out = directory.resolve("out")
        val written = listOf("", "--stage-profile $profile ").map { flag ->
            out.toFile().deleteRecursively()
            val result = tasselCommand().test(
                "--quiet $flag glm -i $genotypes -i $phenotype --report both --correction bh " +
                    output.replace("OUT", out.toString()),
            )
            assertEquals(0, result.statusCode, result.output)
            files(out).associate { it.name to Files.readAllBytes(it) }
        }
        val (off, on) = written
        assertEquals(off.keys, on.keys)
        assertTrue(off.size >= 2, off.keys.toString())
        off.forEach { (name, bytes) -> assertContentEquals(bytes, on.getValue(name), name) }

        val lines = Files.readAllLines(profile).map { it.split('\t') }
        assertEquals(listOf("measure", "kind", "seconds", "calls", "bytes", "rows"), lines[0])
        val total = lines[1]
        assertEquals("total", total[0])
        assertEquals(on.values.sumOf { it.size.toLong() }, total[4].toLong())
        val stages = lines.filter { it[1] == "stage" }
        assertEquals(total[2].toDouble(), stages.sumOf { it[2].toDouble() }, 2e-5)
        return lines.drop(1).associate { it[0] to it[3].toDouble() }
    }

    private fun files(run: Path): List<Path> = run.listDirectoryEntries().sortedBy { it.name }

    @Test
    fun streamedReportsAreTheSameWithAProfile() {
        simulated()
        val calls = bothWays("--save-to-file --site-file OUT/glm.txt --allele-file OUT/glm_effects.txt")
        for (stage in listOf("other", "read", "align", "analysis")) {
            assertTrue(calls.getValue(stage) >= 1.0, "$stage: $calls")
        }
        // GLM writes its reports on a writer beside the scan by default (#280), whose stages are its own.
        for (stage in listOf("format", "write", "replay", "close")) {
            assertTrue(calls.getValue(stage) + calls.getOrDefault("writer_$stage", 0.0) >= 1.0, "$stage: $calls")
        }
        assertEquals(1.0, calls.getValue("output"))
    }

    @Test
    fun aWrittenResultIsTheSameWithAProfile() {
        simulated()
        val calls = bothWays("--output OUT/run")
        assertEquals(0.0, calls.getValue("format"))
        assertEquals(1.0, calls.getValue("output"))
        assertTrue(calls.getValue("report_io") > 0.0, calls.toString())
    }

    private fun simulated() {
        val simulated = tasselCommand().test(
            "--quiet dev simulate --taxa 30 --sites 40 --traits 2 --seed 3 --output $genotypes",
        )
        assertEquals(0, simulated.statusCode, simulated.output)
    }
}
