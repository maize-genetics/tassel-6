package net.maizegenetics.tassel.cli

import com.github.ajalt.clikt.testing.test
import kotlin.test.Test
import kotlin.test.assertEquals
import kotlin.test.assertNotEquals
import kotlin.test.assertTrue

/** `tassel dev association-report-bench` (#276): the run, every replay, the summary, and the checksums, per operation. */
class AssociationReportBenchTest {
    private val directory = tempDirectory("tassel-association-report-bench")
    private val genotypes = directory.resolve("sim.hmp.txt")
    private val phenotype = directory.resolve("sim.phenotype.txt")
    private val kinship = directory.resolve("sim.kinship.txt")

    private fun simulate() {
        val simulated = tasselCommand().test(
            "--quiet dev simulate --taxa 30 --sites 40 --traits 2 --kinship --seed 3 --output $genotypes",
        )
        assertEquals(0, simulated.statusCode, simulated.output)
    }

    @Test
    fun replaysEachOperationsReportsByteForByte() {
        simulate()
        val out = directory.resolve("out")
        // (arguments, files written)
        val cases = listOf(
            "--operation glm -i $genotypes -i $phenotype --set saveToFile=true --set siteFile=$out/glm.txt " +
                "--set alleleFile=$out/glm_effects.txt --set report=both --set correction=bh" to 4,
            "--operation mlm -i $genotypes -i $phenotype -i $kinship --set outputFile=$out/mlm" to 4,
            "--operation fast-association -i $genotypes -i $phenotype --set maxP=1 --set writeToFile=true " +
                "--set outputFile=$out/fast.txt" to 1,
        )
        for ((case, files) in cases) {
            val result = tasselCommand().test("--quiet dev association-report-bench $case --runs 2 --replay-dir $out/r")
            assertEquals(0, result.statusCode, result.output)
            val lines = result.output.trimEnd('\n').split('\n')
            assertEquals(5 + files, lines.size, result.output)
            assertTrue(lines[0].startsWith("run=analysis total="), lines[0])
            assertTrue(lines[1].startsWith("pass=warmup wall="), lines[1])
            assertTrue(lines[2].startsWith("pass=1 ") && lines[3].startsWith("pass=2 "), result.output)
            val fields = listOf(" rows_per_s=", " mib_per_s=", " alloc_mib=", " gc_count=", " spill_bytes=", " format=")
            for (field in fields) assertTrue(lines[2].contains(field), "$field in ${lines[2]}")
            assertTrue(lines[4].contains(" median=") && lines[4].endsWith("files=$files identical=true"), lines[4])
            assertTrue(lines.drop(5).all { it.startsWith("file=") && it.endsWith(" identical=true") }, result.output)
            val rows = Regex(" rows=([0-9]+) ").find(lines[2])!!.groupValues[1].toLong()
            assertTrue(rows > 0, lines[2])
        }
    }

    @Test
    fun refusesAnOperationThatStreamsNothing() {
        simulate()
        val result = tasselCommand().test(
            "--quiet dev association-report-bench --operation glm -i $genotypes -i $phenotype " +
                "--replay-dir ${directory.resolve("r")}",
        )
        assertNotEquals(0, result.statusCode, result.output)
        assertTrue(result.output.contains("replays streamed reports"), result.output)
    }
}
