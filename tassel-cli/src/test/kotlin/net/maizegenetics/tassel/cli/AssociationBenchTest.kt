package net.maizegenetics.tassel.cli

import com.github.ajalt.clikt.testing.test
import kotlin.test.Test
import kotlin.test.assertEquals
import kotlin.test.assertNotEquals
import kotlin.test.assertTrue

/** `tassel dev association-bench` (#206): every timed run and the summary, for each operation it times. */
class AssociationBenchTest {
    private val directory = tempDirectory("tassel-association-bench")
    private val genotypes = directory.resolve("sim.hmp.txt")
    private val phenotype = directory.resolve("sim.phenotype.txt")
    private val kinship = directory.resolve("sim.kinship.txt")

    private fun simulate() {
        val simulated = tasselCommand().test(
            "--quiet dev simulate --taxa 30 --sites 40 --traits 2 --kinship --seed 3 --output $genotypes",
        )
        assertEquals(0, simulated.statusCode, simulated.output)
    }

    private fun bench(args: String): List<String> {
        val result = tasselCommand().test("--quiet dev association-bench $args")
        assertEquals(0, result.statusCode, result.output)
        return result.output.trimEnd('\n').split('\n')
    }

    @Test
    fun timesEachOperationAndPrintsEveryRun() {
        simulate()
        // Two traits by 40 markers, every pair reported at maxP 1; TASSEL 5's MLM report adds a null-model row per trait.
        val cases = listOf(
            "--operation glm -i $genotypes -i $phenotype --set encoding=additive" to 80,
            "--operation fast-association -i $genotypes -i $phenotype --set maxP=1" to 80,
            "--operation mlm -i $genotypes -i $phenotype -i $kinship" to 82,
        )
        for ((case, rows) in cases) {
            val lines = bench("$case --runs 2")
            assertEquals(4, lines.size, lines.joinToString("\n"))
            assertTrue(lines[0].startsWith("run=warmup total="), lines[0])
            assertTrue(lines[1].startsWith("run=1 "), lines[1])
            assertTrue(lines[2].startsWith("run=2 "), lines[2])
            val summary = lines[3]
            assertTrue(summary.contains("median=") && summary.contains("model=") && summary.contains("test="), summary)
            assertTrue(summary.endsWith("rows=$rows"), summary)
            // The null model is fitted between the progress reports of mlm's scan and counts as model time.
            val model = Regex(" model=([0-9.]+) ").find(summary)!!.groupValues[1].toDouble()
            if (case.startsWith("--operation mlm")) assertTrue(model > 0.0, summary)
        }
    }

    /** `--scan-profile` (#282) writes every run's scan and worker measures, and only `fast-association` has them. */
    @Test
    fun writesAScanProfile() {
        simulate()
        val file = directory.resolve("scan.tsv")
        val inputs = "-i $genotypes -i $phenotype --runs 1 --scan-profile $file"
        val lines = bench("--operation fast-association $inputs --set maxP=1 --set maxThreads=1")
        assertTrue(lines.last().endsWith("rows=80"), lines.last())
        val rows = file.toFile().readLines().map { it.split('\t') }
        assertEquals(listOf("run", "scope", "measure", "value"), rows[0])
        assertEquals(setOf("warmup", "1"), rows.drop(1).map { it[0] }.toSet())
        assertEquals(setOf("scan", "worker.0"), rows.drop(1).map { it[1] }.toSet())
        val measured = rows.filter { it[0] == "1" }.associate { (it[1] to it[2]) to it[3] }
        assertEquals("80", measured["scan" to "tests"])
        assertEquals("80", measured["scan" to "records"])
        assertEquals("40", measured["worker.0" to "markers"])

        val refused = tasselCommand().test("--quiet dev association-bench --operation glm $inputs")
        assertNotEquals(0, refused.statusCode, refused.output)
    }

    @Test
    fun refusesStreamedReports() {
        simulate()
        val result = tasselCommand().test(
            "--quiet dev association-bench --operation glm -i $genotypes -i $phenotype --set saveToFile=true",
        )
        assertNotEquals(0, result.statusCode, result.output)
    }
}
