package net.maizegenetics.tassel.cli

import com.github.ajalt.clikt.testing.test
import java.io.ByteArrayOutputStream
import java.io.PrintStream
import java.nio.file.Path
import kotlin.io.path.listDirectoryEntries
import kotlin.io.path.name
import kotlin.test.Test
import kotlin.test.assertContains
import kotlin.test.assertEquals

/**
 * `tassel blues` end to end: TASSEL 5's `-FixedEffectLMPlugin -phenoOnly true`, written as TASSEL 5's `BLUEs_…` and
 * `Phenotype_ANOVA_…` data sets and held to the `glm-phenotype-only` goldens (#193) through [Tassel5Reports]: the BLUEs
 * at the MANIFEST's phenotype tolerance, rows in any order, and the ANOVA cell by cell as `-export` rounds it, with
 * departure D5 (`F` and `errorMS` of unreplicated taxa) set aside.
 */
class BluesCliTest {
    private fun run(args: String) = tasselCommand().test("--quiet $args")

    private fun files(directory: Path) = directory.listDirectoryEntries().map { it.name }.sorted()

    private fun matchesTheGoldens(name: String, input: String) {
        val directory = tempDirectory("tassel-blues")
        val result = run("blues --input ${testDataPath(input)} --output ${directory.resolve(name)}")
        assertEquals(0, result.statusCode, result.output)

        assertEquals(listOf("$name.blues.txt", "$name.phenotype_anova.txt"), files(directory))
        Tassel5Reports.assertPhenotypeMatches(
            "glm-phenotype-only/$name.blues.txt",
            outputText(directory.resolve("$name.blues.txt")),
        )
        Tassel5Reports.assertMatches(
            "glm-phenotype-only/$name.anova",
            outputText(directory.resolve("$name.phenotype_anova.txt")),
        )
    }

    @Test
    fun replicatedTaxaMatchTassel5() = matchesTheGoldens("earht_with_rep", "phenotype/earht_with_rep.txt")

    @Test
    fun unreplicatedTaxaMatchTassel5ExceptTheNoiseCells() = matchesTheGoldens("mdp_traits", "tutorial/mdp_traits.txt")

    @Test
    fun factorCovariateAndMissingValuesMatchTassel5() =
        matchesTheGoldens("synthetic", "association/glm_phenotype_only.txt")

    @Test
    fun standardOutputHoldsTheBluesThenTheAnova() {
        // The result is written to System.out, which Clikt's test recorder does not capture.
        val previous = System.out
        val buffer = ByteArrayOutputStream()
        System.setOut(PrintStream(buffer, true, Charsets.UTF_8))
        try {
            val result = run("blues --input ${testDataPath("phenotype/earht_with_rep.txt")}")
            assertEquals(0, result.statusCode, result.output)
        } finally {
            System.setOut(previous)
        }
        val lines = normalizeLineEndings(buffer.toString(Charsets.UTF_8)).lines()
        assertEquals("<Phenotype>", lines[0])
        val anova = lines.indexOf(testDataText("golden/glm-phenotype-only/earht_with_rep.anova.txt").lines()[0])
        // Three header lines and 30 taxa, then the ANOVA header and its one row.
        assertEquals(33, anova, lines.joinToString("\n"))
        assertEquals("earht", lines[anova + 1].substringBefore('\t'))
    }

    @Test
    fun glmPointsPhenotypeOnlyRunsAtBlues() {
        val traits = testDataPath("tutorial/mdp_traits.txt")
        val genotypes = testDataPath("tutorial/mdp_genotype_chr9_10.hmp.txt")
        val phenoOnly = run("glm --input $genotypes --input $traits --phenotype-only --output ${tempDirectory("x")}")
        assertEquals(EXIT_USER_ERROR, phenoOnly.statusCode, phenoOnly.output)
        assertContains(phenoOnly.output, "the blues operation's")
        // TASSEL 5 turns phenoOnly on by itself for a phenotype without genotypes.
        val noGenotypes = run("glm --input $traits --output ${tempDirectory("x")}")
        assertEquals(EXIT_USER_ERROR, noGenotypes.statusCode, noGenotypes.output)
        assertContains(noGenotypes.output, "use the blues operation")
    }
}
