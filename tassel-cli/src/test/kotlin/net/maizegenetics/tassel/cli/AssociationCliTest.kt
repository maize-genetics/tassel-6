package net.maizegenetics.tassel.cli

import com.github.ajalt.clikt.testing.test
import java.io.ByteArrayOutputStream
import java.io.PrintStream
import java.nio.file.Path
import kotlin.io.path.exists
import kotlin.io.path.listDirectoryEntries
import kotlin.io.path.name
import kotlin.test.Test
import kotlin.test.assertContains
import kotlin.test.assertEquals
import kotlin.test.assertTrue

/**
 * `tassel glm` and `tassel mlm` end to end (#200): repeatable `--input` for genotypes, phenotypes, and a kinship, and
 * the reports written against the TASSEL 5 goldens of #188 (`glm-tutorial`) and #195 (`mlm-p3d`), through
 * [Tassel5Reports].
 */
class AssociationCliTest {
    private val genotypes = testDataPath("tutorial/mdp_genotype.hmp.txt")
    private val traits = testDataPath("tutorial/mdp_traits.txt")
    private val structure = testDataPath("tutorial/mdp_population_structure.txt")
    private val tutorialKinship = testDataPath("tutorial/mdp_kinship.txt")
    private val centeredIbs = testDataPath("golden/kinship/centered_ibs.txt")

    private fun run(args: String) = tasselCommand().test("--quiet $args")

    private fun files(directory: Path) = directory.listDirectoryEntries().map { it.name }.sorted()

    @Test
    fun glmOnTheTutorialWritesTassel5sReports() {
        val directory = tempDirectory("tassel-glm")
        // -excludeLastTrait drops Q3 in the TASSEL 5 recipe, since Q1 + Q2 + Q3 = 1.
        val result = run(
            "glm --input $genotypes --input $traits --input $structure --covariates Q1,Q2 " +
                "--output ${directory.resolve("tutorial")}",
        )
        assertEquals(0, result.statusCode, result.output)

        assertEquals(listOf("tutorial.glm_genotypes.txt", "tutorial.glm_stats.txt"), files(directory))
        Tassel5Reports.assertMatches(
            "glm-tutorial/mdp_traits.stats",
            outputText(directory.resolve("tutorial.glm_stats.txt")),
        )
        Tassel5Reports.assertMatches(
            "glm-tutorial/mdp_traits.effects",
            outputText(directory.resolve("tutorial.glm_genotypes.txt")),
        )
    }

    /** TASSEL 5's `mlm-p3d` genotypes: chromosomes 9 and 10, `-FilterSiteBuilderPlugin -siteMinAlleleFreq 0.05`. */
    private val filtered: String by lazy {
        val output = tempDirectory("tassel-mlm-sites").resolve("chr9_10_maf.hmp.txt")
        val result = run(
            "filter-sites --input ${testDataPath("tutorial/mdp_genotype_chr9_10.hmp.txt")} --min-maf 0.05 " +
                "--output $output",
        )
        assertEquals(0, result.statusCode, result.output)
        output.toString()
    }

    private fun mlmMatchesTheGoldens(kinshipName: String, kinship: String, withQ: Boolean, extra: String = "") {
        val label = "mlm-p3d/$kinshipName.${if (withQ) "q" else "noq"}"
        val directory = tempDirectory("tassel-mlm")
        val base = directory.resolve("run")
        val covariates = if (withQ) "--input $structure --covariates Q1,Q2" else ""
        // The kinship comes last here and first in TASSEL 5's -combine; inputs are matched by type, not position.
        val result = run("mlm --input $filtered --input $traits $covariates --input $kinship $extra --output $base")
        assertEquals(0, result.statusCode, result.output)

        val traitNames = listOf("EarHT", "dpoll", "EarDia")
        assertEquals(
            listOf("run.mlm_effects.txt", "run.mlm_statistics.txt") +
                traitNames.map { "run.residuals_$it.txt" }.sorted(),
            files(directory),
            label,
        )
        Tassel5Reports.assertMatches("$label.stats", outputText(directory.resolve("run.mlm_statistics.txt")))
        Tassel5Reports.assertMatches("$label.effects", outputText(directory.resolve("run.mlm_effects.txt")))
        for (trait in traitNames) {
            Tassel5Reports.assertResidualsMatch(
                label,
                traitNames,
                trait,
                outputText(directory.resolve("run.residuals_$trait.txt")),
            )
        }
    }

    // TASSEL 5's tutorial kinship is indefinite, so it takes kinshipTolerance (the maintainer's decision on #196).

    @Test
    fun mlmWithTheTutorialKinshipAndPopulationStructure() =
        mlmMatchesTheGoldens("mdp_kinship", tutorialKinship, withQ = true, extra = "--kinship-tolerance 0.01")

    @Test
    fun mlmWithTheTutorialKinship() =
        mlmMatchesTheGoldens("mdp_kinship", tutorialKinship, withQ = false, extra = "--kinship-tolerance 0.01")

    @Test
    fun mlmWithCenteredIbsAndPopulationStructure() = mlmMatchesTheGoldens("centered_ibs", centeredIbs, withQ = true)

    @Test
    fun mlmWithCenteredIbs() = mlmMatchesTheGoldens("centered_ibs", centeredIbs, withQ = false)

    @Test
    fun aTraitWhoseNullModelFailsIsAWarning() {
        // The tutorial kinship fails the default validation; every trait's markers are failed records, which TASSEL 5's
        // report has no row for, so the user is told why.
        val directory = tempDirectory("tassel-mlm-strict")
        val stderr = captureStderr {
            val result =
                run(
                    "mlm --input $filtered --input $traits --input $tutorialKinship --output ${directory.resolve(
                        "run",
                    )}",
                )
            assertEquals(0, result.statusCode, result.output)
        }
        for (trait in listOf("EarHT", "dpoll", "EarDia")) {
            assertContains(stderr, "tassel: warning: mlm: $trait: null model failed: the kinship matrix is not usable")
        }
        assertContains(stderr, "a looser kinshipTolerance accepts an indefinite kinship")
        assertEquals(1, outputText(directory.resolve("run.mlm_statistics.txt")).lines().count { it.isNotEmpty() })
    }

    @Test
    fun theReportParameterChoosesTheFiles() {
        val directory = tempDirectory("tassel-glm-report")
        val chr9and10 = testDataPath("tutorial/mdp_genotype_chr9_10.hmp.txt")
        val modern = run("glm --input $chr9and10 --input $traits --report modern --output ${directory.resolve("m")}")
        assertEquals(0, modern.statusCode, modern.output)
        // The base's .txt is dropped for the .tsv reports too, so both kinds share one base.
        val both = run("glm --input $chr9and10 --input $traits --report both --output ${directory.resolve("b.txt")}")
        assertEquals(0, both.statusCode, both.output)

        assertEquals(
            listOf(
                "b.association.tsv",
                "b.association_effects.tsv",
                "b.glm_genotypes.txt",
                "b.glm_stats.txt",
                "m.association.tsv",
                "m.association_effects.tsv",
            ),
            files(directory),
        )
        val statistics = outputText(directory.resolve("m.association.tsv")).lines()
        assertEquals("#schema=association/2", statistics[0])
        assertTrue("##operation=glm" in statistics, statistics.take(12).toString())
        assertTrue("##parameter.report=modern" in statistics, statistics.take(30).toString())
        assertEquals(
            "#schema=association-effects/1",
            outputText(directory.resolve("m.association_effects.tsv")).lines()[0],
        )
        assertEquals(
            outputText(directory.resolve("m.association.tsv")).lines().filter { !it.startsWith("#") },
            outputText(directory.resolve("b.association.tsv")).lines().filter { !it.startsWith("#") },
        )
    }

    @Test
    fun mlmNeedsAKinship() {
        val result = run("mlm --input $filtered --input $traits --output ${tempDirectory("x")}")
        assertEquals(EXIT_USER_ERROR, result.statusCode, result.output)
        assertContains(result.output, "exactly one kinship matrix")
    }

    @Test
    fun glmTakesNoKinship() {
        val result = run("glm --input $filtered --input $traits --input $centeredIbs --output ${tempDirectory("x")}")
        assertEquals(EXIT_USER_ERROR, result.statusCode, result.output)
        assertContains(result.output, "1 other items")
    }

    @Test
    fun aKinshipIsNotAGenotype() {
        val result = run("summary --input $tutorialKinship")
        assertEquals(EXIT_USER_ERROR, result.statusCode, result.output)
        assertContains(result.output, "is a square matrix, such as a kinship")
    }

    /** The rows of a modern report, without its schema, provenance, and header, which name the run's parameters. */
    private fun modernRows(path: Path) = outputText(path).lines().filter { !it.startsWith("#") }

    @Test
    fun glmSaveToFileWritesTheReportsAsItRuns() {
        val directory = tempDirectory("tassel-glm-stream")
        val glm = flat(tasselCommand().test("glm --help").output)
        for (option in listOf("--save-to-file", "--site-file", "--allele-file")) assertContains(glm, option)

        val stderr = captureStderr {
            val streamed = tasselCommand().test(
                "glm --input $filtered --input $traits --report both --save-to-file " +
                    "--site-file ${directory.resolve("sites")} --allele-file ${directory.resolve("alleles.txt")}",
            )
            assertEquals(0, streamed.statusCode, streamed.output)
            // Every report went to its file, so nothing is left for standard output.
            assertEquals("", streamed.stdout)
        }
        for (name in listOf("sites.txt", "sites.tsv", "alleles.txt", "alleles.tsv")) {
            assertContains(stderr, "tassel: wrote ${directory.resolve(name)}")
        }
        val memory = run("glm --input $filtered --input $traits --report modern --output ${directory.resolve("m")}")
        assertEquals(0, memory.statusCode, memory.output)
        assertEquals(
            listOf(
                "alleles.tsv",
                "alleles.txt",
                "m.association.tsv",
                "m.association_effects.tsv",
                "sites.tsv",
                "sites.txt",
            ),
            files(directory),
        )
        assertEquals(modernRows(directory.resolve("m.association.tsv")), modernRows(directory.resolve("sites.tsv")))
        assertEquals(
            modernRows(directory.resolve("m.association_effects.tsv")),
            modernRows(directory.resolve("alleles.tsv")),
        )
        val header = outputText(directory.resolve("sites.txt")).lines().first()
        assertEquals(testDataText("golden/glm-tutorial/mdp_traits.stats.full.txt").lines().first(), header)
    }

    @Test
    fun glmChecksItsFileParameters() {
        val refused = run("glm --input $filtered --input $traits --save-to-file --output ${tempDirectory("x")}")
        assertEquals(EXIT_USER_ERROR, refused.statusCode, refused.output)
        assertContains(refused.output, "give at least one of them")

        // Without saveToFile, TASSEL 5 ignores siteFile; so does TASSEL 6, and says so.
        val directory = tempDirectory("tassel-glm-ignored")
        val stderr = captureStderr {
            val result = run(
                "glm --input $filtered --input $traits --site-file ${directory.resolve("s")} " +
                    "--output ${directory.resolve("run")}",
            )
            assertEquals(0, result.statusCode, result.output)
        }
        assertContains(stderr, "glm: siteFile is written only with saveToFile")
        assertEquals(listOf("run.glm_genotypes.txt", "run.glm_stats.txt"), files(directory))
    }

    @Test
    fun mlmOutputFileWritesEveryReportAsItRuns() {
        val directory = tempDirectory("tassel-mlm-stream")
        val streamed = run(
            "mlm --input $filtered --input $traits --input $centeredIbs --report both " +
                "--output-file ${directory.resolve("run.txt")}",
        )
        assertEquals(0, streamed.statusCode, streamed.output)
        assertEquals("", streamed.stdout)
        val m = directory.resolve("m")
        val memory = run("mlm --input $filtered --input $traits --input $centeredIbs --report modern --output $m")
        assertEquals(0, memory.statusCode, memory.output)
        assertEquals(
            listOf(
                "m.association.tsv",
                "m.association_effects.tsv",
                "run.association.tsv",
                "run.association_effects.tsv",
                "run.mlm_effects.txt",
                "run.mlm_statistics.txt",
                "run.residuals_EarDia.txt",
                "run.residuals_EarHT.txt",
                "run.residuals_dpoll.txt",
            ),
            files(directory),
        )
        assertEquals(
            modernRows(directory.resolve("m.association.tsv")),
            modernRows(directory.resolve("run.association.tsv")),
        )
        assertEquals(
            modernRows(directory.resolve("m.association_effects.tsv")),
            modernRows(directory.resolve("run.association_effects.tsv")),
        )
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

    @Test
    fun theKinshipCanComeFirst() {
        val directory = tempDirectory("tassel-mlm-order")
        val result = run(
            "mlm --input $centeredIbs --input $filtered --input $traits --output ${directory.resolve("run")}",
        )
        assertEquals(0, result.statusCode, result.output)
        Tassel5Reports.assertMatches(
            "mlm-p3d/centered_ibs.noq.stats",
            outputText(directory.resolve("run.mlm_statistics.txt")),
        )
        assertTrue(!directory.resolve("run.mlm_compression.txt").exists(), "no compression report without compression")
    }
}
