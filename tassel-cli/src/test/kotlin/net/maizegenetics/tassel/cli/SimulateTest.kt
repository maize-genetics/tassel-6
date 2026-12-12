package net.maizegenetics.tassel.cli

import com.github.ajalt.clikt.testing.test
import kotlinx.coroutines.runBlocking
import kotlinx.io.buffered
import kotlinx.io.files.SystemFileSystem
import net.maizegenetics.tassel.distance.DistanceMatrices
import net.maizegenetics.tassel.genotype.Genotype
import net.maizegenetics.tassel.io.HapMap
import net.maizegenetics.tassel.phenotype.PhenotypeFiles
import net.maizegenetics.tassel.simulate.simulateGenotypes
import java.nio.file.Path
import java.security.MessageDigest
import kotlin.io.path.readBytes
import kotlin.test.Test
import kotlin.test.assertContains
import kotlin.test.assertContentEquals
import kotlin.test.assertEquals
import kotlin.test.assertFalse
import kotlin.test.assertTrue

class SimulateTest {
    private fun simulate(arguments: String, into: Path): Path {
        val result = tasselCommand().test("--quiet dev simulate $arguments --output $into")
        assertEquals(0, result.statusCode, result.output)
        return into
    }

    @Test
    fun theSameSeedWritesTheSameBytes() = runBlocking {
        val directory = tempDirectory("tassel-simulate")
        val first = simulate("--taxa 25 --sites 200 --seed 1", directory.resolve("first.hmp.txt"))
        val second = simulate("--taxa 25 --sites 200 --seed 1", directory.resolve("second.hmp.txt"))
        assertContentEquals(first.readBytes(), second.readBytes())
    }

    @Test
    fun anotherSeedWritesAnotherFile() = runBlocking {
        val directory = tempDirectory("tassel-simulate-seeds")
        val first = simulate("--taxa 25 --sites 200 --seed 1", directory.resolve("first.hmp.txt"))
        val second = simulate("--taxa 25 --sites 200 --seed 2", directory.resolve("second.hmp.txt"))
        assertFalse(first.readBytes().contentEquals(second.readBytes()), "seeds 1 and 2 gave the same file")
    }

    @Test
    fun theOutputLoadsBackThroughTheHapMapReader() = runBlocking {
        val directory = tempDirectory("tassel-simulate-read")
        val file = simulate("--taxa 25 --sites 200 --seed 1 --missing-rate 0.1", directory.resolve("sim.hmp.txt"))

        val table = SystemFileSystem.source(kotlinx.io.files.Path(file.toString())).buffered()
            .use { HapMap.read(it) }
        assertEquals(25, table.numberOfTaxa)
        assertEquals(200, table.numberOfSites)
        assertEquals("taxon_01", table.taxa[0].name)
        assertTrue(table.positions.all { it.chromosome.name == "1" })
        assertEquals(1_000, table.positions[0].position)
        val missing = (0 until table.numberOfSites).sumOf { site ->
            table.siteGenotypes(site).count { it == Genotype.UNKNOWN }
        }
        assertTrue(missing in 300..700, "expected about 10% of 5,000 genotypes missing, got $missing")
    }

    @Test
    fun noGenotypeIsMissingByDefault() = runBlocking {
        val table = simulateGenotypes(taxa = 10, sites = 20, seed = 7)
        val missing = (0 until table.numberOfSites).sumOf { site ->
            table.siteGenotypes(site).count { it == Genotype.UNKNOWN }
        }
        assertEquals(0, missing)
    }

    @Test
    fun minorAlleleFrequenciesStayInsideTheRequestedRange() = runBlocking {
        val table = simulateGenotypes(taxa = 400, sites = 60, minMaf = 0.3, maxMaf = 0.5, seed = 11)
        val frequencies = (0 until table.numberOfSites).map { table.siteStats(it).minorAlleleFrequency }
        // 800 gametes per site, so sampling noise around a frequency in [0.3, 0.5] is small.
        assertTrue(frequencies.all { it in 0.22..0.5 }, "unexpected minor allele frequencies: $frequencies")
    }

    @Test
    fun impossibleOptionsAreUserErrors() = runBlocking {
        val result = tasselCommand().test("dev simulate --min-maf 0.4 --max-maf 0.1")
        assertEquals(EXIT_USER_ERROR, result.statusCode)
        assertContains(result.output, "--min-maf")
    }

    @Test
    fun theMoveIntoTheCoreKeepsTheFileBytes() = runBlocking {
        // SHA-256 of this command's file before simulateGenotypes moved from tassel-cli into tassel-core (#203).
        val file =
            simulate("--taxa 25 --sites 200 --seed 1", tempDirectory("tassel-simulate-pin").resolve("sim.hmp.txt"))
        val digest = MessageDigest.getInstance("SHA-256").digest(file.readBytes()).joinToString("") {
            "%02x".format(it)
        }
        assertEquals("e8aff69e309ad9ebc4f3ae7681a167ac76336cde22867f82d457387e2422cb3c", digest)
    }

    @Test
    fun traitsWriteThePhenotypeTheTruthTheSubpopulationsAndTheKinshipBesideTheGenotypes() = runBlocking {
        val directory = tempDirectory("tassel-simulate-traits")
        val arguments = "--taxa 30 --sites 80 --seed 4 --traits 2 --causal 5 --h2 0.4 --replicates 2 " +
            "--environments 3 --subpopulations 2 --fst 0.2 --kinship"
        simulate(arguments, directory.resolve("sim.vcf"))
        val names = directory.toFile().list().orEmpty().sorted()
        assertEquals(
            listOf("sim.kinship.txt", "sim.phenotype.txt", "sim.subpopulations.txt", "sim.truth.tsv", "sim.vcf"),
            names,
        )

        val phenotype = SystemFileSystem.source(
            kotlinx.io.files.Path(directory.resolve("sim.phenotype.txt").toString()),
        )
            .buffered().use { PhenotypeFiles.read(it) }.table
        assertEquals(30 * 2 * 3, phenotype.numberOfObservations)
        assertEquals(listOf("Taxa", "Env", "trait1", "trait2"), phenotype.attributes.map { it.name })

        val truth = outputText(directory.resolve("sim.truth.tsv")).lines().filter { it.isNotEmpty() }
        assertEquals("#schema=simulation-truth/1", truth[0])
        assertTrue("##parameter.subpopulations=2" in truth)
        assertTrue("##parameter.fst=0.2" in truth)
        assertTrue("##parameter.causal=5" in truth)
        assertTrue("##seed=4" in truth)
        assertEquals(2 * 5, truth.count { it.startsWith("trait1\t") || it.startsWith("trait2\t") })

        val subpopulations = outputText(directory.resolve("sim.subpopulations.txt")).lines()
        assertEquals("Taxa\tSubpopulation", subpopulations[2])
        assertEquals("taxon_30\tP2", subpopulations[32])

        val kinship = SystemFileSystem.source(kotlinx.io.files.Path(directory.resolve("sim.kinship.txt").toString()))
            .buffered().use { DistanceMatrices.read(it) }
        assertEquals(30, kinship.numberOfTaxa)
    }

    @Test
    fun withoutTraitsTheGenotypesAreTheOnlyFile() = runBlocking {
        val directory = tempDirectory("tassel-simulate-plain")
        simulate("--taxa 10 --sites 20 --seed 1", directory.resolve("plain"))
        assertEquals(listOf("plain.hmp.txt"), directory.toFile().list().orEmpty().toList())
    }

    @Test
    fun filesBesideTheGenotypesNeedAnOutput() = runBlocking {
        for (option in listOf("--traits 1", "--kinship")) {
            val result = tasselCommand().test("dev simulate --taxa 10 --sites 20 $option")
            assertEquals(EXIT_USER_ERROR, result.statusCode, option)
            assertContains(result.output, "--output")
        }
        val tooMany = tasselCommand().test(
            "dev simulate --taxa 10 --sites 20 --traits 1 --causal 21 --output ${tempDirectory(
                "tassel-simulate-bad",
            )}/x",
        )
        assertEquals(EXIT_USER_ERROR, tooMany.statusCode, tooMany.output)
    }

    @Test
    fun theStemDropsAnyGenotypeExtension() {
        assertEquals("run/sim", simulationStem("run/sim.hmp.txt"))
        assertEquals("sim", simulationStem("sim.HMP.TXT"))
        assertEquals("sim", simulationStem("sim.vcf.gz"))
        assertEquals("sim", simulationStem("sim.vcf"))
        assertEquals("sim", simulationStem("sim.bcf"))
        assertEquals("sim", simulationStem("sim"))
        assertEquals("sim.txt", simulationStem("sim.txt"))
    }
}
