package net.maizegenetics.tassel.simulate

import kotlinx.coroutines.test.runTest
import net.maizegenetics.tassel.genotype.Genotype
import net.maizegenetics.tassel.genotype.GenotypeTable
import net.maizegenetics.tassel.genotype.Nucleotide
import net.maizegenetics.tassel.phenotype.FactorAttribute
import net.maizegenetics.tassel.phenotype.NumericAttribute
import net.maizegenetics.tassel.phenotype.PhenotypeTable
import net.maizegenetics.tassel.testing.sha256
import kotlin.math.abs
import kotlin.math.sqrt
import kotlin.test.Test
import kotlin.test.assertContentEquals
import kotlin.test.assertEquals
import kotlin.test.assertFailsWith
import kotlin.test.assertTrue
import kotlin.time.Duration.Companion.minutes

class SimulatePhenotypesTest {
    @Test
    fun realizedHeritabilityIsNearTheTargetOverFiftySeeds() = runTest(timeout = 5.minutes) {
        // The truth is checked from the outside: genetic values rebuilt from the truth's effects and the genotypes,
        // residuals as phenotype minus genetic value. With n = 200 observations, the standard error of the realized
        // heritability is about h2 (1 - h2) sqrt(2 / n); each seed must be within 5 of them, the mean of 50 within 5 / sqrt(50).
        val n = 200
        for (h2 in listOf(0.3, 0.7)) {
            val standardError = h2 * (1 - h2) * sqrt(2.0 / n)
            val realized = (1..50).map { seed ->
                val genotypes = simulateGenotypes(taxa = n, sites = 300, seed = seed.toLong())
                val simulated =
                    simulatePhenotypes(
                        genotypes,
                        PhenotypeSimulation(heritability = h2, causalMarkers = 20),
                        seed.toLong(),
                    )
                val outside = realizedFromOutside(genotypes, simulated, 0)
                assertEquals(simulated.traits[0].realizedHeritability, outside, 1e-4, "seed $seed")
                outside
            }
            realized.forEachIndexed { index, value ->
                assertTrue(abs(value - h2) < 5 * standardError, "h2 $h2, seed ${index + 1}: realized $value")
            }
            val mean = realized.average()
            assertTrue(abs(mean - h2) < 5 * standardError / sqrt(50.0), "h2 $h2: mean realized $mean")
        }
    }

    @Test
    fun replicatesAndEnvironmentsAreRowsAndAFactor() = runTest {
        val genotypes = simulateGenotypes(taxa = 6, sites = 40, seed = 4)
        val options =
            PhenotypeSimulation(traits = 2, heritability = 0.4, causalMarkers = 5, replicates = 2, environments = 3)
        val simulated = simulatePhenotypes(genotypes, options, seed = 4)
        val table = simulated.phenotype
        assertEquals(36, table.numberOfObservations)
        assertEquals(listOf("Taxa", ENVIRONMENT_FACTOR, "trait1", "trait2"), table.attributes.map { it.name })
        assertEquals(listOf("E1", "E2", "E3"), simulated.environments)
        val environment = table.attribute(ENVIRONMENT_FACTOR) as FactorAttribute
        for (observation in 0 until 36) {
            assertEquals(genotypes.taxa[observation % 6].name, table.taxon(observation))
            assertEquals("E${observation / 12 + 1}", environment.level(observation))
        }
        simulated.traits.forEach { trait ->
            assertEquals(3, trait.environmentEffects.size)
            assertEquals(5, trait.causalMarkers.size)
            assertEquals(trait.geneticVariance * 0.6 / 0.4, trait.residualVariance, 1e-12)
        }
    }

    @Test
    fun heritabilityHoldsPerObservationWithReplicatesAndEnvironments() = runTest(timeout = 5.minutes) {
        val realized = (1..20).map { seed ->
            val genotypes = simulateGenotypes(taxa = 100, sites = 200, seed = seed.toLong())
            val options = PhenotypeSimulation(heritability = 0.5, causalMarkers = 15, replicates = 2, environments = 3)
            realizedFromOutside(genotypes, simulatePhenotypes(genotypes, options, seed.toLong()), 0)
        }
        // 600 observations: a standard error of about 0.25 sqrt(2 / 600) = 0.014.
        realized.forEach { assertTrue(abs(it - 0.5) < 0.075, "realized $it") }
        assertTrue(abs(realized.average() - 0.5) < 0.02, "mean realized ${realized.average()}")
    }

    @Test
    fun effectAllelesAreMinorAllelesAndMissingCallsCountAsTheMeanDosage() = runTest {
        val genotypes =
            simulateGenotypes(taxa = 80, sites = 100, missingRate = 0.2, seed = 8, subpopulations = 2, fst = 0.2)
        val simulated = simulatePhenotypes(genotypes, PhenotypeSimulation(traits = 3, causalMarkers = 12), seed = 8)
        simulated.traits.forEach { trait ->
            assertEquals(trait.causalMarkers.map { it.site }.sorted(), trait.causalMarkers.map { it.site })
            assertEquals(12, trait.causalMarkers.map { it.site }.distinct().size)
            trait.causalMarkers.forEach { marker ->
                val stats = genotypes.siteStats(marker.site)
                assertEquals(stats.minorAllele, marker.effectAllele)
                assertEquals(stats.majorAllele, marker.comparisonAllele)
                assertEquals(stats.minorAlleleFrequency, marker.alleleFrequency)
                assertEquals(genotypes.positions[marker.site], marker.position)
            }
            val genetic = geneticValues(genotypes, trait)
            genetic.forEachIndexed { taxon, value -> assertEquals(value, trait.geneticValue(taxon), 1e-12) }
        }
    }

    @Test
    fun earlierTraitsDoNotDependOnHowManyFollow() = runTest {
        val genotypes = simulateGenotypes(taxa = 30, sites = 60, seed = 2)
        val one = simulatePhenotypes(genotypes, PhenotypeSimulation(traits = 1, causalMarkers = 4), seed = 2)
        val three = simulatePhenotypes(genotypes, PhenotypeSimulation(traits = 3, causalMarkers = 4), seed = 2)
        assertEquals(one.phenotype.attribute("trait1"), three.phenotype.attribute("trait1"))
        assertEquals(one.traits[0].causalMarkers.map { it.effect }, three.traits[0].causalMarkers.map { it.effect })
        val other = simulatePhenotypes(genotypes, PhenotypeSimulation(traits = 1, causalMarkers = 4), seed = 3)
        assertTrue(one.phenotype.attribute("trait1") != other.phenotype.attribute("trait1"))
    }

    @Test
    fun heritabilityZeroIsNoiseAndOneIsTheGeneticValue() = runTest {
        val genotypes = simulateGenotypes(taxa = 50, sites = 30, seed = 6)
        val noise = simulatePhenotypes(genotypes, PhenotypeSimulation(heritability = 0.0), seed = 6).traits[0]
        assertEquals(emptyList(), noise.causalMarkers)
        assertEquals(1.0, noise.residualVariance)
        assertEquals(0.0, noise.realizedHeritability)

        val exact = simulatePhenotypes(genotypes, PhenotypeSimulation(heritability = 1.0, causalMarkers = 5), seed = 6)
        val trait = exact.traits[0]
        val values = exact.phenotype.attribute("trait1") as NumericAttribute
        assertEquals(0.0, trait.residualVariance)
        assertEquals(1.0, trait.realizedHeritability)
        for (taxon in 0 until 50) assertEquals(trait.geneticValue(taxon).toFloat(), values.floatValue(taxon))
    }

    @Test
    fun theTruthFileListsEveryCausalMarker() = runTest {
        val genotypes = simulateGenotypes(taxa = 20, sites = 50, seed = 3)
        val options = PhenotypeSimulation(traits = 2, heritability = 0.6, causalMarkers = 3, environments = 2)
        val simulated = simulatePhenotypes(genotypes, options, seed = 3)
        val lines = simulated.truthText(mapOf("taxa" to "20")).lines().dropLast(1)
        assertEquals(TRUTH_SCHEMA, lines[0])
        assertTrue("##operation=simulate" in lines)
        assertTrue("##parameter.taxa=20" in lines)
        assertTrue("##parameter.h2=0.6" in lines)
        assertTrue("##seed=3" in lines)
        assertEquals(lines.indexOf("##parameter.taxa=20") + 1, lines.indexOf("##parameter.traits=2"))
        val trait2 = simulated.traits[1]
        assertTrue("##trait.trait2.realized_heritability=${trait2.realizedHeritability}" in lines)
        assertTrue(lines.any { it.startsWith("##trait.trait1.environment.E2=") })
        val header = lines.indexOf(TRUTH_COLUMNS.joinToString("\t"))
        val rows = lines.drop(header + 1).map { it.split('\t') }
        assertEquals(6, rows.size)
        rows.zip(
            simulated.traits.flatMap { trait ->
                trait.causalMarkers.map { trait.name to it }
            },
        ).forEach { (row, expected) ->
            val (name, marker) = expected
            assertEquals(name, row[0])
            assertEquals(marker.site, row[1].toInt())
            assertEquals(marker.position.name, row[2])
            assertEquals(marker.position.position, row[4].toInt())
            assertEquals(Nucleotide.alleleString(marker.effectAllele), row[5])
            assertEquals(marker.effect, row[8].toDouble())
        }
    }

    @Test
    fun theSameSeedGivesTheSameFilesOnEveryTarget() = runTest {
        // From the JVM. jvmTest, wasmJsNodeTest, and linuxX64Test all run this.
        val genotypes =
            simulateGenotypes(taxa = 24, sites = 80, missingRate = 0.05, seed = 11, subpopulations = 3, fst = 0.2)
        val options =
            PhenotypeSimulation(traits = 2, heritability = 0.45, causalMarkers = 6, replicates = 2, environments = 2)
        val simulated = simulatePhenotypes(genotypes, options, seed = 11)
        val truth = simulated.truthText().lines().filterNot { it.startsWith("##tassel_version=") }.joinToString("\n")
        assertEquals(PINNED_PHENOTYPE, sha256(simulated.phenotype.toDelimitedString().encodeToByteArray()))
        assertEquals(PINNED_TRUTH, sha256(truth.encodeToByteArray()))
        val again = simulatePhenotypes(genotypes, options, seed = 11)
        assertContentEquals(
            simulated.phenotype.toDelimitedString().encodeToByteArray(),
            again.phenotype.toDelimitedString().encodeToByteArray(),
        )
    }

    @Test
    fun impossibleRequestsAreRefused() {
        val genotypes = simulateGenotypes(taxa = 10, sites = 8, seed = 1)
        assertFailsWith<IllegalArgumentException> {
            simulatePhenotypes(genotypes, PhenotypeSimulation(causalMarkers = 9))
        }
        val monomorphic = simulateGenotypes(taxa = 10, sites = 8, minMaf = 0.0, maxMaf = 0.0, seed = 1)
        val error = assertFailsWith<IllegalArgumentException> {
            simulatePhenotypes(monomorphic, PhenotypeSimulation(causalMarkers = 2))
        }
        assertTrue("polymorphic" in error.message.orEmpty(), error.message)
        assertFailsWith<IllegalArgumentException> { simulatePhenotypes(simulateGenotypes(taxa = 1, sites = 8)) }
        assertFailsWith<IllegalArgumentException> { PhenotypeSimulation(heritability = 1.5) }
        assertFailsWith<IllegalArgumentException> { PhenotypeSimulation(effectSd = 0.0) }
        assertFailsWith<IllegalArgumentException> { PhenotypeSimulation(replicates = 0) }
    }

    /** The truth's genetic values, rebuilt from its effects and [genotypes]; a call with an unknown allele counts 2p. */
    private fun geneticValues(genotypes: GenotypeTable, trait: SimulatedTrait): DoubleArray {
        val values = DoubleArray(genotypes.numberOfTaxa)
        for (marker in trait.causalMarkers) {
            val calls = genotypes.siteGenotypes(marker.site)
            for (taxon in calls.indices) {
                val call = calls[taxon]
                val first = Genotype.firstAllele(call)
                val second = Genotype.secondAllele(call)
                val dosage = if (first > 5 || second > 5) {
                    2 * marker.alleleFrequency
                } else {
                    (if (first == marker.effectAllele) 1.0 else 0.0) + (if (second == marker.effectAllele) 1.0 else 0.0)
                }
                values[taxon] += marker.effect * dosage
            }
        }
        return values
    }

    /** `v(G) / (v(G) + v(E))` over the observations of trait [index], from the table and the truth only. */
    private fun realizedFromOutside(genotypes: GenotypeTable, simulated: SimulatedPhenotypes, index: Int): Double {
        val trait = simulated.traits[index]
        val table: PhenotypeTable = simulated.phenotype
        val values = table.attribute(trait.name) as NumericAttribute
        val environment = table.attributes.firstOrNull { it.name == ENVIRONMENT_FACTOR } as FactorAttribute?
        val genetic = geneticValues(genotypes, trait)
        val g = DoubleArray(table.numberOfObservations) { genetic[genotypes.taxa.indexOf(table.taxon(it))] }
        val e = DoubleArray(table.numberOfObservations) { observation ->
            val shift = environment?.let { trait.environmentEffects[it.code(observation)] } ?: 0.0
            values.value(observation) - g[observation] - shift
        }
        val vg = variance(g)
        return vg / (vg + variance(e))
    }

    private fun variance(values: DoubleArray): Double {
        val mean = values.average()
        return values.sumOf { (it - mean) * (it - mean) } / (values.size - 1)
    }

    private companion object {
        const val PINNED_PHENOTYPE = "45730430458e800176b994427b5bf87f01b6da5b07b21dbde37e0243475cc8cb"
        const val PINNED_TRUTH = "390e4466b4ec76e072e8545defad1ccd71bd13a4e8342bcb796ecf035364128c"
    }
}
