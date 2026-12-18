package net.maizegenetics.tassel.association.validation

import kotlinx.coroutines.test.runTest
import net.maizegenetics.tassel.association.AssociationRecord
import net.maizegenetics.tassel.association.AssociationStatus
import net.maizegenetics.tassel.association.AssociationTable
import net.maizegenetics.tassel.association.AssociationTestKind
import net.maizegenetics.tassel.association.ClassOrder
import net.maizegenetics.tassel.association.GlmOptions
import net.maizegenetics.tassel.association.MarkerEncoding
import net.maizegenetics.tassel.association.MarkerOptions
import net.maizegenetics.tassel.association.MlmOptions
import net.maizegenetics.tassel.association.validation.Validation.binomialAcceptance
import net.maizegenetics.tassel.association.validation.Validation.data
import net.maizegenetics.tassel.association.validation.Validation.glm
import net.maizegenetics.tassel.association.validation.Validation.mlm
import net.maizegenetics.tassel.association.validation.Validation.sites
import net.maizegenetics.tassel.distance.centeredIbs
import net.maizegenetics.tassel.genotype.Genotype
import net.maizegenetics.tassel.genotype.Nucleotide
import net.maizegenetics.tassel.phenotype.AttributeType
import net.maizegenetics.tassel.phenotype.NumericAttribute
import net.maizegenetics.tassel.phenotype.PhenotypeTable
import net.maizegenetics.tassel.simulate.PhenotypeSimulation
import net.maizegenetics.tassel.simulate.simulateGenotypes
import net.maizegenetics.tassel.simulate.simulatePhenotypes
import kotlin.math.abs
import kotlin.math.log10
import kotlin.math.sqrt
import kotlin.test.Test
import kotlin.test.assertEquals
import kotlin.test.assertTrue
import kotlin.time.Duration.Companion.minutes

/**
 * Simulation checks of GLM and MLM (tassel-6#204, ADR-0029 kind 3) on data from `simulateGenotypes` and
 * `simulatePhenotypes` (#203), whose truth is known: effects are recovered where they are, null tests hold their size,
 * and MLM controls the population structure that inflates GLM.
 *
 * Every run has a fixed seed, so each check is deterministic, and each bound is one a correct method passes with high
 * probability: binomial acceptance regions at level [alpha] for rejection counts, four standard errors for estimates.
 * The default sizes keep `./gradlew check` fast; `-Ptassel.longValidation=true` runs the same checks at full size
 * ([Validation.long]), as documented in `docs/association-validation.md`.
 */
class SimulationValidationTest {
    /** The level of each binomial acceptance region: a correct method falls outside one with probability below this. */
    private val alpha = 1e-3

    private val long = Validation.long
    private val timeout = if (long) 60.minutes else 5.minutes

    /** Rejections of [records] at [level], against the binomial acceptance region for a correct test of that size. */
    private fun assertSize(records: List<AssociationRecord>, level: Double, what: String) {
        val tests = records.size
        val rejected = records.count { it.p <= level }
        val accepted = binomialAcceptance(tests, level, alpha)
        println("$what: $rejected of $tests at $level (acceptance $accepted)")
        assertTrue(rejected in accepted, "$what: $rejected of $tests tests reject at $level, outside $accepted")
    }

    private fun AssociationTable.ok(test: AssociationTestKind): List<AssociationRecord> =
        records.filter { it.status == AssociationStatus.Ok && it.test == test }.toList()

    // --- known effects ------------------------------------------------------------------------------------------------

    @Test
    fun glmRecoversKnownAdditiveEffects() = runTest(timeout = timeout) {
        val seeds = if (long) 30 else 2
        val taxa = if (long) 500 else 300
        val sites = if (long) 1000 else 200
        var intervals = 0
        var covered = 0
        for (seed in 1L..seeds) {
            val genotypes = simulateGenotypes(taxa, sites, minMaf = 0.1, seed = seed)
            val simulated =
                simulatePhenotypes(
                    genotypes,
                    PhenotypeSimulation(traits = 2, heritability = 0.5, causalMarkers = 4),
                    seed,
                )
            val table = glm(
                data(genotypes, simulated.phenotype),
                GlmOptions(marker = MarkerOptions(encoding = MarkerEncoding.additive)),
            )
            val bonferroni = log10(0.05 / sites)
            for (trait in simulated.traits) {
                val records = table.records.filter { it.trait == trait.name }.associateBy { it.markerIndex }
                val phenotypic = trait.geneticVariance + trait.residualVariance
                for (causal in trait.causalMarkers) {
                    val r = records.getValue(causal.site)
                    val where = "seed $seed ${trait.name} m${causal.site}"
                    // The effect allele is the minor allele of the trait's observations, which here are every taxon:
                    // the truth's effect allele, so the signs compare directly.
                    assertEquals(Nucleotide.alleleString(causal.effectAllele), r.effectAllele, where)
                    assertTrue(
                        abs(r.effect - causal.effect) <= 4 * r.standardError,
                        "$where: ${r.effect} vs ${causal.effect} (SE ${r.standardError})",
                    )
                    intervals++
                    if (causal.effect in r.ciLower..r.ciUpper) covered++
                    // A marker that explains at least 8% of the phenotypic variance is found at Bonferroni 0.05.
                    val share =
                        causal.effect * causal.effect * 2 * causal.alleleFrequency * (1 - causal.alleleFrequency) /
                            phenotypic
                    if (share >=
                        0.08
                    ) {
                        assertTrue(r.log10P < bonferroni, "$where explains $share but log10 p is ${r.log10P}")
                    }
                }
                // The trait's top hit is one of its causal markers.
                val top = records.values.filter { it.status == AssociationStatus.Ok }.minBy { it.log10P }
                assertTrue(
                    trait.causalMarkers.any {
                        it.site == top.markerIndex
                    },
                    "seed $seed ${trait.name}: top hit m${top.markerIndex}",
                )
            }
        }
        // 95% intervals for each causal marker's marginal effect: the other causal markers are independent noise.
        val accepted = binomialAcceptance(intervals, 0.95, alpha)
        assertTrue(covered in accepted, "$covered of $intervals intervals cover the true effect, outside $accepted")
    }

    @Test
    fun mlmRecoversKnownEffectsAndHeritabilityUnderPopulationStructure() = runTest(timeout = timeout) {
        // A polygenic background (h2 0.5 over 60 causal markers) in three subpopulations, plus two large QTL added by
        // hand at markers the background does not use. MLM finds the QTL, estimates their effects, and estimates the
        // background's heritability on the kinship's scale.
        val seeds = if (long) 20 else 1
        val taxa = if (long) 400 else 240
        val sites = if (long) 600 else 300
        val estimates = ArrayList<Pair<Double, Double>>()
        for (seed in 1L..seeds) {
            val genotypes = simulateGenotypes(taxa, sites, minMaf = 0.1, seed = seed, subpopulations = 3, fst = 0.1)
            val simulated =
                simulatePhenotypes(
                    genotypes,
                    PhenotypeSimulation(traits = 1, heritability = 0.5, causalMarkers = 60),
                    seed,
                )
            val background = simulated.traits.single()
            val used = background.causalMarkers.map { it.site }.toSet()
            val qtl = (0 until sites).filter { it !in used }.let { listOf(it[3], it[it.size / 2]) }
            val sd = sqrt(background.geneticVariance + background.residualVariance)
            val qtlEffect = listOf(0.8 * sd, -0.6 * sd)
            val minor = qtl.map { genotypes.siteStats(it).minorAllele }
            val trait = simulated.phenotype.attribute(background.name) as NumericAttribute
            val withQtl = NumericAttribute(
                "qtl",
                AttributeType.data,
                FloatArray(trait.size) { row ->
                    var value = trait.value(row)
                    for (q in qtl.indices) {
                        val g = genotypes.genotype(row, qtl[q])
                        value += qtlEffect[q] * copies(g, minor[q])
                    }
                    value.toFloat()
                },
            )
            val phenotype = PhenotypeTable(simulated.phenotype.attributes + withQtl)
            val kinship = centeredIbs(genotypes)
            val table = mlm(
                data(genotypes, phenotype),
                kinship,
                MlmOptions(marker = MarkerOptions(encoding = MarkerEncoding.additive, classOrder = ClassOrder.Mlm)),
            )
            val bonferroni = log10(0.05 / sites)
            for (q in qtl.indices) {
                val r = table.records.single { it.trait == "qtl" && it.markerIndex == qtl[q] }
                val where = "seed $seed QTL m${qtl[q]}"
                assertEquals(Nucleotide.alleleString(minor[q]), r.effectAllele, where)
                assertTrue(r.log10P < bonferroni, "$where: log10 p ${r.log10P}")
                assertTrue(
                    abs(r.effect - qtlEffect[q]) <= 4 * r.standardError,
                    "$where: ${r.effect} vs ${qtlEffect[q]} (SE ${r.standardError})",
                )
            }
            // h2 on the kinship's scale (ADR-0028): sigma_g^2 is per unit of K's diagonal, so the genetic variance of
            // one observation is sigma_g^2 times the mean diagonal, which is what the simulator's realized h2 measures.
            val model = table.mixedModels.single { it.trait == background.name }
            val vg = model.geneticVariance * model.kinshipMeanDiagonal
            val h2 = vg / (vg + model.residualVariance)
            estimates += h2 to background.realizedHeritability
            assertTrue(
                abs(h2 - background.realizedHeritability) < 0.25,
                "seed $seed: h2 $h2 vs ${background.realizedHeritability}",
            )
        }
        if (long) {
            // Over the seeds the estimate is centered on the truth: the mean error is within 0.05.
            val bias = estimates.sumOf { it.first - it.second } / estimates.size
            println("mean h2 error over ${estimates.size} seeds: $bias")
            assertTrue(abs(bias) < 0.05, "mean h2 error $bias")
        }
    }

    // --- null simulations ---------------------------------------------------------------------------------------------

    @Test
    fun nullGlmTestsHoldTheirSizeAt005And0001() = runTest(timeout = timeout) {
        // h2 = 0: every trait is independent Gaussian noise, so every test is a null test.
        // Many traits with fewer markers each: tests of one trait share its response, so spreading them over traits
        // keeps the rejection counts close to binomial.
        val taxa = if (long) 600 else 200
        val sites = if (long) 1000 else 250
        val traits = if (long) 60 else 8
        val genotypes = simulateGenotypes(taxa, sites, minMaf = 0.05, seed = 101)
        val simulated = simulatePhenotypes(genotypes, PhenotypeSimulation(traits = traits, heritability = 0.0), 101)
        val data = data(genotypes, simulated.phenotype)
        val genotype = glm(data).ok(AssociationTestKind.Genotype)
        val additive = glm(
            data,
            GlmOptions(marker = MarkerOptions(encoding = MarkerEncoding.additive)),
        ).ok(AssociationTestKind.Additive)
        assertTrue(genotype.size > sites * traits * 9 / 10 && additive.size > sites * traits * 9 / 10)
        for (level in listOf(0.05, 0.001)) {
            assertSize(genotype, level, "GLM genotype test")
            assertSize(additive, level, "GLM additive test")
        }
    }

    @Test
    fun nullMlmTestsHoldTheirSizeUnderStructureWhereGlmIsInflated() = runTest(timeout = timeout) {
        // Three subpopulations and a polygenic trait. The trait's causal markers and the kinship come from one set of
        // sites, and the tested markers are other sites of the same simulation: null for the trait, but with allele
        // frequencies that follow the subpopulations, as the trait's mean does. GLM confounds the two; MLM, with the
        // kinship, does not. Testing markers that are also in the kinship makes MLM conservative (proximal
        // contamination: here n / M is near 1), so the tested markers are left out of it, as GCTA's LOCO does.
        // Under P3D the tests of one trait share its variance components, so their rejections are correlated; the
        // long run spreads its tests over many traits to keep the counts close to binomial.
        val taxa = if (long) 500 else 240
        val background = if (long) 1000 else 300
        val tested = 250
        val traits = if (long) 100 else 4
        val all =
            simulateGenotypes(taxa, background + tested, minMaf = 0.05, seed = 202, subpopulations = 3, fst = 0.15)
        val kinshipSites = sites(all, 0 until background)
        val simulated = simulatePhenotypes(
            kinshipSites,
            PhenotypeSimulation(traits = traits, heritability = 0.6, causalMarkers = background / 5),
            202,
        )
        val data = data(sites(all, background until background + tested), simulated.phenotype)
        val options = MarkerOptions(encoding = MarkerEncoding.additive)
        val mlm = mlm(data, centeredIbs(kinshipSites), MlmOptions(marker = options.copy(classOrder = ClassOrder.Mlm)))
            .ok(AssociationTestKind.Additive)
        assertTrue(mlm.size > tested * traits * 9 / 10)
        for (level in listOf(0.05, 0.001)) assertSize(mlm, level, "MLM additive test, structured null markers")
        val glm = glm(data, GlmOptions(marker = options)).ok(AssociationTestKind.Additive)
        val inflated = glm.count { it.p <= 0.05 }
        val accepted = binomialAcceptance(glm.size, 0.05, alpha)
        println("GLM additive test, structured null markers: $inflated of ${glm.size} at 0.05 (acceptance $accepted)")
        assertTrue(inflated > accepted.last, "GLM should be inflated by the structure: $inflated of ${glm.size}")
    }

    private fun copies(genotype: Byte, allele: Byte): Int = (if (Genotype.firstAllele(genotype) == allele) 1 else 0) +
        (if (Genotype.secondAllele(genotype) == allele) 1 else 0)
}
