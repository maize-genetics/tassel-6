package net.maizegenetics.tassel.association.validation

import kotlinx.coroutines.test.runTest
import net.maizegenetics.tassel.association.AssociationRecord
import net.maizegenetics.tassel.association.AssociationStatus
import net.maizegenetics.tassel.association.AssociationTable
import net.maizegenetics.tassel.association.ClassOrder
import net.maizegenetics.tassel.association.GlmKernel
import net.maizegenetics.tassel.association.GlmOptions
import net.maizegenetics.tassel.association.MarkerEncoding
import net.maizegenetics.tassel.association.MarkerOptions
import net.maizegenetics.tassel.association.MlmOptions
import net.maizegenetics.tassel.association.VarianceEstimation
import net.maizegenetics.tassel.association.validation.Validation.assertClose
import net.maizegenetics.tassel.association.validation.Validation.data
import net.maizegenetics.tassel.association.validation.Validation.glm
import net.maizegenetics.tassel.association.validation.Validation.mlm
import net.maizegenetics.tassel.distance.centeredIbs
import net.maizegenetics.tassel.simulate.PhenotypeSimulation
import net.maizegenetics.tassel.simulate.simulateGenotypes
import net.maizegenetics.tassel.simulate.simulatePhenotypes
import net.maizegenetics.tassel.testing.sha256
import kotlin.math.abs
import kotlin.test.Test
import kotlin.test.assertEquals
import kotlin.test.assertTrue

/**
 * Cross-platform agreement (ADR-0029): one simulated analysis, whose inputs are the same bits on every target (#203),
 * gives the same results on jvm, wasmJs, and the native targets. The fields that must be exact (names, order, status,
 * counts, degrees of freedom, alleles, flags) are pinned by a SHA-256 hash; statistics are pinned by value, taken on
 * the JVM, to GLM's `rel 1e-8` and MLM's `rel 1e-6` (`log10 p` to `abs 1e-6`), since platforms may round `ln` and `exp`
 * differently in the last bit.
 *
 * If a deliberate change to a kernel moves these numbers, the failure message prints the new values; update the pins
 * only after the golden, oracle, and validation suites pass.
 */
class CrossPlatformValidationTest {
    private suspend fun runs(): Map<String, AssociationTable> {
        val genotypes = simulateGenotypes(80, 30, missingRate = 0.05, seed = 404, subpopulations = 2, fst = 0.1)
        val phenotype = simulatePhenotypes(
            genotypes,
            PhenotypeSimulation(traits = 2, heritability = 0.6, causalMarkers = 4, replicates = 2, environments = 2),
            404,
        ).phenotype
        val data = data(genotypes, phenotype)
        val kinship = centeredIbs(genotypes)
        val additive = MarkerOptions(encoding = MarkerEncoding.additive)
        val mlmAdditive = MlmOptions(marker = additive.copy(classOrder = ClassOrder.Mlm))
        return linkedMapOf(
            "glm genotype" to glm(data),
            "glm additive" to glm(data, GlmOptions(marker = additive)),
            "glm reference" to glm(data, kernel = GlmKernel.Reference),
            "mlm p3d" to mlm(data, kinship),
            "mlm additive" to mlm(data, kinship, mlmAdditive),
            "mlm each marker" to
                mlm(data, kinship, mlmAdditive.copy(varianceEstimation = VarianceEstimation.EachMarker)),
        )
    }

    /** The fields of [r] that are exact on every platform. */
    private fun exact(r: AssociationRecord): String = listOf(
        r.trait, r.markerIndex, r.marker, r.model, r.test, r.encoding, r.effectAllele, r.comparisonAllele,
        r.observations, r.taxa, r.alleleCount, r.minorAlleleCount, r.minorObs, r.numeratorDf, r.denominatorDf,
        r.modelDf, r.flags, r.status, r.skipReason, r.message,
    ).joinToString("\t")

    /** Sums over the tested records, which move if any one record moves: statistic, log10 p, and effect. */
    private fun sums(table: AssociationTable): List<Double> {
        val ok = table.records.filter { it.status == AssociationStatus.Ok }.toList()
        fun sum(value: (AssociationRecord) -> Double) = ok.map(value).filter { !it.isNaN() }.sum()
        return listOf(sum { it.statistic }, sum { it.log10P }, sum { it.effect })
    }

    @Test
    fun glmAndMlmGiveTheSameResultsOnEveryPlatform() = runTest {
        val actual = runs()
        val hashes = actual.mapValues { (_, table) ->
            sha256(table.records.joinToString("\n") { exact(it) }.encodeToByteArray())
        }
        // Each trait's null model (delta, sigma_g^2, REML log-likelihood) is the same in every MLM run.
        val nullModels = actual.getValue("mlm p3d").mixedModels.flatMap {
            listOf(it.delta, it.geneticVariance, it.logLikelihood)
        }
        actual.filterKeys { it.startsWith("mlm") }.values.forEach { table ->
            assertEquals(
                nullModels,
                table.mixedModels.flatMap {
                    listOf(it.delta, it.geneticVariance, it.logLikelihood)
                },
            )
        }
        val numbers = actual.mapValues { (_, table) -> sums(table) } + ("mlm null" to nullModels)
        val report = buildString {
            hashes.forEach { (k, v) -> append("\"$k\" to \"$v\",\n") }
            numbers.forEach { (k, v) -> append("\"$k\" to listOf(${v.joinToString { it.toString() }}),\n") }
        }
        assertEquals(PINNED_HASHES, hashes, "exact fields; the values on this platform are\n$report")
        assertEquals(PINNED_NUMBERS.keys, numbers.keys)
        for ((name, expected) in PINNED_NUMBERS) {
            val values = numbers.getValue(name)
            val relative = if (name.startsWith("mlm")) 1e-6 else 1e-8
            expected.zip(values).forEachIndexed { i, (e, a) ->
                if (name.endsWith("null") || i != 1) {
                    assertClose(e, a, relative, "$name [$i]; the values on this platform are\n$report")
                } else {
                    // A sum of log10 p over n records may differ by n times the per-record tolerance.
                    val n = actual.getValue(name).records.count { it.status == AssociationStatus.Ok }
                    assertTrue(abs(e - a) <= n * 1e-6 + relative * abs(e), "$name log10 p sum: $e vs $a\n$report")
                }
            }
        }
    }

    private companion object {
        // Taken on the JVM (jvmTest) on 2026-12-11.
        val PINNED_HASHES = mapOf(
            "glm genotype" to "8ad01ec18a5a3e0be5fd2db5e7d69fd06d3663b289d650c0d4c28ded93133eb0",
            "glm additive" to "b59597eac05734eb4173544319e6712b201b5110084fd7877b94dd8a6ce677fd",
            "glm reference" to "8ad01ec18a5a3e0be5fd2db5e7d69fd06d3663b289d650c0d4c28ded93133eb0",
            "mlm p3d" to "66d35f2d8e5eabdc09e28d8b971e597420dbe9e873c0138fb730801db9495a6b",
            "mlm additive" to "83878b2c69dfb7c113f55c615427023bc30c6137d8ffbc1be8b6960d47cc083d",
            "mlm each marker" to "83878b2c69dfb7c113f55c615427023bc30c6137d8ffbc1be8b6960d47cc083d",
        )
        val PINNED_NUMBERS = mapOf(
            "glm genotype" to listOf(527.086352499787, -142.65579348501677, 0.0),
            "glm additive" to listOf(303.2503569927078, -63.08322009881651, 3.4588956069875003),
            "glm reference" to listOf(527.086352499787, -142.65579348501677, 0.0),
            "mlm p3d" to listOf(138.46249554760888, -55.74553327378624, -4.264849699929077),
            "mlm additive" to listOf(62.28055493872071, -20.373102183904553, 3.37875387435393),
            "mlm each marker" to listOf(116.68949041366054, -31.680798094899124, 3.3370276569288833),
            "mlm null" to listOf(
                0.4574443616464879,
                1.166302305300089,
                -393.7781247309769,
                0.9533173027923436,
                1.3997230308781203,
                -529.9147944028256,
            ),
        )
    }
}
