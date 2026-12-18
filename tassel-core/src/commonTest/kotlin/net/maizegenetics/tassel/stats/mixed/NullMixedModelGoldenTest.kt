package net.maizegenetics.tassel.stats.mixed

import kotlinx.coroutines.test.runTest
import net.maizegenetics.tassel.association.AssociationSpec
import net.maizegenetics.tassel.dataset.DataSet
import net.maizegenetics.tassel.distance.DistanceMatrix
import net.maizegenetics.tassel.testing.GoldenManifest
import net.maizegenetics.tassel.testing.TestData
import net.maizegenetics.tassel.testing.Tolerance
import kotlin.math.abs
import kotlin.math.max
import kotlin.test.Test
import kotlin.test.assertEquals
import kotlin.test.assertTrue
import kotlin.test.fail

/**
 * The REML null model against the `None` rows of TASSEL 5's MLM goldens (#195): `Genetic Var`, `Residual Var`, `h^2`
 * from them, and `-2LnLikelihood`, at the MANIFEST tolerance of each `.full.txt` (ADR-0029), plus the objective check:
 * scored with this port's likelihood, the port's `delta` is at least as good as TASSEL 5's, to `abs 1e-8`.
 */
class NullMixedModelGoldenTest {
    private class NullRow(
        val genetic: Double,
        val residual: Double,
        val minusTwoLogLikelihood: Double,
        val errorDf: Int,
    )

    private fun nullRows(path: String): Map<String, NullRow> {
        val lines = TestData.readText(path).lines().filter { it.isNotEmpty() }
        val header = lines.first().split('\t')
        fun column(name: String) = header.indexOf(name).also { check(it >= 0) { "$path has no $name column" } }
        val trait = column("Trait")
        val marker = column("Marker")
        val genetic = column("Genetic Var")
        val residual = column("Residual Var")
        val likelihood = column("-2LnLikelihood")
        val errorDf = column("errordf")
        return lines.drop(1).map { it.split('\t') }.filter { it[marker] == "None" }.associate {
            it[trait] to NullRow(
                it[genetic].toDouble(),
                it[residual].toDouble(),
                it[likelihood].toDouble(),
                it[errorDf].toInt(),
            )
        }
    }

    private fun assertClose(expected: Double, actual: Double, tolerance: Double, what: String) {
        val scale = max(abs(expected), Double.MIN_VALUE)
        assertTrue(abs(actual - expected) <= tolerance * scale, "$what: expected $expected, got $actual")
    }

    private suspend fun check(
        golden: String,
        dataSet: DataSet,
        kinship: DistanceMatrix,
        spec: AssociationSpec = AssociationSpec(),
        kinshipTolerance: Double? = null,
        expectFlags: (String) -> Set<MixedModelFlag> = { emptySet() },
    ) {
        val path = "golden/$golden"
        val relative = when (val tolerance = GoldenManifest.load().tolerance(path)) {
            is Tolerance.Relative -> tolerance.value
            else -> fail("$path should have a relative tolerance, not $tolerance")
        }
        val expected = nullRows(path)
        val options = kinshipTolerance?.let { NullModelOptions(kinshipTolerance = it) } ?: NullModelOptions()
        val traits = MixedModelInputs.traits(dataSet, kinship, spec)
        assertEquals(expected.keys, traits.map { it.trait }.toSet(), "$golden traits")
        for (inputs in traits) {
            val row = expected.getValue(inputs.trait)
            val label = "$golden ${inputs.trait}"
            val fit = NullMixedModel.fit(inputs.design, inputs.incidence, options)
            val model = (fit as? NullModelFit.Success)?.model
                ?: fail("$label failed: ${(fit as NullModelFit.Failure).reason.message}")
            assertClose(row.genetic, model.geneticVariance, relative, "$label Genetic Var")
            assertClose(row.residual, model.residualVariance, relative, "$label Residual Var")
            assertClose(row.genetic / (row.genetic + row.residual), model.heritability, relative, "$label h^2")
            assertClose(
                row.minusTwoLogLikelihood,
                model.tassel5MinusTwoLogLikelihood,
                relative,
                "$label -2LnLikelihood",
            )
            // TASSEL 5 prints errordf as n - (q - 1) in the None row; this pins the observation set and the rank.
            assertEquals(row.errorDf, model.observations - model.rank + 1, "$label observations and rank")
            assertEquals(expectFlags(inputs.trait), model.flags, "$label flags")

            // ADR-0029's objective check: TASSEL 5's delta, scored with this port's likelihood, is no better.
            val tassel5Delta = row.residual / row.genetic
            val theirs = model.logLikelihoodAt(tassel5Delta)
            assertTrue(model.logLikelihood >= theirs - OBJECTIVE_TOLERANCE, "$label: ${model.logLikelihood} < $theirs")
        }
    }

    private suspend fun tutorial(kinship: String, matrix: DistanceMatrix, withQ: Boolean, tolerance: Double?) {
        val inputs = MixedModelInputs
        val dataSet = if (withQ) {
            DataSet.of(inputs.chr9and10(), inputs.traits(), inputs.structure())
        } else {
            DataSet.of(inputs.chr9and10(), inputs.traits())
        }
        val spec = if (withQ) inputs.tutorialSpec else AssociationSpec()
        val flags = if (tolerance != null) setOf(MixedModelFlag.IndefiniteKinship) else emptySet()
        check(
            "mlm-p3d/$kinship.${if (withQ) "q" else "noq"}.stats.full.txt",
            dataSet,
            matrix,
            spec,
            tolerance,
        ) { flags }
    }

    @Test
    fun tutorialKinshipWithPopulationStructure() = runTest {
        tutorial("mdp_kinship", MixedModelInputs.tutorialKinship(), true, MixedModelInputs.TUTORIAL_KINSHIP_TOLERANCE)
    }

    @Test
    fun tutorialKinshipWithoutPopulationStructure() = runTest {
        tutorial("mdp_kinship", MixedModelInputs.tutorialKinship(), false, MixedModelInputs.TUTORIAL_KINSHIP_TOLERANCE)
    }

    @Test
    fun centeredIbsWithPopulationStructure() = runTest {
        tutorial("centered_ibs", MixedModelInputs.centeredIbs(), true, null)
    }

    @Test
    fun centeredIbsWithoutPopulationStructure() = runTest {
        tutorial("centered_ibs", MixedModelInputs.centeredIbs(), false, null)
    }

    @Test
    fun replicatedTaxa() = runTest {
        val inputs = MixedModelInputs
        // 32 taxa of the tutorial kinship; on them it is positive definite, so the default tolerance applies.
        check(
            "mlm-replicates/p3d.stats.full.txt",
            DataSet.of(inputs.chr9and10(), inputs.replicates()),
            inputs.tutorialKinship(),
        )
    }

    @Test
    fun syntheticFullRankKinship() = runTest {
        val inputs = MixedModelInputs
        check(
            "mlm-synthetic/kinship.p3d.stats.full.txt",
            DataSet.of(inputs.synthetic(), inputs.syntheticTraits()),
            inputs.syntheticKinship(),
        ) {
            when (it) {
                "y_upper" -> setOf(MixedModelFlag.BoundaryHigh)
                "y_lower" -> setOf(MixedModelFlag.BoundaryLow)
                else -> emptySet()
            }
        }
    }

    @Test
    fun syntheticSingularKinship() = runTest {
        val inputs = MixedModelInputs
        check(
            "mlm-synthetic/kinship_singular.p3d.stats.full.txt",
            DataSet.of(inputs.synthetic(), inputs.syntheticTraits()),
            inputs.syntheticSingular(),
        ) { setOf(MixedModelFlag.BoundaryHigh) }
    }

    @Test
    fun tassel5sOwnExpectedResults() = runTest {
        // TASSEL 5's ExpectedResults/MLM_statistics_nocomp_nop3d.txt (#195): EarHT on a Centered IBS kinship of chr 9
        // and 10. TASSEL 5 fit it with the kinship in memory, in double precision; the file it exported, which is what
        // can be read back, holds that kinship as Float, so the two fits differ in about the seventh digit. They are
        // compared at the MLM statistics tolerance of the MANIFEST, with the objective check alongside.
        val inputs = MixedModelInputs
        val directory = "golden/mlm-t5-expected"
        val relative = (
            GoldenManifest.load().tolerance(
                "golden/mlm-p3d/mdp_kinship.q.stats.full.txt",
            ) as Tolerance.Relative
            ).value
        val row = TestData.readText("$directory/MLM_statistics_nocomp_nop3d.txt").lines()
            .map { it.split('\t') }.single { it.size > 1 && it[1] == "None" }
        val traits = MixedModelInputs.traits(
            DataSet.of(inputs.chr9and10(), inputs.phenotype("$directory/earht.txt")),
            inputs.kinship("$directory/kinship_chr9_10.txt"),
        )
        val model = (
            NullMixedModel.fit(
                traits.single().design,
                traits.single().incidence,
            ) as NullModelFit.Success
            ).model
        val genetic = row[15].toDouble()
        val residual = row[16].toDouble()
        assertClose(genetic, model.geneticVariance, relative, "Genetic Var")
        assertClose(residual, model.residualVariance, relative, "Residual Var")
        assertClose(row[17].toDouble(), model.tassel5MinusTwoLogLikelihood, relative, "-2LnLikelihood")
        assertEquals(row[13].toInt(), model.observations - model.rank + 1)
        assertEquals(emptySet(), model.flags)
        val theirs = model.logLikelihoodAt(residual / genetic)
        assertTrue(model.logLikelihood >= theirs - OBJECTIVE_TOLERANCE, "${model.logLikelihood} < $theirs")
    }

    private companion object {
        /** ADR-0029: the port's optimum may not score worse than TASSEL 5's by more than this. */
        const val OBJECTIVE_TOLERANCE = 1e-8
    }
}
