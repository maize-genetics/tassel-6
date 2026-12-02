package net.maizegenetics.tassel.stats.mixed

import kotlinx.coroutines.test.runTest
import net.maizegenetics.tassel.association.AssociationSpec
import net.maizegenetics.tassel.dataset.DataSet
import net.maizegenetics.tassel.distance.DistanceMatrix
import net.maizegenetics.tassel.testing.OracleManifest
import net.maizegenetics.tassel.testing.TestData
import net.maizegenetics.tassel.testing.assertDelimitedMatches
import kotlin.test.Test
import kotlin.test.assertTrue
import kotlin.test.fail

/**
 * The REML null model against the independent base-R fits in `testdata/oracle/models/` (#196, ADR-0029 kind 2):
 * `mlm-null.tsv` (counts, `delta`, variance components, `h^2`, log-likelihood, boundary) and `mlm-null-profile.tsv`
 * (the log-likelihood at fixed `delta`, which checks the function itself, constants included), at the MANIFEST
 * tolerances. The oracle factors `Z K Z' + delta I` by Cholesky at every `delta`; this port never does.
 */
class NullMixedModelOracleTest {
    private class Fitted(val label: String, val model: NullMixedModel)

    private suspend fun fitAll(): List<Fitted> {
        val inputs = MixedModelInputs
        val fitted = ArrayList<Fitted>()
        suspend fun add(
            prefix: String,
            dataSet: DataSet,
            kinship: DistanceMatrix,
            spec: AssociationSpec,
            tolerance: Double?,
        ) {
            val options = tolerance?.let { NullModelOptions(kinshipTolerance = it) } ?: NullModelOptions()
            for (trait in inputs.traits(dataSet, kinship, spec)) {
                when (val fit = NullMixedModel.fit(trait.design, trait.incidence, options)) {
                    is NullModelFit.Success -> fitted += Fitted("$prefix.${trait.trait}", fit.model)
                    is NullModelFit.Failure -> fail("$prefix.${trait.trait} failed: ${fit.reason.message}")
                }
            }
        }
        val noSpec = AssociationSpec()
        for ((name, kinship, tolerance) in listOf(
            Triple("mdp_kinship", inputs.tutorialKinship(), MixedModelInputs.TUTORIAL_KINSHIP_TOLERANCE),
            Triple("centered_ibs", inputs.centeredIbs(), null),
        )) {
            val withQ = DataSet.of(inputs.chr9and10(), inputs.traits(), inputs.structure())
            add("$name.q", withQ, kinship, inputs.tutorialSpec, tolerance)
            add("$name.noq", DataSet.of(inputs.chr9and10(), inputs.traits()), kinship, noSpec, tolerance)
        }
        add("replicates", DataSet.of(inputs.chr9and10(), inputs.replicates()), inputs.tutorialKinship(), noSpec, null)
        val synthetic = DataSet.of(inputs.synthetic(), inputs.syntheticTraits())
        add("synthetic.kinship", synthetic, inputs.syntheticKinship(), noSpec, null)
        add("synthetic.kinship_singular", synthetic, inputs.syntheticSingular(), noSpec, null)
        return fitted
    }

    private fun number(value: Double): String = if (value.isNaN()) "NA" else value.toString()

    private fun rows(path: String): List<List<String>> =
        TestData.readOracleText(path).lines().filter { it.isNotEmpty() }.drop(1).map { it.split('\t') }

    private fun compare(path: String, actual: String) {
        val tolerance = OracleManifest.load().tolerance("oracle/$path")
        assertDelimitedMatches(TestData.readOracleText(path), actual, tolerance, source = "oracle/$path")
    }

    @Test
    fun varianceComponentsMatchTheRFits() = runTest {
        val fitted = fitAll().associateBy { it.label }
        val path = "models/mlm-null.tsv"
        val expected = rows(path)
        val actual = buildString {
            append("model\tobservations\ttaxa\trank\tdelta\tgenetic_variance\tresidual_variance\theritability\t")
            append("log_likelihood\tboundary\n")
            for (row in expected) {
                val label = row[0]
                val model = fitted[label]?.model ?: fail("no fit for $label")
                val boundary = when {
                    MixedModelFlag.BoundaryLow in model.flags -> "low"
                    MixedModelFlag.BoundaryHigh in model.flags -> "high"
                    else -> "none"
                }
                val cells = listOf(
                    label,
                    model.observations.toString(),
                    model.taxa.toString(),
                    model.rank.toString(),
                    number(model.delta),
                    number(model.geneticVariance),
                    number(model.residualVariance),
                    number(model.heritability),
                    number(model.logLikelihood),
                    boundary,
                )
                append(cells.joinToString("\t")).append('\n')

                // The oracle's delta, scored with this port's likelihood, is no better than this port's (ADR-0029).
                val theirs = model.logLikelihoodAt(row[4].toDouble())
                assertTrue(model.logLikelihood >= theirs - 1e-8, "$label: ${model.logLikelihood} < $theirs")
            }
        }
        compare(path, actual)
    }

    @Test
    fun theLikelihoodFunctionMatchesRAtFixedDelta() = runTest {
        val fitted = fitAll().associateBy { it.label }
        val path = "models/mlm-null-profile.tsv"
        val actual = buildString {
            append("model\tdelta\tlog_likelihood\n")
            for (row in rows(path)) {
                val model = fitted[row[0]]?.model ?: fail("no fit for ${row[0]}")
                append(row[0]).append('\t').append(row[1]).append('\t')
                append(number(model.logLikelihoodAt(row[1].toDouble()))).append('\n')
            }
        }
        compare(path, actual)
    }
}
