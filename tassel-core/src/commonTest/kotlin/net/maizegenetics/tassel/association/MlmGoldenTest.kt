package net.maizegenetics.tassel.association

import kotlinx.coroutines.test.runTest
import net.maizegenetics.tassel.dataset.DataSet
import net.maizegenetics.tassel.distance.DistanceMatrix
import net.maizegenetics.tassel.filter.SiteFilter
import net.maizegenetics.tassel.filter.filterSites
import net.maizegenetics.tassel.stats.mixed.MixedModelInputs
import net.maizegenetics.tassel.stats.mixed.NullModelOptions
import net.maizegenetics.tassel.testing.SuspendLazy
import net.maizegenetics.tassel.testing.assertMatchesGolden
import net.maizegenetics.tassel.testing.goldenText
import kotlin.test.Test
import kotlin.test.assertEquals
import kotlin.time.Duration.Companion.minutes

/**
 * `mlm` against TASSEL 5's P3D MLM goldens (#195): `mlm-p3d`, `mlm-replicates`, and `mlm-synthetic`, through the
 * TASSEL 5-compatible writers. Rounded reports are compared in format, full-precision twins and residuals at the
 * MANIFEST tolerance (`rel 1e-6`). The one departure, `errordf` (M1), is excluded cell by cell by [MlmDepartures].
 *
 * Every run is repeated with the dropped-row strategy forced each way ([MlmDroppedRows]), so the indicator columns
 * and the per-pattern decomposition are each held to TASSEL 5's fits of the kept rows.
 */
class MlmGoldenTest {
    private companion object {
        /** The tutorial runs fit 3 traits at about 1,000 markers, four times; a hosted native runner needs time. */
        val HEAVY = 10.minutes

        val chr9and10Maf = SuspendLazy { filterSites(MixedModelInputs.chr9and10(), SiteFilter(minMaf = 0.05)) }
    }

    private suspend fun check(
        label: String,
        input: DataSet,
        kinship: DistanceMatrix,
        spec: AssociationSpec = AssociationSpec(),
        kinshipTolerance: Double? = null,
    ) {
        val data = AssociationData.of(input, spec)
        val nullModel = kinshipTolerance?.let { NullModelOptions(kinshipTolerance = it) } ?: NullModelOptions()
        val options = MlmOptions(nullModel = nullModel)
        val tables = MlmDroppedRows.entries.map { rows ->
            mlmTable(data, kinship, GenotypeMarkerSource.of(data.data), options, tuning = MlmTuning(droppedRows = rows))
        }
        for ((index, table) in tables.withIndex()) {
            val what = "$label (${MlmDroppedRows.entries[index]})"
            assertEquals(0L, table.summary.failed, "$what: failed records")
            fun stats(form: NumberForm) = buildString { table.writeMlmStatistics(this, form) }
            fun effects(form: NumberForm) = buildString { table.writeMlmEffects(this, form) }
            assertMatchesGolden("golden/$label.stats.txt", stats(NumberForm.Tassel))
            assertMatchesGolden("golden/$label.effects.txt", effects(NumberForm.Tassel))
            MlmDepartures.assertFullMatches(label, "stats", stats(NumberForm.Full))
            assertMatchesGolden("golden/$label.effects.full.txt", effects(NumberForm.Full))
            val residuals = table.mlmResiduals()
            assertEquals(data.traits, residuals.map { it.attributes[1].name }, "$what: residual traits")
            for (table in residuals) {
                val trait = table.attributes[1].name
                assertMatchesGolden(residualGolden(label, data.traits, trait), table.toDelimitedString())
            }
        }
    }

    /**
     * The residuals golden that holds [trait]. The #195 recipes list the `-export` names of the residual files in the
     * reverse of the order TASSEL 5 produces them, so with several traits the file named for one trait holds another's
     * residuals (`*.residuals.EarHT.txt` holds EarDia's); the file is found by the trait named in its header.
     */
    private fun residualGolden(label: String, traits: List<String>, trait: String): String {
        val matching = traits.map { "golden/$label.residuals.$it.txt" }.filter { path ->
            goldenText(path).lines()[2].split('\t')[1] == trait
        }
        assertEquals(1, matching.size, "$label: residual goldens holding $trait: $matching")
        return matching.single()
    }

    private suspend fun tutorial(kinshipName: String, kinship: DistanceMatrix, withQ: Boolean, tolerance: Double?) {
        val inputs = MixedModelInputs
        val dataSet = if (withQ) {
            DataSet.of(chr9and10Maf(), inputs.traits(), inputs.structure())
        } else {
            DataSet.of(chr9and10Maf(), inputs.traits())
        }
        val spec = if (withQ) inputs.tutorialSpec else AssociationSpec()
        check("mlm-p3d/$kinshipName.${if (withQ) "q" else "noq"}", dataSet, kinship, spec, tolerance)
    }

    @Test
    fun tutorialKinshipWithPopulationStructure() = runTest(timeout = HEAVY) {
        tutorial("mdp_kinship", MixedModelInputs.tutorialKinship(), true, MixedModelInputs.TUTORIAL_KINSHIP_TOLERANCE)
    }

    @Test
    fun tutorialKinshipWithoutPopulationStructure() = runTest(timeout = HEAVY) {
        tutorial("mdp_kinship", MixedModelInputs.tutorialKinship(), false, MixedModelInputs.TUTORIAL_KINSHIP_TOLERANCE)
    }

    @Test
    fun centeredIbsWithPopulationStructure() = runTest(timeout = HEAVY) {
        tutorial("centered_ibs", MixedModelInputs.centeredIbs(), true, null)
    }

    @Test
    fun centeredIbsWithoutPopulationStructure() = runTest(timeout = HEAVY) {
        tutorial("centered_ibs", MixedModelInputs.centeredIbs(), false, null)
    }

    @Test
    fun replicatedTaxa() = runTest(timeout = HEAVY) {
        val inputs = MixedModelInputs
        check("mlm-replicates/p3d", DataSet.of(chr9and10Maf(), inputs.replicates()), inputs.tutorialKinship())
    }

    @Test
    fun syntheticFullRankKinship() = runTest {
        val inputs = MixedModelInputs
        check(
            "mlm-synthetic/kinship.p3d",
            DataSet.of(inputs.synthetic(), inputs.syntheticTraits()),
            inputs.syntheticKinship(),
        )
    }

    @Test
    fun syntheticSingularKinship() = runTest {
        val inputs = MixedModelInputs
        check(
            "mlm-synthetic/kinship_singular.p3d",
            DataSet.of(inputs.synthetic(), inputs.syntheticTraits()),
            inputs.syntheticSingular(),
        )
    }
}
