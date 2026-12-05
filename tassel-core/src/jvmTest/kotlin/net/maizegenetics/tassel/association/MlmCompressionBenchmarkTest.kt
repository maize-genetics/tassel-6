package net.maizegenetics.tassel.association

import kotlinx.coroutines.Dispatchers
import kotlinx.coroutines.runBlocking
import net.maizegenetics.tassel.dataset.DataSet
import net.maizegenetics.tassel.distance.DistanceMatrix
import net.maizegenetics.tassel.distance.centeredIbs
import net.maizegenetics.tassel.stats.mixed.KinshipIncidence
import net.maizegenetics.tassel.stats.mixed.MixedModelInputs
import net.maizegenetics.tassel.stats.mixed.NullModelOptions
import net.maizegenetics.tassel.stats.model.DesignMatrix
import kotlin.test.Test
import kotlin.time.Duration
import kotlin.time.measureTime

/**
 * The null models of [MlmCompression.Optimum] alone (tassel-6#199's follow-up): every compression level of every trait,
 * with no marker testing, on the tutorial (three traits, Q1 and Q2) with the tutorial kinship and with Centered IBS,
 * and on one trait of [syntheticGlmPanel] at 500 taxa with a Centered IBS kinship of its own genotypes, which shows how
 * the cost grows with the taxa. Reading the inputs and computing the synthetic kinship are not timed.
 *
 * Stays out of CI. Run with `TASSEL_BENCHMARK=1 ./gradlew :tassel-core:jvmTest --tests '*MlmCompressionBenchmarkTest*'
 * --rerun --no-configuration-cache -i`; `TASSEL_BENCHMARK_RUNS` sets the timed runs per row on the tutorial (default 3,
 * after one warm-up; one run on the synthetic panel), and the median is reported.
 */
class MlmCompressionBenchmarkTest {
    @Test
    fun optimumNullModels() {
        if (System.getenv("TASSEL_BENCHMARK") != "1") return
        val runs = System.getenv("TASSEL_BENCHMARK_RUNS")?.toInt() ?: 3
        runBlocking(Dispatchers.Default) {
            println("| Dataset | Kinship | Traits | Taxa | Levels | Median | Per level |")
            println("|---|---|---|---|---|---|---|")
            val inputs = MixedModelInputs
            val tutorial = DataSet.of(inputs.chr9and10(), inputs.traits(), inputs.structure())
            val loose = NullModelOptions(kinshipTolerance = inputs.TUTORIAL_KINSHIP_TOLERANCE)
            val tutorialTraits = traits(tutorial, inputs.tutorialKinship(), inputs.tutorialSpec)
            bench("tutorial", "mdp_kinship", tutorialTraits, loose, runs)
            val ibsTraits = traits(tutorial, inputs.centeredIbs(), inputs.tutorialSpec)
            bench("tutorial", "Centered IBS", ibsTraits, NullModelOptions(), runs)
            val panel = syntheticGlmPanel(taxa = 500, markers = 5_000)
            val panelKinship = centeredIbs(panel.data.genotypes)
            val panelTraits = traits(panel, panelKinship).take(1)
            bench("synthetic 500 x 5,000", "Centered IBS", panelTraits, NullModelOptions(), 1, warm = false)
        }
    }

    private class Trait(val design: DesignMatrix, val incidence: KinshipIncidence)

    private suspend fun traits(input: DataSet, kinship: DistanceMatrix, spec: AssociationSpec): List<Trait> =
        traits(AssociationData.of(input, spec), kinship)

    private suspend fun traits(data: AssociationData, kinship: DistanceMatrix): List<Trait> {
        val phenotype = data.data.phenotype
        return data.traits.indices.map { trait ->
            val observations = data.observations(trait)
                .filter { kinship.taxa.indexOf(phenotype.taxon(it)) >= 0 }.toIntArray()
            val design = DesignMatrix.build(data.baseSpec(trait), phenotype, observations, MLM_RANK_TOLERANCE)
            Trait(design, KinshipIncidence.of(kinship, observations.map { phenotype.taxon(it) }))
        }
    }

    private suspend fun bench(
        name: String,
        kinship: String,
        traits: List<Trait>,
        options: NullModelOptions,
        runs: Int,
        warm: Boolean = true,
    ) {
        var levels = 0
        val time = time(runs, warm) {
            levels = 0
            for (trait in traits) {
                val result = compressedNullModel(trait.design, trait.incidence, MlmCompression.Optimum, options)
                levels += result.levels.size + result.failedLevels
            }
        }
        val seconds = time.inWholeNanoseconds / 1e9
        val taxa = traits.joinToString("/") { it.incidence.taxa.toString() }
        println(
            "| $name | $kinship | ${traits.size} | $taxa | $levels | %.2f s | %.1f ms |".format(
                seconds,
                1e3 * seconds / levels,
            ),
        )
    }

    private suspend fun time(runs: Int, warm: Boolean, block: suspend () -> Unit): Duration {
        if (warm) block()
        val times = (0 until runs).map { measureTime { block() } }.sorted()
        return times[times.size / 2]
    }
}
