package net.maizegenetics.tassel.association

import kotlinx.coroutines.Dispatchers
import kotlinx.coroutines.runBlocking
import kotlinx.io.Buffer
import net.maizegenetics.tassel.dataset.DataSet
import net.maizegenetics.tassel.distance.DistanceMatrix
import net.maizegenetics.tassel.distance.centeredIbs
import net.maizegenetics.tassel.distance.kinshipWorkerCount
import net.maizegenetics.tassel.io.HapMap
import net.maizegenetics.tassel.phenotype.PhenotypeFiles
import net.maizegenetics.tassel.stats.mixed.KinshipIncidence
import net.maizegenetics.tassel.stats.mixed.NullMixedModel
import net.maizegenetics.tassel.stats.mixed.NullModelOptions
import net.maizegenetics.tassel.stats.model.DesignMatrix
import net.maizegenetics.tassel.testing.TestData
import kotlin.test.Test
import kotlin.time.Duration
import kotlin.time.measureTime

/**
 * Microbenchmarks of the MLM kernel for the tassel-6#198 handoff: P3D and EachMarker on one worker and on every core,
 * on the tutorial (281 x 3,093, three traits, Q1 and Q2, the tutorial kinship) and on [syntheticGlmPanel] with a Centered
 * IBS kinship of its own genotypes: P3D at 1,000 x 100,000, and EachMarker at 1,000 x 2,000 (a full 100,000-marker
 * EachMarker run is hours long; its rate is per marker). Genotypes are in memory and reading them, and computing the
 * synthetic kinship, are not timed; records go to a discarding sink. The null models (one `n x n` eigendecomposition per
 * trait) are also timed on their own, so marker testing is the rest. The rotation inside a worker is itself spread over
 * the cores by the dense kernels, so one worker is not one core.
 *
 * Stays out of CI. Run with `TASSEL_BENCHMARK=1 ./gradlew :tassel-core:jvmTest --tests '*MlmBenchmarkTest*' --rerun
 * --no-configuration-cache -i`; `TASSEL_BENCHMARK_RUNS` sets the timed runs per row on the tutorial (default 3, after one
 * warm-up; one run each on the synthetic panels), and the median is reported.
 */
class MlmBenchmarkTest {
    @Test
    fun mlmKernels() {
        if (System.getenv("TASSEL_BENCHMARK") != "1") return
        val runs = System.getenv("TASSEL_BENCHMARK_RUNS")?.toInt() ?: 3
        runBlocking(Dispatchers.Default) {
            println("cores: ${associationWorkerCount()} association workers, ${kinshipWorkerCount()} kernel workers")
            println("| Dataset | Variance | Workers | Median | Null models | Marker-trait fits/s |")
            println("|---|---|---|---|---|---|")
            val (tutorial, tutorialKinship) = tutorial()
            val loose = NullModelOptions(kinshipTolerance = 1e-2)
            for (method in listOf(VarianceEstimation.P3d, VarianceEstimation.EachMarker)) {
                bench("tutorial 281 x 3,093", tutorial, tutorialKinship, loose, method, runs)
            }
            val big = syntheticGlmPanel(taxa = 1_000, markers = 100_000)
            val bigKinship = centeredIbs(big.data.genotypes)
            bench(
                "synthetic 1,000 x 100,000",
                big,
                bigKinship,
                NullModelOptions(),
                VarianceEstimation.P3d,
                1,
                warm = false,
            )
            val slice = syntheticGlmPanel(taxa = 1_000, markers = 2_000)
            val sliceKinship = centeredIbs(slice.data.genotypes)
            bench(
                "synthetic 1,000 x 2,000",
                slice,
                sliceKinship,
                NullModelOptions(),
                VarianceEstimation.EachMarker,
                1,
                warm = false,
            )
        }
    }

    private suspend fun bench(
        name: String,
        data: AssociationData,
        kinship: DistanceMatrix,
        nullModel: NullModelOptions,
        method: VarianceEstimation,
        runs: Int,
        warm: Boolean = true,
    ) {
        val options = MlmOptions(nullModel = nullModel, varianceEstimation = method)
        val fits = data.traits.size.toLong() * GenotypeMarkerSource.of(data.data).numberOfMarkers
        val nullModels = nullModels(data, kinship, nullModel)
        val cores = associationWorkerCount()
        for (workers in listOf(1, cores).distinct()) {
            val time = time(runs, warm) {
                mlm(data, kinship, GenotypeMarkerSource.of(data.data), options, Discard, workers = workers)
            }
            val seconds = time.inWholeNanoseconds / 1e9
            val testing = seconds - nullModels.inWholeNanoseconds / 1e9
            println(
                "| $name | ${method.name} | $workers | %.2f s | %.2f s | %.0f |".format(
                    seconds,
                    nullModels.inWholeNanoseconds / 1e9,
                    fits / testing,
                ),
            )
        }
    }

    /** The null models of every trait, fitted alone: the decomposition and the REML search. */
    private suspend fun nullModels(
        data: AssociationData,
        kinship: DistanceMatrix,
        options: NullModelOptions,
    ): Duration {
        val phenotype = data.data.phenotype
        return measureTime {
            for (trait in data.traits.indices) {
                val observations = data.observations(trait)
                    .filter { kinship.taxa.indexOf(phenotype.taxon(it)) >= 0 }.toIntArray()
                val design = DesignMatrix.build(data.baseSpec(trait), phenotype, observations, MLM_RANK_TOLERANCE)
                val incidence = KinshipIncidence.of(kinship, observations.map { phenotype.taxon(it) })
                NullMixedModel.fit(design, incidence, options)
            }
        }
    }

    private suspend fun time(runs: Int, warm: Boolean, block: suspend () -> Unit): Duration {
        if (warm) block()
        val times = (0 until runs).map { measureTime { block() } }.sorted()
        return times[times.size / 2]
    }

    private object Discard : AssociationSink {
        override suspend fun accept(chunk: AssociationChunk) = Unit
    }

    private suspend fun tutorial(): Pair<AssociationData, DistanceMatrix> {
        val genotypes = HapMap.read(Buffer().also { it.write(TestData.readBytes("tutorial/mdp_genotype.hmp.txt")) })
        suspend fun phenotype(path: String) =
            PhenotypeFiles.read(Buffer().also { it.write(TestData.readBytes(path)) }).table
        val input = DataSet.of(
            genotypes,
            phenotype("tutorial/mdp_traits.txt"),
            phenotype("tutorial/mdp_population_structure.txt"),
        )
        val data = AssociationData.of(input, AssociationSpec(covariates = listOf("Q1", "Q2")))
        val kinship = net.maizegenetics.tassel.stats.mixed.MixedModelInputs.tutorialKinship()
        return data to kinship
    }
}
