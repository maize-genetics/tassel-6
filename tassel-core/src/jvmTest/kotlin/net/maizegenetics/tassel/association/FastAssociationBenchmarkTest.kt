package net.maizegenetics.tassel.association

import kotlinx.coroutines.Dispatchers
import kotlinx.coroutines.runBlocking
import net.maizegenetics.tassel.dataset.DataSet
import net.maizegenetics.tassel.genotype.InMemoryGenotypeTable
import net.maizegenetics.tassel.genotype.Nucleotide
import net.maizegenetics.tassel.phenotype.AttributeType
import net.maizegenetics.tassel.phenotype.NumericAttribute
import net.maizegenetics.tassel.phenotype.PhenotypeTable
import net.maizegenetics.tassel.position.Chromosome
import net.maizegenetics.tassel.position.Position
import net.maizegenetics.tassel.position.PositionList
import net.maizegenetics.tassel.taxa.TaxaList
import kotlin.random.Random
import kotlin.test.Test
import kotlin.test.assertEquals
import kotlin.time.Duration
import kotlin.time.measureTime

/**
 * Microbenchmarks of the FastAssociation kernels (tassel-6#284): each [FastKernel] on 1,000 taxa and 3, 200, and 2,000
 * traits, with one worker and with every core, reporting pairs with `p <= 1e-5`. Each marker model has rows of its own
 * (tassel-6#286): the additive model, and additive plus dominance on a panel with 5% heterozygotes, where nearly every
 * marker has 2 df, and on the additive model's panel without any, where every marker has 1. Genotypes are in memory and
 * records are dropped, so the time is the base model, the adjusted traits, and the scan. Fails if any kernel's records
 * differ from the reference's in any bit.
 *
 * Stays out of CI. Run with
 * `TASSEL_BENCHMARK=1 ./gradlew :tassel-core:jvmTest --tests '*FastAssociationBenchmarkTest*' --rerun -i`;
 * `TASSEL_BENCHMARK_RUNS` sets the timed runs per row (default 3, after one warm-up), and the median is reported with
 * the range. It takes a few minutes, on a machine doing nothing else. The build leaves the coverage agent out of it.
 */
class FastAssociationBenchmarkTest {
    @Test
    fun fastAssociationKernels() {
        if (System.getenv("TASSEL_BENCHMARK") != "1") return
        val runs = System.getenv("TASSEL_BENCHMARK_RUNS")?.toInt() ?: 3
        runBlocking(Dispatchers.Default) {
            println(
                "| Model | Traits | Markers | 1-df markers | Workers | Markers a run | Kernel | Median | Range | " +
                    "Tests/s | vs Reference |",
            )
            println("|---|---|---|---|---|---|---|---|---|---|---|")
            for ((traits, markers) in listOf(3 to 10_000, 200 to 4_096, 2_000 to 2_048)) {
                val inbred = panel(taxa = 1_000, markers = markers, traits = traits)
                val outbred = panel(taxa = 1_000, markers = markers, traits = traits, heterozygotes = 0.05)
                for (workers in listOf(1, associationWorkerCount()).distinct()) {
                    bench(inbred, MarkerEncoding.additive, workers, runs)
                    bench(outbred, MarkerEncoding.additiveDominance, workers, runs)
                    bench(inbred, MarkerEncoding.additiveDominance, workers, runs)
                }
            }
        }
    }

    private suspend fun bench(input: FastAssociationData, encoding: MarkerEncoding, workers: Int, runs: Int) {
        val options = FastAssociationOptions(1e-5, encoding)
        val traits = input.traits.size
        val markers = input.data.genotypes.numberOfSites
        val runLength = minOf(fastRunLength(options, traits, workers), markers)
        var reference: Kept? = null
        for (kernel in FastKernel.entries) {
            val kept = Kept()
            var oneDf = 0
            val times = List(runs + 1) {
                kept.records.clear()
                measureTime {
                    oneDf = fastAssociation(input, options, kept, workers = workers, kernel = kernel).oneDfMarkers
                }
            }.drop(1).sorted()
            kept.median = times[times.size / 2]
            val base = reference ?: kept.also { reference = it }
            assertEquals(base.records, kept.records, "$kernel, $encoding, $traits traits, $workers workers")
            val rate = traits.toLong() * markers / seconds(kept.median) / 1e6
            val median = "%.3f s".format(seconds(kept.median))
            val range = "%.3f to %.3f".format(seconds(times.first()), seconds(times.last()))
            val speedup = "%.2fx".format(seconds(base.median) / seconds(kept.median))
            val tests = "%.2fM".format(rate)
            println(
                "| $encoding | $traits | $markers | $oneDf | $workers | $runLength | $kernel | $median | $range | " +
                    "$tests | $speedup |",
            )
        }
    }

    private fun seconds(time: Duration) = time.inWholeNanoseconds / 1e9

    private class Kept : AssociationSink {
        val records = ArrayList<AssociationRecord>()
        var median = Duration.ZERO

        override suspend fun accept(chunk: AssociationChunk) {
            records += chunk.records
        }
    }

    /**
     * Homozygous calls but for a share of [heterozygotes], minor allele frequency 5% to 50%, 2% missing; three covariates;
     * a causal site per trait.
     */
    private fun panel(taxa: Int, markers: Int, traits: Int, heterozygotes: Double = 0.0): FastAssociationData {
        val random = Random(284)
        val names = List(taxa) { "s$it" }
        val (major, minor, missing, het) = listOf("AA", "CC", "NN", "AC").map { Nucleotide.genotype(it) }
        val calls = ByteArray(taxa * markers)
        for (site in 0 until markers) {
            val frequency = random.nextDouble(0.05, 0.5)
            for (taxon in 0 until taxa) {
                calls[site * taxa + taxon] = when {
                    random.nextDouble() < 0.02 -> missing
                    heterozygotes > 0 && random.nextDouble() < heterozygotes -> het
                    random.nextDouble() < frequency -> minor
                    else -> major
                }
            }
        }
        val genotypes = InMemoryGenotypeTable.wrap(
            TaxaList.of(names),
            PositionList(List(markers) { Position(Chromosome.of(1), it + 1, "S$it") }),
            calls,
        )
        val covariates = List(3) { FloatArray(taxa) { random.nextDouble(-1.0, 1.0).toFloat() } }
        val attributes = List(traits) { trait ->
            val causal = trait * 7 % markers
            val y = FloatArray(taxa) { t ->
                val effect = if (calls[causal * taxa + t] == minor) 0.5 else 0.0
                (50 + effect + covariates[0][t] + random.nextDouble(-2.0, 2.0)).toFloat()
            }
            NumericAttribute("y$trait", AttributeType.data, y)
        } + covariates.mapIndexed { i, c -> NumericAttribute("PC${i + 1}", AttributeType.covariate, c) }
        val phenotype = PhenotypeTable(listOf(PhenotypeTable.taxa(names)) + attributes)
        return runBlocking { FastAssociationData.of(DataSet.of(genotypes, phenotype)) }
    }
}
