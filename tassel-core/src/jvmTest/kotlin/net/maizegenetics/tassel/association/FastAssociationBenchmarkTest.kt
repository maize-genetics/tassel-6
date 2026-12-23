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
 * traits, with one worker and with every core, reporting pairs with `p <= 1e-5`. Genotypes are in memory and records are
 * dropped, so the time is the base model, the adjusted traits, and the scan. Every kernel runs with two schedules: the
 * shipped one, whose runs give a worker one marker once there are many traits, and one whose runs hold a full tile
 * ([TILE_MARKERS]) for every worker. Fails if any kernel's records differ from the reference's in any bit.
 *
 * Stays out of CI. Run with
 * `TASSEL_BENCHMARK=1 ./gradlew :tassel-core:jvmTest --tests '*FastAssociationBenchmarkTest*' --rerun -i`;
 * `TASSEL_BENCHMARK_RUNS` sets the timed runs per row (default 3, after one warm-up), and the median is reported with
 * the range. It takes about a minute, on a machine doing nothing else. The build leaves the coverage agent out of it.
 */
class FastAssociationBenchmarkTest {
    @Test
    fun fastAssociationKernels() {
        if (System.getenv("TASSEL_BENCHMARK") != "1") return
        val runs = System.getenv("TASSEL_BENCHMARK_RUNS")?.toInt() ?: 3
        runBlocking(Dispatchers.Default) {
            println("| Traits | Markers | Workers | Markers a run | Kernel | Median | Range | Tests/s | vs Reference |")
            println("|---|---|---|---|---|---|---|---|---|")
            for ((traits, markers) in listOf(3 to 10_000, 200 to 4_096, 2_000 to 2_048)) {
                val input = panel(taxa = 1_000, markers = markers, traits = traits)
                for (workers in listOf(1, associationWorkerCount()).distinct()) {
                    val shipped = FastAssociationOptions.DEFAULT_CHUNK_RECORDS
                    for (chunk in listOf(shipped, maxOf(shipped, TILE_MARKERS * workers * traits)).distinct()) {
                        bench(input, FastAssociationOptions(1e-5, chunkRecords = chunk), workers, runs)
                    }
                }
            }
        }
    }

    private suspend fun bench(input: FastAssociationData, options: FastAssociationOptions, workers: Int, runs: Int) {
        val traits = input.traits.size
        val markers = input.data.genotypes.numberOfSites
        val runLength = maxOf(options.chunkRecords / traits, workers).coerceAtMost(minOf(options.blockSize, markers))
        var reference: Kept? = null
        for (kernel in FastKernel.entries) {
            val kept = Kept()
            val times = List(runs + 1) {
                kept.records.clear()
                measureTime { fastAssociation(input, options, kept, workers = workers, kernel = kernel) }
            }.drop(1).sorted()
            kept.median = times[times.size / 2]
            val base = reference ?: kept.also { reference = it }
            assertEquals(base.records, kept.records, "$kernel, $traits traits, $workers workers")
            val rate = traits.toLong() * markers / seconds(kept.median) / 1e6
            val median = "%.3f s".format(seconds(kept.median))
            val range = "%.3f to %.3f".format(seconds(times.first()), seconds(times.last()))
            val speedup = "%.2fx".format(seconds(base.median) / seconds(kept.median))
            val tests = "%.2fM".format(rate)
            println("| $traits | $markers | $workers | $runLength | $kernel | $median | $range | $tests | $speedup |")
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

    /** Homozygous calls, minor allele frequency 5% to 50%, 2% missing; three covariates; a causal site per trait. */
    private fun panel(taxa: Int, markers: Int, traits: Int): FastAssociationData {
        val random = Random(284)
        val names = List(taxa) { "s$it" }
        val (major, minor, missing) = listOf("AA", "CC", "NN").map { Nucleotide.genotype(it) }
        val calls = ByteArray(taxa * markers)
        for (site in 0 until markers) {
            val frequency = random.nextDouble(0.05, 0.5)
            for (taxon in 0 until taxa) {
                calls[site * taxa + taxon] = when {
                    random.nextDouble() < 0.02 -> missing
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
