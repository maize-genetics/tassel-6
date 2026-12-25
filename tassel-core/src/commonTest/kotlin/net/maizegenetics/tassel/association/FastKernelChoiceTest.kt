package net.maizegenetics.tassel.association

import kotlinx.coroutines.Dispatchers
import kotlinx.coroutines.test.runTest
import kotlinx.coroutines.withContext
import kotlinx.io.buffered
import kotlinx.io.files.Path
import kotlinx.io.files.SystemFileSystem
import kotlinx.io.files.SystemTemporaryDirectory
import kotlinx.io.readString
import net.maizegenetics.tassel.genotype.InMemoryGenotypeTable
import net.maizegenetics.tassel.genotype.Nucleotide
import net.maizegenetics.tassel.io.systemFileSystemAvailable
import net.maizegenetics.tassel.join.JoinType
import net.maizegenetics.tassel.join.alignGenotypePhenotype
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
import kotlin.test.assertFailsWith
import kotlin.test.assertTrue
import kotlin.time.Duration.Companion.minutes

/**
 * Which kernel a `fast-association` scan runs when none is named (tassel-6#287), and that naming one, or none, changes
 * nothing but the kernel: the records, their order and chunks, the counts, and the refusals.
 */
class FastKernelChoiceTest {
    private companion object {
        val ENCODINGS = listOf(MarkerEncoding.additive, MarkerEncoding.additiveDominance)

        /** None named, and each named. */
        val ROUTES: List<FastKernel?> = listOf<FastKernel?>(null) + FastKernel.entries

        /** Workers enough that the few traits of these tests are scanned without tiles, where one worker uses them. */
        const val MANY = 64
    }

    /** Every chunk as it came. */
    private class Chunks : AssociationSink {
        val all = ArrayList<AssociationChunk>()

        override suspend fun accept(chunk: AssociationChunk) {
            all += chunk
        }
    }

    private class Run(val chunks: List<List<AssociationRecord>>, val summary: FastAssociationSummary)

    private suspend fun run(
        input: FastAssociationData,
        options: FastAssociationOptions,
        workers: Int,
        kernel: FastKernel?,
    ): Run = withContext(Dispatchers.Default) {
        val sink = Chunks()
        val summary = fastAssociation(input, options, sink, workers = workers, kernel = kernel)
        assertEquals(sink.all.indices.toList(), sink.all.map { it.sequence })
        Run(sink.all.map { it.records }, summary)
    }

    private fun counts(s: FastAssociationSummary) =
        listOf(s.errorDf, s.minR2, s.minR2TwoDf, s.invariantMarkers, s.oneDfMarkers, s.constantTraits)

    /** Runs every route and returns the kernel the automatic one ran. */
    private suspend fun assertSameRoutes(
        input: FastAssociationData,
        options: FastAssociationOptions,
        workers: Int,
    ): FastKernel {
        val markers = input.data.genotypes.numberOfSites
        val case = "${input.traits.size} traits, $markers markers, $workers workers, $options"
        val runs = ROUTES.map { run(input, options, workers, it) }
        val automatic = runs.first()
        for ((route, forced) in ROUTES.zip(runs).drop(1)) {
            assertEquals(route, forced.summary.kernel, case)
            assertEquals(automatic.chunks, forced.chunks, "$case: $route")
            assertEquals(counts(automatic.summary), counts(forced.summary), "$case: $route")
        }
        return automatic.summary.kernel
    }

    /** Every worker's tiles pay for themselves with any traits up to here, and then with more as the workers grow. */
    @Test
    fun tilesNeedMoreTraitsForMoreWorkers() {
        fun fewest(encoding: MarkerEncoding, vararg workers: Int) =
            workers.map { fewestTiledTraits(it, encoding, oneWorker = 1) }
        assertEquals(listOf(1L, 1L, 1L, 2L, 3L, 11L, 41L), fewest(MarkerEncoding.additive, 1, 16, 20, 21, 32, 64, 128))
        assertEquals(listOf(1L, 1L, 2L, 6L, 21L), fewest(MarkerEncoding.additiveDominance, 1, 14, 15, 32, 64))
        // Where one worker needs more, as on wasmJs, that is the least, for two columns half as much.
        assertEquals(listOf(16L, 8L), ENCODINGS.map { fewestTiledTraits(workers = 1, it, oneWorker = 16) })
        assertEquals(41L, fewestTiledTraits(workers = 128, MarkerEncoding.additive, oneWorker = 16))
        // Products of Int.MAX_VALUE workers need a Long.
        assertTrue(fewestTiledTraits(Int.MAX_VALUE, MarkerEncoding.additiveDominance) > Int.MAX_VALUE)
        for (encoding in ENCODINGS) {
            for (workers in listOf(1, 16, 32, 64, 128)) {
                val fewest = fewestTiledTraits(workers, encoding).toInt()
                fun choose(traits: Int) = chooseFastKernel(
                    traits,
                    1_000,
                    workers,
                    encoding = encoding,
                    scratchBytes =
                    1L shl 40,
                )
                assertEquals(FastKernel.Tiled, choose(fewest), "$encoding, $workers workers")
                assertEquals(FastKernel.Tiled, choose(100_000), "$encoding, $workers workers")
                if (fewest > 1) assertEquals(FastKernel.Reference, choose(fewest - 1), "$encoding, $workers workers")
            }
        }
    }

    /** On each side of the crossover, under both marker models and thresholds that keep every, some, and no pair. */
    @Test
    fun theRoutesAgreeAtTheCrossover() = runTest(timeout = 10.minutes) {
        for (encoding in ENCODINGS) {
            for (workers in listOf(24, 96)) {
                val fewest = fewestTiledTraits(workers, encoding).toInt()
                assertTrue(fewest > 1)
                for (traits in listOf(fewest - 1, fewest, fewest + 1)) {
                    // FastDesign adds two traits with nothing to test, which the choice leaves out.
                    val input = FastDesign(seed = 287, markers = 90, traits = traits).input(JoinType.intersect)
                    for (maxP in listOf(1.0, 0.01, 0.0)) {
                        val kernel = assertSameRoutes(input, FastAssociationOptions(maxP, encoding), workers)
                        val expected = if (traits < fewest) FastKernel.Reference else FastKernel.Tiled
                        assertEquals(expected, kernel, "$encoding, $traits traits, $workers workers")
                    }
                }
            }
        }
    }

    /** The smallest scans there are: a marker or three, a trait, and one error degree of freedom. */
    @Test
    fun theRoutesAgreeOnTinyPanels() = runTest {
        for (encoding in ENCODINGS) {
            // With a mean and one covariate, one error df is left after the marker's one or two.
            val taxa = if (encoding == MarkerEncoding.additive) 4 else 5
            val calls = listOf("AA AC CC AA CC", "AC AA CC CC AA", "AA AA AA AA AA").map { it.split(" ").take(taxa) }
            for (markers in 1..3) {
                val input = panel(calls.take(markers), traits = 1)
                for (workers in listOf(1, 2, MANY)) {
                    assertSameRoutes(input, FastAssociationOptions(1.0, encoding), workers)
                }
            }
        }
    }

    /** The streamed report is the same bytes, and the table the same counts, whichever kernel a run is given. */
    @Test
    fun theRoutesStreamTheSameReport() = runTest(timeout = 5.minutes) {
        if (!systemFileSystemAvailable()) return@runTest
        val input = FastDesign(seed = 288, markers = 300, traits = 7).input(JoinType.union)
        for (encoding in ENCODINGS) {
            for (maxP in listOf(1.0, 0.01, 1e-300)) {
                for (workers in listOf(1, 3, MANY)) {
                    val options = FastAssociationOptions(maxP, encoding, chunkRecords = 100)
                    val reports = ROUTES.map { kernel ->
                        val name = Path(SystemTemporaryDirectory, "tassel-287-${Random.nextLong().toULong()}.txt")
                        val table = withContext(Dispatchers.Default) {
                            fastAssociationTable(
                                input,
                                options,
                                workers = workers,
                                files = FastAssociationFiles("$name"),
                                kernel = kernel,
                            )
                        }
                        val text = SystemFileSystem.source(name).buffered().use { it.readString() }
                        SystemFileSystem.delete(name)
                        Triple(text, table.summary, table.provenance)
                    }
                    assertTrue(reports.first().first.startsWith("Trait\tMarker\tChr\tPos\tdf\tr2\tp\n"))
                    assertEquals(1, reports.toSet().size, "$encoding, maxP $maxP, $workers workers")
                }
            }
        }
    }

    /** What stops a run says the same, whichever kernel it would have used, and before or after as much output. */
    @Test
    fun theRoutesFailWithTheSameMessage() = runTest(timeout = 5.minutes) {
        val panel = FastDesign(seed = 289, markers = 200, traits = 3).input(JoinType.intersect)
        val unreadable = panel.watched { if (it == 150) error("marker 150 cannot be read") }
        val constant = panel(listOf(List(5) { "AA" }), traits = 1, varies = false)
        val tooFew = panel(listOf(List(3) { "AA" }), traits = 1)
        val cases = listOf(
            unreadable to "marker 150 cannot be read",
            constant to "$FAST_ASSOCIATION has no trait to test: y0 has no variation left",
            tooFew to "$FAST_ASSOCIATION needs at least one error degree of freedom: 3 observations",
        )
        for ((input, message) in cases) {
            for (workers in listOf(1, MANY)) {
                val failures = ROUTES.map { kernel ->
                    val sink = Chunks()
                    val failure = assertFailsWith<RuntimeException>(message) {
                        withContext(Dispatchers.Default) {
                            fastAssociation(
                                input,
                                FastAssociationOptions(1.0),
                                sink,
                                workers = workers,
                                kernel = kernel,
                            )
                        }
                    }
                    failure.message to sink.all.flatMap { it.records }
                }
                assertTrue(failures.first().first.orEmpty().startsWith(message), "${failures.first().first}")
                assertEquals(1, failures.toSet().size, "$message, $workers workers")
            }
        }
    }

    /** One tile for each worker has to fit in the scratch memory given, or the scan does without tiles. */
    @Test
    fun tilesThatDoNotFitAreNotMade() {
        val additive = MarkerEncoding.additive
        val dominance = MarkerEncoding.additiveDominance
        assertEquals(256_000L, fastTileBytes(observations = 1_000, TILE_MARKERS, additive))
        assertEquals(512_000L, fastTileBytes(observations = 1_000, TILE_MARKERS, dominance))
        // More than an Int holds.
        assertEquals(12_800_000_000L, fastTileBytes(observations = 25_000_000, TILE_MARKERS, dominance))

        fun choose(encoding: MarkerEncoding, workers: Int, scratch: Long, tileMarkers: Int = TILE_MARKERS) =
            chooseFastKernel(2_000, observations = 1_000, workers, tileMarkers, encoding, scratch)
        assertEquals(FastKernel.Tiled, choose(additive, workers = 8, scratch = 8 * 256_000L))
        assertEquals(FastKernel.Reference, choose(additive, workers = 8, scratch = 8 * 256_000L - 1))
        assertEquals(FastKernel.Reference, choose(additive, workers = 9, scratch = 8 * 256_000L))
        assertEquals(FastKernel.Reference, choose(dominance, workers = 8, scratch = 8 * 256_000L))
        assertEquals(FastKernel.Tiled, choose(dominance, workers = 4, scratch = 8 * 256_000L))
        // A short scan's tiles are smaller.
        assertEquals(FastKernel.Tiled, choose(dominance, workers = 8, scratch = 8 * 256_000L, tileMarkers = 16))
    }

    /** What this target has is enough for an ordinary panel on every worker, and the same each time it is asked. */
    @Test
    fun anOrdinaryPanelFitsHere() {
        val workers = associationWorkerCount()
        assertEquals(associationScratchBytes(), associationScratchBytes())
        val dominance = MarkerEncoding.additiveDominance
        assertTrue(workers * fastTileBytes(observations = 300, TILE_MARKERS, dominance) <= associationScratchBytes())
        assertEquals(FastKernel.Tiled, chooseFastKernel(2_000, observations = 300, workers, encoding = dominance))
    }

    /** Taxa with [calls] at each marker, a covariate, and traits that are a function of the taxon, or all 1. */
    private fun panel(calls: List<List<String>>, traits: Int, varies: Boolean = true): FastAssociationData {
        val taxa = List(calls.first().size) { "t$it" }
        val positions = PositionList(List(calls.size) { Position(Chromosome.of(1), it + 1, "m$it") })
        val genotypes = InMemoryGenotypeTable.of(TaxaList.of(taxa), positions) { taxon, site ->
            Nucleotide.genotype(calls[site][taxon])
        }
        val attributes = List(traits) { t ->
            val y = FloatArray(taxa.size) { if (varies) ((it * 7 + t * 5) % 11 + it % (t + 2)).toFloat() else 1f }
            NumericAttribute("y$t", AttributeType.data, y)
        }
        val covariate =
            NumericAttribute("c", AttributeType.covariate, FloatArray(taxa.size) { (it * it % 5).toFloat() })
        val phenotype = PhenotypeTable(listOf(PhenotypeTable.taxa(taxa)) + attributes + covariate)
        return FastAssociationData.of(alignGenotypePhenotype(genotypes, phenotype))
    }
}
