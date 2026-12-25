package net.maizegenetics.tassel.association.validation

import kotlinx.coroutines.test.runTest
import net.maizegenetics.tassel.association.AssociationChunk
import net.maizegenetics.tassel.association.AssociationData
import net.maizegenetics.tassel.association.AssociationSink
import net.maizegenetics.tassel.association.AssociationTestKind
import net.maizegenetics.tassel.association.FastAssociationData
import net.maizegenetics.tassel.association.FastAssociationOptions
import net.maizegenetics.tassel.association.FastKernel
import net.maizegenetics.tassel.association.GenotypeMarkerSource
import net.maizegenetics.tassel.association.GlmKernel
import net.maizegenetics.tassel.association.GlmOptions
import net.maizegenetics.tassel.association.MlmOptions
import net.maizegenetics.tassel.association.MlmTuning
import net.maizegenetics.tassel.association.VarianceEstimation
import net.maizegenetics.tassel.association.fastAssociation
import net.maizegenetics.tassel.association.glm
import net.maizegenetics.tassel.association.glmReference
import net.maizegenetics.tassel.association.mlm
import net.maizegenetics.tassel.association.validation.Validation.glm
import net.maizegenetics.tassel.association.validation.Validation.mlm
import net.maizegenetics.tassel.distance.centeredIbs
import net.maizegenetics.tassel.genotype.GenotypeTable
import net.maizegenetics.tassel.genotype.SiteBlock
import net.maizegenetics.tassel.join.alignGenotypePhenotype
import net.maizegenetics.tassel.simulate.PhenotypeSimulation
import net.maizegenetics.tassel.simulate.simulateGenotypes
import net.maizegenetics.tassel.simulate.simulatePhenotypes
import net.maizegenetics.tassel.stats.mixed.MixedModelFixtures
import kotlin.math.max
import kotlin.test.Test
import kotlin.test.assertEquals
import kotlin.test.assertTrue

/**
 * Bounded memory with counting stubs (tassel-6#204): GLM, MLM, and `fast-association` (tassel-6#287) read genotypes only
 * by site block, never more than one block's worth at a time and never a whole taxon, and hand their sinks bounded chunks,
 * so neither the genotype matrix nor the result set is ever held by the kernels. A `maxP` run keeps only what passes.
 *
 * `StreamingMemoryTest` (jvmTest) measures the heap of a streamed run in a separate JVM; these stubs show the same
 * bound on every target.
 */
class BoundedMemoryValidationTest {
    private val taxa = 60
    private val sites = 97
    private val blockSize = 8

    /** A genotype table that counts what is read through it and fails on a whole-site or whole-taxon request. */
    private class Counting(private val inner: GenotypeTable) : GenotypeTable {
        var cells = 0L
        var blocks = 0
        var largestBlock = 0
        var largestBlockTaxa = 0
        var whole = 0
        override val taxa get() = inner.taxa
        override val positions get() = inner.positions

        override fun genotype(taxon: Int, site: Int): Byte {
            cells++
            return inner.genotype(taxon, site)
        }

        override fun siteGenotypes(site: Int): ByteArray {
            whole++
            return super.siteGenotypes(site)
        }

        override fun taxonGenotypes(taxon: Int): ByteArray {
            whole++
            return super.taxonGenotypes(taxon)
        }

        override fun siteBlocks(blockSize: Int, taxa: IntArray?): Sequence<SiteBlock> =
            super.siteBlocks(blockSize, taxa).map { block ->
                blocks++
                largestBlock = max(largestBlock, block.sites.count())
                largestBlockTaxa = max(largestBlockTaxa, block.numberOfTaxa)
                block
            }
    }

    /** A sink that keeps nothing but counts: chunks, records, and the largest chunk. */
    private class CountingSink : AssociationSink {
        var chunks = 0
        var records = 0L
        var largestChunk = 0
        var effects = 0L

        override suspend fun accept(chunk: AssociationChunk) {
            chunks++
            records += chunk.records.size
            effects += chunk.effects.size
            largestChunk = max(largestChunk, chunk.records.size + chunk.effects.size)
        }
    }

    private suspend fun inputs(): Pair<Counting, AssociationData> {
        val genotypes = simulateGenotypes(taxa, sites, missingRate = 0.05, seed = 301)
        val phenotype = simulatePhenotypes(
            genotypes,
            PhenotypeSimulation(traits = 3, heritability = 0.5, causalMarkers = 5),
            301,
        )
            .phenotype
        val counting = Counting(genotypes)
        val data = AssociationData.of(alignGenotypePhenotype(counting, phenotype))
        assertEquals(0L, counting.cells, "aligning reads no genotype")
        return counting to data
    }

    private fun assertBlockReads(table: Counting, scans: Int, what: String) {
        assertEquals(0, table.whole, "$what: no whole-site or whole-taxon vector is requested")
        assertTrue(table.largestBlock <= blockSize, "$what: a block of ${table.largestBlock} sites")
        assertTrue(table.largestBlockTaxa <= taxa, "$what: a block of ${table.largestBlockTaxa} taxa")
        // Each scan reads each genotype once, by block, however many traits share it.
        assertEquals(scans.toLong() * taxa * sites, table.cells, "$what: genotypes read")
        assertEquals(scans * ((sites + blockSize - 1) / blockSize), table.blocks, "$what: blocks read")
    }

    @Test
    fun glmReadsGenotypesBySiteBlockAndSendsOneBoundedChunkPerBlock() = runTest {
        for (kernel in GlmKernel.entries) {
            val (counting, data) = inputs()
            val sink = CountingSink()
            val options = GlmOptions(blockSize = blockSize)
            when (kernel) {
                GlmKernel.Fast -> glm(data, GenotypeMarkerSource.of(data.data), options, sink, workers = 3)
                GlmKernel.Reference -> glmReference(data, GenotypeMarkerSource.of(data.data), options, sink)
            }
            assertBlockReads(counting, scans = 1, "glm $kernel")
            // One chunk per site block, each with at most three tests and three effects per (trait, marker).
            assertEquals((sites + blockSize - 1) / blockSize, sink.chunks, "glm $kernel chunks")
            assertTrue(
                sink.largestChunk <= blockSize * data.traits.size * 6,
                "glm $kernel: chunk of ${sink.largestChunk}",
            )
            assertTrue(sink.records >= sites.toLong() * data.traits.size)
        }
    }

    /** Whichever kernel runs (tassel-6#287), with every pair reported. */
    @Test
    fun fastAssociationReadsGenotypesBySiteBlockAndSendsBoundedChunks() = runTest {
        for (kernel in listOf<FastKernel?>(null) + FastKernel.entries) {
            val (counting, data) = inputs()
            val sink = CountingSink()
            val options = FastAssociationOptions(maxP = 1.0, blockSize = blockSize, chunkRecords = 7)
            val summary =
                fastAssociation(FastAssociationData.of(data.data), options, sink, workers = 3, kernel = kernel)
            assertBlockReads(counting, scans = 1, "fast-association $kernel")
            // A chunk holds 7 records, or a marker's three for each of the three workers.
            assertTrue(sink.largestChunk <= 9, "fast-association $kernel: chunk of ${sink.largestChunk}")
            assertEquals((sites - summary.invariantMarkers) * 3L, sink.records, "fast-association $kernel")
        }
    }

    @Test
    fun mlmReadsGenotypesBySiteBlockAndSendsOneBoundedChunkPerTraitAndBlock() = runTest {
        for (method in listOf(VarianceEstimation.P3d, VarianceEstimation.EachMarker)) {
            val (counting, data) = inputs()
            // A kinship of other markers, so reading it costs no genotype reads of the counted table.
            val kinship = centeredIbs(simulateGenotypes(taxa, 200, seed = 302)).let {
                MixedModelFixtures.kinship(MixedModelFixtures.values(it), data.data.genotypes.taxa.names)
            }
            val sink = CountingSink()
            mlm(
                data,
                kinship,
                GenotypeMarkerSource.of(data.data),
                MlmOptions(varianceEstimation = method, blockSize = blockSize),
                sink,
                // Small batches: a site block is rotated a few columns at a time, within this budget of doubles.
                tuning = MlmTuning(patternCacheDoubles = 10_000L, rotationDoubles = 4L * taxa),
                workers = 3,
            )
            // MLM scans trait by trait, each trait on its own null model.
            val traits = data.traits.size
            assertBlockReads(counting, scans = traits, "mlm $method")
            val blocks = (sites + blockSize - 1) / blockSize
            // One chunk per (trait, block), plus each trait's null model in a chunk of its own.
            assertEquals(traits * (blocks + 1), sink.chunks, "mlm $method chunks")
            assertTrue(sink.largestChunk <= blockSize * 6, "mlm $method: chunk of ${sink.largestChunk}")
        }
    }

    @Test
    fun aMaxPRunKeepsOnlyTheRecordsThatPass() = runTest {
        val (_, data) = inputs()
        val all = glm(data)
        val kept = glm(data, GlmOptions(maxP = 0.01))
        val passing = all.records.filter { it.test == AssociationTestKind.Genotype && it.p <= 0.01 }.map {
            it.markerIndex to
                it.trait
        }.toSet()
        // TASSEL 5's GLM rule: a marker's records are kept together when its omnibus p passes.
        assertEquals(passing, kept.records.map { it.markerIndex to it.trait }.toSet())
        assertTrue(kept.size < all.size / 4, "kept ${kept.size} of ${all.size}")
        // The counts still cover every test.
        assertEquals(all.summary.tested, kept.summary.tested)
        assertEquals(all.summary.skipped, kept.summary.skipped)

        val kinship = centeredIbs(data.data.genotypes)
        val mlmAll = mlm(data, kinship)
        val mlmKept = mlm(data, kinship, MlmOptions(maxP = 0.01))
        // TASSEL 5's MLM rule drops a marker only when its omnibus p is above maxP, so markers with no p stay.
        val mlmPassing = mlmAll.records.groupBy { it.markerIndex to it.trait }
            .filterValues { !(it.first().p > 0.01) }.keys
        assertEquals(mlmPassing, mlmKept.records.map { it.markerIndex to it.trait }.toSet())
        assertEquals(mlmAll.summary.tested, mlmKept.summary.tested)
    }
}
