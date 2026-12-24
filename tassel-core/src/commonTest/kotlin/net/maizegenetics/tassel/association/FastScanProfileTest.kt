package net.maizegenetics.tassel.association

import kotlinx.coroutines.test.runTest
import kotlinx.coroutines.withContext
import kotlinx.io.Buffer
import net.maizegenetics.tassel.io.HapMap
import net.maizegenetics.tassel.join.JoinType
import net.maizegenetics.tassel.join.alignGenotypePhenotype
import net.maizegenetics.tassel.phenotype.PhenotypeFiles
import net.maizegenetics.tassel.testing.TestData
import kotlin.test.Test
import kotlin.test.assertEquals
import kotlin.test.assertTrue

/**
 * The scan profile of `fast-association` (tassel-6#282): the same records, order, and provenance with it as without, and
 * counts and times that add up to what the scan did. The synthetic panel has missing calls, invariant markers, and, in
 * a union, observations with no genotype.
 */
class FastScanProfileTest {
    private fun buffer(path: String) = Buffer().also { it.write(TestData.readText(path).encodeToByteArray()) }

    private suspend fun synthetic(join: JoinType): FastAssociationData = FastAssociationData.of(
        alignGenotypePhenotype(
            HapMap.read(buffer("association/glm_synthetic.hmp.txt")),
            PhenotypeFiles.read(buffer("association/fast_synthetic_traits.txt")).table,
            join,
        ),
    )

    private fun options(encoding: MarkerEncoding, maxP: Double = 1.0, blockSize: Int = 7, chunkRecords: Int = 1) =
        FastAssociationOptions(maxP, encoding, blockSize = blockSize, chunkRecords = chunkRecords)

    @Test
    fun aProfiledScanGivesTheSameTable() = runTest {
        for (join in listOf(JoinType.intersect, JoinType.union)) {
            val input = synthetic(join)
            for (kernel in FastKernel.entries) {
                for (encoding in listOf(MarkerEncoding.additive, MarkerEncoding.additiveDominance)) {
                    for (maxP in listOf(1.0, 0.05, 0.0)) {
                        for (workers in listOf(1, 3, 16)) {
                            assertProfiled(input, options(encoding, maxP), workers, kernel, join)
                        }
                    }
                }
            }
        }
    }

    /** [kernel]'s scan of [input], a panel joined by [join], gives the same table with a profile as without. */
    private suspend fun assertProfiled(
        input: FastAssociationData,
        options: FastAssociationOptions,
        workers: Int,
        kernel: FastKernel,
        join: JoinType,
    ) {
        val case = "$join ${options.encoding} maxP ${options.maxP} workers $workers $kernel"
        val off = fastAssociationTable(input, options, workers = workers, kernel = kernel)
        val profile = FastScanProfile()
        val on = withContext(profile) { fastAssociationTable(input, options, workers = workers, kernel = kernel) }
        assertEquals(off.records.toList(), on.records.toList(), case)
        assertEquals(off.summary, on.summary, case)
        assertEquals(off.provenance.model, on.provenance.model, case)
        assertEquals(off.provenance.excludedMarkers, on.provenance.excludedMarkers, case)
        check(input, off, profile, workers, case)
    }

    /** What must hold of [profile] after a scan of [input] on [workers] workers that gave [table]. */
    private fun check(
        input: FastAssociationData,
        table: AssociationTable,
        profile: FastScanProfile,
        workers: Int,
        case: String,
    ) {
        val sites = input.data.genotypes.numberOfSites
        val invariant = table.provenance.excludedMarkers[SkipReason.NotEstimable.name] ?: 0
        assertEquals(workers, profile.workers.size, case)
        assertEquals(sites.toLong(), profile.workers.sumOf { it.markers }, case)
        assertEquals((sites - invariant).toLong() * profile.traits, profile.workers.sumOf { it.tests }, case)
        assertEquals(table.records.count().toLong(), profile.workers.sumOf { it.records }, case)
        assertEquals(7, profile.runLength, case)
        assertEquals(minOf(workers, 7), profile.maxBands, case)

        val sections = FastScanSection.entries.sumOf { profile.seconds(it) }
        assertEquals(profile.wallSeconds, sections, 1e-9, case)
        assertTrue(profile.seconds(FastScanPhase.Rotate) > 0.0 && profile.seconds(FastScanPhase.Test) >= 0.0, case)
        val parallel = profile.seconds(FastScanSection.Parallel) + profile.seconds(FastScanSection.Records)
        assertTrue(profile.longestBandSeconds <= parallel + 1e-9, case)
        for (worker in profile.workers) {
            assertEquals(FastScanPhase.entries.sumOf { worker.seconds(it) }, worker.busySeconds, 1e-9, case)
            assertTrue(worker.startSeconds >= 0.0 && worker.tailSeconds >= 0.0, case)
            // A band starts, runs, and waits within its run or chunk.
            val accounted = worker.startSeconds + worker.busySeconds + worker.tailSeconds
            assertTrue(accounted <= parallel + 1e-9, "$case: $accounted of $parallel")
            if (worker.bands == 0L) assertEquals(0.0, accounted, case)
        }
    }

    /** A run is tiles for every worker, whatever a chunk holds; only a chunk with enough records is shared out. */
    @Test
    fun countsRunsChunksAndHandOffs() = runTest {
        val sites = 300
        val input = FastDesign(seed = 6, markers = sites, traits = 4).input(JoinType.intersect)
        val testable =
            sites - fastScan(input, options(MarkerEncoding.additive, blockSize = sites)).summary.invariantMarkers
        val profile = FastScanProfile()
        suspend fun scan(workers: Int, options: FastAssociationOptions) =
            withContext(profile) { fastAssociationTable(input, options, workers = workers) }

        // Chunks of two markers at most: runs of 128, 128, and 44 markers are shared, and no chunk is.
        scan(2, options(MarkerEncoding.additive, blockSize = sites, chunkRecords = 1))
        assertEquals(128, profile.runLength)
        assertEquals(3L, profile.runs)
        assertEquals(128, profile.maxRunMarkers)
        assertEquals(44, profile.minRunMarkers)
        assertEquals(2, profile.maxBands)
        assertEquals(3L, profile.handOffs)
        assertTrue(profile.chunks in testable / 2L..testable / 2L + 3, "${profile.chunks} chunks of $testable markers")

        // A second scan starts the profile over: one run holds the whole block, and its workers make its one chunk.
        scan(2, options(MarkerEncoding.additive, blockSize = sites, chunkRecords = Int.MAX_VALUE))
        assertEquals(1L, profile.runs)
        assertEquals(1L, profile.chunks)
        assertEquals(1L, profile.handOffs)
        assertEquals(sites, profile.maxRunMarkers)
        assertEquals(sites, profile.minRunMarkers)
        assertEquals(listOf(1L, 1L), profile.workers.map { it.bands })
        assertEquals(sites.toLong(), profile.workers.sumOf { it.markers })
        assertEquals(testable * 4L, profile.workers.sumOf { it.records })

        // Chunks of 100 markers. The first block's runs are no longer than one: 100 and 50 markers. The second block has a run
        // of 128, which may not fit one, so its records are a second step for both workers, and a run of 22.
        val chunks = FastScanProfile()
        withContext(chunks) {
            val options = options(MarkerEncoding.additive, blockSize = sites / 2, chunkRecords = 400)
            fastAssociationTable(input, options, workers = 2)
        }
        assertEquals(4L, chunks.runs)
        assertEquals(128, chunks.maxRunMarkers)
        assertEquals(22, chunks.minRunMarkers)
        assertEquals(4L, chunks.chunks)
        assertEquals(5L, chunks.handOffs)
        assertEquals(testable * 4L, chunks.workers.sumOf { it.records })

        val measures = LinkedHashMap<Pair<String, String>, String>()
        profile.forEachMeasure { scope, measure, value -> measures[scope to measure] = value }
        assertEquals("2", measures["scan" to "workers"])
        assertEquals("$sites", measures["scan" to "markers"])
        assertEquals("$sites", measures["scan" to "run_length"])
        for (section in FastScanSection.entries) assertTrue(("scan" to "${section.label}_s") in measures)
        for (phase in FastScanPhase.entries) assertTrue(("worker.1" to "${phase.label}_s") in measures)
        assertTrue(("worker.2" to "markers") !in measures)
    }
}
