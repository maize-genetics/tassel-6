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
        assertEquals(minOf(workers, 7), profile.runLength, case)
        assertEquals(minOf(workers, 7), profile.maxBands, case)

        val sections = FastScanSection.entries.sumOf { profile.seconds(it) }
        assertEquals(profile.wallSeconds, sections, 1e-9, case)
        assertTrue(profile.seconds(FastScanPhase.Rotate) > 0.0 && profile.seconds(FastScanPhase.Test) >= 0.0, case)
        val parallel = profile.seconds(FastScanSection.Parallel)
        assertTrue(profile.longestBandSeconds <= parallel + 1e-9, case)
        for (worker in profile.workers) {
            assertEquals(FastScanPhase.entries.sumOf { worker.seconds(it) }, worker.busySeconds, 1e-9, case)
            assertTrue(worker.startSeconds >= 0.0 && worker.tailSeconds >= 0.0, case)
            // A band starts, runs, and waits within its run.
            val accounted = worker.startSeconds + worker.busySeconds + worker.tailSeconds
            assertTrue(accounted <= parallel + 1e-9, "$case: $accounted of $parallel")
            if (worker.bands == 0L) assertEquals(0.0, accounted, case)
        }
    }

    /** At many traits a run is one marker per worker, whatever the block size: the case tassel-6#282 set out to show. */
    @Test
    fun countsRunsBandsAndMarkersPerRun() = runTest {
        val input = synthetic(JoinType.intersect)
        val sites = input.data.genotypes.numberOfSites
        val profile = FastScanProfile()
        suspend fun scan(workers: Int, options: FastAssociationOptions) =
            withContext(profile) { fastAssociationTable(input, options, workers = workers) }

        scan(4, options(MarkerEncoding.additive, blockSize = sites, chunkRecords = 1))
        assertEquals(4, profile.runLength)
        assertEquals(((sites + 3) / 4).toLong(), profile.runs)
        assertEquals(4, profile.maxRunMarkers)
        assertEquals(if (sites % 4 == 0) 4 else sites % 4, profile.minRunMarkers)
        assertEquals(profile.runs, profile.workers[0].bands)
        assertTrue(profile.workers.all { it.markers == it.bands })

        // A second scan starts the profile over: one run holds the whole block.
        scan(2, options(MarkerEncoding.additive, blockSize = sites, chunkRecords = Int.MAX_VALUE))
        assertEquals(1L, profile.runs)
        assertEquals(sites, profile.maxRunMarkers)
        assertEquals(sites, profile.minRunMarkers)
        assertEquals(listOf(1L, 1L), profile.workers.map { it.bands })
        assertEquals(sites.toLong(), profile.workers.sumOf { it.markers })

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
