package net.maizegenetics.tassel.association

import kotlinx.coroutines.test.runTest
import net.maizegenetics.tassel.join.JoinType
import kotlin.test.Test
import kotlin.test.assertEquals
import kotlin.time.Duration.Companion.minutes

/**
 * [FastKernel.Tiled] gives [FastKernel.Reference]'s records bit for bit (tassel-6#284), a stronger promise than the
 * tolerances [FastAssociationParityTest] holds every kernel to. It is why the tiled scan has no borderline pairs to
 * recheck: a last-bit difference anywhere in `r2` fails here, whether or not a threshold is near.
 */
class FastTiledKernelTest {
    private suspend fun assertSameBits(input: FastAssociationData, options: FastAssociationOptions, workers: Int) {
        val case = "${input.traits.size} traits, ${input.data.genotypes.numberOfSites} markers, $options, $workers"
        val reference = fastScan(input, options, FastKernel.Reference, workers)
        val tiled = fastScan(input, options, FastKernel.Tiled, workers)
        // Records are data classes, whose equality compares doubles by their bits, NaN included.
        assertEquals(reference.records, tiled.records, case)
        assertEquals(reference.summary.invariantMarkers, tiled.summary.invariantMarkers, case)
        assertEquals(reference.summary.constantTraits, tiled.summary.constantTraits, case)
    }

    /** Every number of traits left over from passes of four, with an odd marker left over from pairs. */
    @Test
    fun everyPassWidthHasTheReferencesBits() = runTest(timeout = 5.minutes) {
        for (traits in 1..9) {
            val input = FastDesign(seed = 100 + traits, traits = traits).input(JoinType.union)
            assertEquals(traits, fastScan(input, FastAssociationOptions(1.0)).records.map { it.trait }.toSet().size)
            for (maxP in listOf(1.0, 0.05)) assertSameBits(input, FastAssociationOptions(maxP), workers = 1)
        }
    }

    /** Tiles that are full, one marker short or over, single markers, and tiles with no marker left to test. */
    @Test
    fun everyTileSizeHasTheReferencesBits() = runTest(timeout = 5.minutes) {
        for (markers in listOf(1, 2, TILE_MARKERS - 1, TILE_MARKERS, TILE_MARKERS + 1, 2 * TILE_MARKERS + 5)) {
            val input = FastDesign(seed = 200 + markers, markers = markers, traits = 6).input(JoinType.intersect)
            assertSameBits(input, FastAssociationOptions(1.0), workers = 1)
            assertSameBits(input, FastAssociationOptions(1.0), workers = 3)
        }
        val input = FastDesign(seed = 300, traits = 6).input(JoinType.intersect)
        for (tile in 1..9) {
            // A run, and so a tile, of this many markers. FastDesign has five untestable markers in a row, so some of the
            // smaller tiles have none left to test.
            val options = FastAssociationOptions(1.0, chunkRecords = tile * input.traits.size)
            assertSameBits(input, options, workers = 1)
        }
    }
}
