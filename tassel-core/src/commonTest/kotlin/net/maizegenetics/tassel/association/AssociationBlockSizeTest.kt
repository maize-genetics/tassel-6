package net.maizegenetics.tassel.association

import kotlin.test.Test
import kotlin.test.assertEquals

/** The single-threaded block size (tassel-6#242, #269): about [WASM_BLOCK_WORK] of `glm`'s or `mlm`'s work a block. */
class AssociationBlockSizeTest {
    private fun sets(vararg sizes: Int) = sizes.map { IntArray(it) { index -> index } }

    @Test
    fun glmWorkIsMostlyPerGroupOfTraits() {
        // One trait of 48 taxa, then a second trait that shares its observations.
        assertEquals(920L + 48, glmWorkPerMarker(sets(48)))
        assertEquals(920L + 48 + 700 + 8, glmWorkPerMarker(sets(48, 48)))
        // Two traits whose observations differ are two groups.
        assertEquals(2 * 920L + 48 + 47, glmWorkPerMarker(sets(48, 47)))
    }

    @Test
    fun aBlockHoldsAboutTheSameWorkWhateverTheShape() {
        // 48 taxa and two traits, the browser benchmark: 596 markers, about 28 ms in Chromium.
        assertEquals(596, singleThreadBlockSize(glmWorkPerMarker(sets(48, 48))))
        // 281 taxa and three traits sharing their observations: 371 markers.
        assertEquals(371, singleThreadBlockSize(glmWorkPerMarker(sets(281, 281, 281))))
        // 5,000 taxa and one trait: 168 markers.
        assertEquals(168, singleThreadBlockSize(glmWorkPerMarker(sets(5000))))
    }

    @Test
    fun mlmWorkFollowsTheLargestTraitAndTheVarianceEstimation() {
        // One trait's markers make a block, so the trait with the most rows decides.
        assertEquals(1_100L + 25, mlmWorkPerMarker(sets(48, 40), VarianceEstimation.P3d))
        assertEquals(1_100L + 25 + 360 * 48, mlmWorkPerMarker(sets(48), VarianceEstimation.EachMarker))
        assertEquals(MLM_MARKER_WORK, mlmWorkPerMarker(emptyList(), VarianceEstimation.EachMarker))
    }

    @Test
    fun anMlmBlockHoldsAboutTheSameWorkWhateverTheRows() {
        // 48 taxa and two traits, the browser benchmark: 888 markers of each trait.
        assertEquals(888, singleThreadBlockSize(mlmWorkPerMarker(sets(48, 48), VarianceEstimation.P3d)))
        assertEquals(54, singleThreadBlockSize(mlmWorkPerMarker(sets(48, 48), VarianceEstimation.EachMarker)))
        // The rotation is n^2 a marker, so large traits get small blocks.
        assertEquals(81, singleThreadBlockSize(mlmWorkPerMarker(sets(1_000), VarianceEstimation.P3d)))
        assertEquals(21, singleThreadBlockSize(mlmWorkPerMarker(sets(2_000), VarianceEstimation.P3d)))
        assertEquals(2, singleThreadBlockSize(mlmWorkPerMarker(sets(1_000), VarianceEstimation.EachMarker)))
    }

    @Test
    fun theBlockStaysBetweenOneMarkerAndTheDefault() {
        assertEquals(MarkerSource.DEFAULT_MARKER_BLOCK_SIZE, singleThreadBlockSize(1))
        assertEquals(MarkerSource.DEFAULT_MARKER_BLOCK_SIZE, singleThreadBlockSize(0))
        assertEquals(1, singleThreadBlockSize(WASM_BLOCK_WORK))
        assertEquals(1, singleThreadBlockSize(10 * WASM_BLOCK_WORK))
    }
}
