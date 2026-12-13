package net.maizegenetics.tassel.association

import kotlin.test.Test
import kotlin.test.assertEquals

/** The single-threaded block size (tassel-6#242): about [WASM_BLOCK_WORK] of `glm`'s work per site block. */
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
    fun theBlockStaysBetweenOneMarkerAndTheDefault() {
        assertEquals(MarkerSource.DEFAULT_MARKER_BLOCK_SIZE, singleThreadBlockSize(1))
        assertEquals(MarkerSource.DEFAULT_MARKER_BLOCK_SIZE, singleThreadBlockSize(0))
        assertEquals(1, singleThreadBlockSize(WASM_BLOCK_WORK))
        assertEquals(1, singleThreadBlockSize(10 * WASM_BLOCK_WORK))
    }
}
