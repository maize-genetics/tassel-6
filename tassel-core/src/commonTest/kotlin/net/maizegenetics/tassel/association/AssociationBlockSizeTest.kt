package net.maizegenetics.tassel.association

import kotlin.test.Test
import kotlin.test.assertEquals

/** The single-threaded block size (tassel-6#242): about [WASM_BLOCK_CELLS] fitted values per site block. */
class AssociationBlockSizeTest {
    @Test
    fun aBlockHoldsAboutTheSameWorkWhateverTheShape() {
        // 48 taxa and two traits, the browser benchmark: 682 markers of 96 values.
        assertEquals(682, singleThreadBlockSize(96))
        // The tutorial's 281 taxa and three traits.
        assertEquals(77, singleThreadBlockSize(843))
    }

    @Test
    fun theBlockStaysBetweenOneMarkerAndTheDefault() {
        assertEquals(MarkerSource.DEFAULT_MARKER_BLOCK_SIZE, singleThreadBlockSize(1))
        assertEquals(MarkerSource.DEFAULT_MARKER_BLOCK_SIZE, singleThreadBlockSize(0))
        assertEquals(1, singleThreadBlockSize(WASM_BLOCK_CELLS))
        assertEquals(1, singleThreadBlockSize(10 * WASM_BLOCK_CELLS))
    }
}
