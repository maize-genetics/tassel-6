package net.maizegenetics.tassel.genotype

import net.maizegenetics.tassel.position.Chromosome
import net.maizegenetics.tassel.position.Position
import net.maizegenetics.tassel.position.PositionList
import net.maizegenetics.tassel.taxa.TaxaList
import net.maizegenetics.tassel.testing.assertSameGenotypes
import kotlin.random.Random
import kotlin.test.Test
import kotlin.test.assertContentEquals
import kotlin.test.assertEquals
import kotlin.test.assertFailsWith

/**
 * [InMemoryGenotypeTable] spread over many segments. A real table needs 2^31 genotypes before a reader starts a
 * second segment, so these tests pass a segment size of a few bytes and compare every access path against a table
 * held in one array.
 */
class SegmentedGenotypeTableTest {
    private val taxa = TaxaList.of("t0", "t1", "t2")

    private val positions = PositionList((1..SITES).map { Position(Chromosome.of(1 + it / 6), it * 100) })

    /** The reference: the same genotypes in one segment. */
    private val flat = InMemoryGenotypeTable.of(taxa, positions) { taxon, site -> call(taxon, site) }

    @Test
    fun segmentsHoldAPowerOfTwoSitesThatFits() {
        assertEquals(0, segmentShift(numberOfTaxa = 3, segmentBytes = 1), "a site wider than a segment")
        assertEquals(0, segmentShift(numberOfTaxa = 3, segmentBytes = 5))
        assertEquals(1, segmentShift(numberOfTaxa = 3, segmentBytes = 6))
        assertEquals(1, segmentShift(numberOfTaxa = 3, segmentBytes = 11), "three sites fit, two is the power")
        assertEquals(2, segmentShift(numberOfTaxa = 3, segmentBytes = 12))
        assertEquals(28, segmentShift(numberOfTaxa = 0, segmentBytes = InMemoryGenotypeTable.DEFAULT_SEGMENT_BYTES))
        // The benchmark panels: 3,000 taxa get 65,536 sites per 256 MiB segment, and 5,000 taxa 32,768.
        assertEquals(16, segmentShift(3_000, InMemoryGenotypeTable.DEFAULT_SEGMENT_BYTES))
        assertEquals(15, segmentShift(5_000, InMemoryGenotypeTable.DEFAULT_SEGMENT_BYTES))
        // Up to 65,536 taxa a segment is a whole number of default-size site blocks.
        val blockShift = GenotypeTable.DEFAULT_SITE_BLOCK_SIZE.countTrailingZeroBits()
        assertEquals(blockShift, segmentShift(65_536, InMemoryGenotypeTable.DEFAULT_SEGMENT_BYTES))
        assertEquals(blockShift - 1, segmentShift(65_537, InMemoryGenotypeTable.DEFAULT_SEGMENT_BYTES))
        assertFailsWith<IllegalArgumentException> { segmentShift(3, 0) }
    }

    @Test
    fun randomAccessMatchesOneSegment() {
        for (segmentBytes in SEGMENT_BYTES) {
            val table = segmented(segmentBytes)
            val label = "$segmentBytes-byte segments"
            assertSameGenotypes(flat, table, label)
            for (site in 0 until SITES) {
                assertStatsEqual(flat.siteStats(site), table.siteStats(site), "$label, site $site")
                for (taxon in 0 until 3) {
                    assertEquals(flat.genotype(taxon, site), table.genotype(taxon, site), "$label, $taxon x $site")
                }
            }
            for (taxon in 0 until 3) {
                assertContentEquals(flat.taxonGenotypes(taxon), table.taxonGenotypes(taxon), "$label, taxon $taxon")
                assertStatsEqual(flat.taxonStats(taxon), table.taxonStats(taxon), "$label, taxon $taxon")
            }
            assertFailsWith<IndexOutOfBoundsException> { table.genotype(0, SITES) }
            assertFailsWith<IndexOutOfBoundsException> { table.genotype(3, 0) }
            assertFailsWith<IndexOutOfBoundsException> { table.siteGenotypes(-1) }
            assertFailsWith<IndexOutOfBoundsException> { table.siteStats(SITES) }
            assertFailsWith<IndexOutOfBoundsException> { table.taxonGenotypes(3) }
        }
    }

    @Test
    fun siteBlocksMatchOneSegmentWhereverTheyStartAndEnd() {
        for (segmentBytes in SEGMENT_BYTES) {
            val table = segmented(segmentBytes)
            for (blockSize in (1..SITES + 1) + GenotypeTable.DEFAULT_SITE_BLOCK_SIZE) {
                val label = "$segmentBytes-byte segments, blocks of $blockSize"
                val blocks = table.siteBlocks(blockSize).toList()
                assertEquals((0 until SITES).toList(), blocks.flatMap { it.sites }, label)
                for (block in blocks) {
                    assertEquals(3, block.numberOfTaxa, label)
                    for (site in block.sites) assertBlockSite(block, site, label)
                }

                val subset = intArrayOf(2, 0)
                val expected = flat.siteBlocks(blockSize, subset).flatMap { block ->
                    block.sites.asSequence().map { block.siteGenotypes(it).toList() }
                }.toList()
                val actual = table.siteBlocks(blockSize, subset).flatMap { block ->
                    block.sites.asSequence().map { block.siteGenotypes(it).toList() }
                }.toList()
                assertEquals(expected, actual, "$label, taxa 2 and 0")
            }
        }
    }

    @Test
    fun aBlockAcrossSegmentsChecksItsIndices() {
        val table = segmented(segmentBytes = 6)
        val block = table.siteBlocks(blockSize = 3).drop(1).first()
        // Two sites per segment, so sites 3 to 5 span segments 1 and 2.
        assertEquals(3..5, block.sites)
        assertFailsWith<IndexOutOfBoundsException> { block.genotype(0, 2) }
        assertFailsWith<IndexOutOfBoundsException> { block.genotype(0, 6) }
        assertFailsWith<IndexOutOfBoundsException> { block.genotype(3, 4) }
        assertFailsWith<IndexOutOfBoundsException> { block.genotype(-1, 4) }
        assertFailsWith<IndexOutOfBoundsException> { block.siteGenotypes(6) }
        assertFailsWith<IndexOutOfBoundsException> { block.siteStats(2) }
    }

    @Test
    fun builderReordersSitesAcrossSegments() {
        for (segmentBytes in SEGMENT_BYTES) {
            // Added site i holds the genotypes of table site added[i], as a reader of an unsorted file sees them.
            val added = (0 until SITES).shuffled(Random(segmentBytes))
            val builder = SiteGenotypesBuilder(3, segmentBytes)
            for (site in added) builder.addSite(flat.siteGenotypes(site))
            val order = (0 until SITES).sortedBy { added[it] }
            assertSameGenotypes(flat, builder.build(taxa, positions, order), "$segmentBytes-byte segments")
            assertEquals(0, builder.numberOfSites, "the builder is empty after build")

            // Reversing the order the sites were added restores table order.
            val reversed = SiteGenotypesBuilder(3, segmentBytes)
            for (site in SITES - 1 downTo 0) reversed.addSite(flat.siteGenotypes(site))
            assertSameGenotypes(flat, reversed.build(taxa, positions, (SITES - 1 downTo 0).toList()), "$segmentBytes")
        }
    }

    @Test
    fun builderRejectsAnOrderThatIsNotAPermutation() {
        fun filled() = SiteGenotypesBuilder(3, segmentBytes = 6).apply {
            for (site in 0 until SITES) addSite(flat.siteGenotypes(site))
        }
        val repeated = listOf(0) + (0 until SITES - 1)
        assertFailsWith<IllegalArgumentException> { filled().build(taxa, positions, repeated) }
        assertFailsWith<IllegalArgumentException> { filled().build(taxa, positions, (1..SITES).toList()) }
        assertFailsWith<IllegalArgumentException> { filled().build(taxa, positions, (0 until SITES - 1).toList()) }
        assertFailsWith<IllegalArgumentException> { filled().build(TaxaList.of("t0"), positions) }
        assertFailsWith<IllegalArgumentException> { filled().build(taxa, PositionList(positions.drop(1))) }
    }

    @Test
    fun builderCopiesSitesOutOfBlocksAndPresizes() {
        val subsetTaxa = TaxaList.of("t2", "t1")
        for (expectedSites in listOf(0, 5, SITES, 2 * SITES)) {
            // Two taxa in 8-byte segments: four sites per segment.
            val builder = SiteGenotypesBuilder(2, segmentBytes = 8, expectedSites = expectedSites)
            for (block in flat.siteBlocks(blockSize = 3, taxa = intArrayOf(2, 1))) {
                for (site in block.sites) builder.addSite(block, site)
            }
            val table = builder.build(subsetTaxa, positions)
            val expected = InMemoryGenotypeTable.of(subsetTaxa, positions) { taxon, site ->
                flat.genotype(2 - taxon, site)
            }
            assertSameGenotypes(expected, table, "$expectedSites expected sites")
        }
    }

    @Test
    fun builderAddsASiteFromAnOffset() {
        val row = byteArrayOf(Genotype.RARE, flat.genotype(0, 0), flat.genotype(1, 0), flat.genotype(2, 0))
        val table = SiteGenotypesBuilder(3, segmentBytes = 1).apply { addSite(row, offset = 1) }
            .build(taxa, PositionList(positions.take(1)))
        assertContentEquals(flat.siteGenotypes(0), table.siteGenotypes(0))
    }

    @Test
    fun tablesWithNoTaxaOrNoSites() {
        val noTaxa = SiteGenotypesBuilder(0, segmentBytes = 2).apply { repeat(SITES) { addSite(ByteArray(0)) } }
            .build(TaxaList.of(), positions)
        assertEquals(SITES, noTaxa.numberOfSites)
        assertEquals(0, noTaxa.siteGenotypes(SITES - 1).size)
        assertEquals((0 until SITES).toList(), noTaxa.siteBlocks(blockSize = 3).toList().flatMap { it.sites })

        val noSites = SiteGenotypesBuilder(3, segmentBytes = 6).build(taxa, PositionList(emptyList()))
        assertEquals(0, noSites.numberOfSites)
        assertEquals(0, noSites.siteBlocks().count())
        assertEquals(0, noSites.taxonGenotypes(2).size)
    }

    @Test
    fun rejectsSegmentsThatDoNotMatchTheTable() {
        // 11 sites at two per segment is six segments, the last holding one site.
        fun segments(last: Int = 3) = Array(6) { ByteArray(if (it == 5) last else 6) }
        assertEquals(SITES, InMemoryGenotypeTable(taxa, positions, segments(), segmentShift = 1).numberOfSites)
        assertFailsWith<IllegalArgumentException> {
            InMemoryGenotypeTable(taxa, positions, segments().copyOfRange(0, 5), segmentShift = 1)
        }
        assertFailsWith<IllegalArgumentException> {
            InMemoryGenotypeTable(taxa, positions, segments(last = 6), segmentShift = 1)
        }
        assertFailsWith<IllegalArgumentException> {
            InMemoryGenotypeTable(taxa, positions, segments(), segmentShift = 32)
        }
    }

    private fun segmented(segmentBytes: Int): InMemoryGenotypeTable {
        val builder = SiteGenotypesBuilder(3, segmentBytes)
        for (site in 0 until SITES) builder.addSite(ByteArray(3) { call(it, site) })
        return builder.build(taxa, positions)
    }

    private fun assertBlockSite(block: SiteBlock, site: Int, label: String) {
        assertContentEquals(flat.siteGenotypes(site), block.siteGenotypes(site), "$label, site $site")
        val destination = ByteArray(5) { Genotype.RARE }
        block.copySiteGenotypes(site, destination, destinationOffset = 1)
        assertContentEquals(
            byteArrayOf(Genotype.RARE) + flat.siteGenotypes(site) + Genotype.RARE,
            destination,
            "$label, copy of site $site",
        )
        assertStatsEqual(flat.siteStats(site), block.siteStats(site), "$label, site $site")
        for (taxon in 0 until 3) assertEquals(flat.genotype(taxon, site), block.genotype(taxon, site), label)
    }

    private fun assertStatsEqual(expected: AlleleStats, actual: AlleleStats, label: String) {
        assertEquals(expected.alleles, actual.alleles, label)
        assertEquals(expected.alleleCounts, actual.alleleCounts, label)
        assertEquals(expected.numberOfGenotypes, actual.numberOfGenotypes, label)
        assertEquals(expected.unknownCount, actual.unknownCount, label)
        assertEquals(expected.heterozygousCount, actual.heterozygousCount, label)
    }

    private companion object {
        const val SITES = 11

        /** 1 and 5 bytes give one site per segment, 6 two, 12 four, and 24 eight, so the last one is partial. */
        val SEGMENT_BYTES = listOf(1, 5, 6, 12, 24)

        val CALLS = "ACGTRYN-+MKSW".map { Nucleotide.genotype(it) }

        fun call(taxon: Int, site: Int): Byte = CALLS[(taxon * 7 + site * 3 + site / 2) % CALLS.size]
    }
}
