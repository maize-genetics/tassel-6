package net.maizegenetics.tassel.genotype

import net.maizegenetics.tassel.position.PositionList
import net.maizegenetics.tassel.taxa.TaxaList

/**
 * A [GenotypeTable] held in memory as one byte per genotype, stored site by site (all taxa of site 0, then all taxa
 * of site 1, and so on).
 *
 * The bytes are split into segments of whole sites, each its own array, so a table is limited by the heap rather
 * than by the 2,147,483,647 bytes one array can hold: 5,000 taxa at 1,000,000 sites is 5 billion genotypes. Segment
 * `k` holds sites `k * 2^shift` up to `(k + 1) * 2^shift`, the last segment only as many as are left. Readers and
 * filters size segments at [DEFAULT_SEGMENT_BYTES], so a site block of the default size never straddles two of them
 * up to 65,536 taxa. Site blocks over all taxa are views of the segments, so reading them copies nothing.
 *
 * @see net.maizegenetics.dna.snp.genotypecall.ByteGenotypeCallTable
 * @see net.maizegenetics.util.SuperByteMatrix
 */
class InMemoryGenotypeTable internal constructor(
    override val taxa: TaxaList,
    override val positions: PositionList,
    private val segments: Array<ByteArray>,
    private val segmentShift: Int,
) : GenotypeTable {
    private val width = taxa.size
    private val siteMask = siteMask(segmentShift)

    init {
        require(segmentShift in 0..MAX_SEGMENT_SHIFT) {
            "segmentShift must be in 0..$MAX_SEGMENT_SHIFT: $segmentShift"
        }
        val expectedSegments = segmentCount(positions.size, segmentShift)
        require(segments.size == expectedSegments) {
            "Expected $expectedSegments segments for ${positions.size} sites, got ${segments.size}"
        }
        segments.forEachIndexed { index, segment ->
            val expected = sitesInSegment(index, positions.size, segmentShift).toLong() * width
            require(segment.size.toLong() == expected) {
                "Expected $expected genotypes in segment $index (${taxa.size} taxa), got ${segment.size}"
            }
        }
    }

    override fun genotype(taxon: Int, site: Int): Byte {
        checkTaxon(taxon)
        checkSite(site)
        return segments[site ushr segmentShift][(site and siteMask) * width + taxon]
    }

    override fun siteGenotypes(site: Int): ByteArray {
        checkSite(site)
        val start = (site and siteMask) * width
        return segments[site ushr segmentShift].copyOfRange(start, start + width)
    }

    override fun taxonGenotypes(taxon: Int): ByteArray {
        checkTaxon(taxon)
        val genotypes = ByteArray(numberOfSites)
        var site = 0
        for (segment in segments) {
            var index = taxon
            repeat(segment.size / width) {
                genotypes[site++] = segment[index]
                index += width
            }
        }
        return genotypes
    }

    override fun siteBlocks(blockSize: Int, taxa: IntArray?): Sequence<SiteBlock> {
        if (taxa != null) return super.siteBlocks(blockSize, taxa)
        require(blockSize > 0) { "blockSize must be positive: $blockSize" }
        return (0 until numberOfSites step blockSize).asSequence().map { start ->
            val end = if (numberOfSites - start > blockSize) start + blockSize else numberOfSites
            val sites = start until end
            val segment = start ushr segmentShift
            if ((end - 1) ushr segmentShift == segment) {
                ByteSiteBlock(sites, width, segments[segment], offset = (start and siteMask) * width)
            } else {
                SegmentedSiteBlock(sites, width, segments, segmentShift)
            }
        }
    }

    override fun siteStats(site: Int): AlleleStats {
        checkSite(site)
        val start = (site and siteMask) * width
        return AlleleStats.of(segments[site ushr segmentShift], start, start + width)
    }

    override fun toString(): String = "InMemoryGenotypeTable(${taxa.size} taxa, ${positions.size} sites)"

    private fun checkSite(site: Int) {
        if (site < 0 || site >= numberOfSites) throw IndexOutOfBoundsException("Site $site of $numberOfSites")
    }

    private fun checkTaxon(taxon: Int) {
        if (taxon < 0 || taxon >= numberOfTaxa) throw IndexOutOfBoundsException("Taxon $taxon of $numberOfTaxa")
    }

    companion object {
        /**
         * Largest segment, in bytes, unless one site is wider. 256 MiB holds a power-of-two number of sites that is
         * a multiple of [GenotypeTable.DEFAULT_SITE_BLOCK_SIZE] up to 65,536 taxa, and stays well under the largest
         * array the JVM and Wasm targets allocate.
         */
        internal const val DEFAULT_SEGMENT_BYTES: Int = 1 shl 28

        /**
         * A table over a copy of [genotypes], stored site by site: the genotype of taxon `t` at site `s` is at
         * `s * taxa.size + t`.
         */
        fun of(taxa: TaxaList, positions: PositionList, genotypes: ByteArray): InMemoryGenotypeTable =
            wrap(taxa, positions, genotypes.copyOf())

        /** A table whose genotype of taxon `t` at site `s` is `genotype(t, s)`. */
        fun of(
            taxa: TaxaList,
            positions: PositionList,
            genotype: (taxon: Int, site: Int) -> Byte,
        ): InMemoryGenotypeTable {
            val builder = SiteGenotypesBuilder(taxa.size, expectedSites = positions.size)
            val calls = ByteArray(taxa.size)
            for (site in positions.indices) {
                for (taxon in taxa.indices) calls[taxon] = genotype(taxon, site)
                builder.addSite(calls)
            }
            return builder.build(taxa, positions)
        }

        /**
         * A table that keeps [genotypes] without copying, as its one segment, for code in this module that built the
         * array. One array holds at most [Int.MAX_VALUE] genotypes; [SiteGenotypesBuilder] has no such limit.
         */
        internal fun wrap(taxa: TaxaList, positions: PositionList, genotypes: ByteArray): InMemoryGenotypeTable {
            val expected = taxa.size.toLong() * positions.size
            require(genotypes.size.toLong() == expected) {
                "Expected $expected genotypes (${taxa.size} taxa x ${positions.size} sites), got ${genotypes.size}"
            }
            val segments = if (positions.isEmpty()) emptyArray() else arrayOf(genotypes)
            return InMemoryGenotypeTable(taxa, positions, segments, MAX_SEGMENT_SHIFT)
        }
    }
}

/**
 * Collects the genotypes of an [InMemoryGenotypeTable] one site at a time, for readers and filters that may not know
 * the number of sites in advance.
 *
 * A segment holds the largest power-of-two number of sites that fits in [segmentBytes], or one site if a site is
 * wider. Segments start at [expectedSites] (or one site) and double as sites arrive, up to their full size, so a
 * small file allocates little and a large one copies each byte about once more; [build] trims the last segment.
 */
internal class SiteGenotypesBuilder(
    /** Genotypes per site. */
    val numberOfTaxa: Int,
    /** Largest segment, in bytes; tests pass a few bytes to spread a small table over many segments. */
    segmentBytes: Int = InMemoryGenotypeTable.DEFAULT_SEGMENT_BYTES,
    /** Sites to allocate room for up front, when the caller knows. */
    private val expectedSites: Int = 0,
) {
    private val shift = segmentShift(numberOfTaxa, segmentBytes)
    private val mask = siteMask(shift)

    /** Bytes in a full segment; at most [segmentBytes], or one site if that is more. */
    private val segmentCapacity = (1 shl shift) * numberOfTaxa
    private val segments = ArrayList<ByteArray>()

    init {
        require(numberOfTaxa >= 0) { "numberOfTaxa must not be negative: $numberOfTaxa" }
        require(expectedSites >= 0) { "expectedSites must not be negative: $expectedSites" }
    }

    /** Sites added so far. */
    var numberOfSites: Int = 0
        private set

    /** Adds a site: the [numberOfTaxa] genotypes of [genotypes] starting at [offset]. */
    fun addSite(genotypes: ByteArray, offset: Int = 0) {
        val at = reserveSite()
        genotypes.copyInto(segments[segments.size - 1], at, offset, offset + numberOfTaxa)
    }

    /** Adds [site] of [block], whose block taxa become this table's taxa. */
    fun addSite(block: SiteBlock, site: Int) {
        val at = reserveSite()
        block.copySiteGenotypes(site, segments[segments.size - 1], at)
    }

    /**
     * The table of the sites added, in the order added, or in [order] if it is not null: site `i` of the table is
     * added site `order[i]`. Reordering frees each source segment once its last site is copied, so a file sorted
     * chromosome by chromosome needs little more than one copy of the genotypes. The builder is empty afterward.
     */
    fun build(taxa: TaxaList, positions: PositionList, order: List<Int>? = null): InMemoryGenotypeTable {
        require(taxa.size == numberOfTaxa) { "Expected $numberOfTaxa taxa, got ${taxa.size}" }
        require(positions.size == numberOfSites) { "Expected $numberOfSites positions, got ${positions.size}" }
        if (segments.isNotEmpty()) {
            val last = segments.size - 1
            val size = sitesInSegment(last, numberOfSites, shift) * numberOfTaxa
            if (segments[last].size != size) segments[last] = segments[last].copyOf(size)
        }
        val added = segments.toTypedArray()
        segments.clear()
        val stored = if (order == null) added else reorder(added, order)
        numberOfSites = 0
        return InMemoryGenotypeTable(taxa, positions, stored, shift)
    }

    private fun reorder(added: Array<ByteArray>, order: List<Int>): Array<ByteArray> {
        require(order.size == numberOfSites) { "Expected an order of $numberOfSites sites, got ${order.size}" }
        val source: Array<ByteArray?> = arrayOfNulls<ByteArray>(added.size).also { added.copyInto(it) }
        added.fill(EMPTY)
        val uncopied = IntArray(source.size) { sitesInSegment(it, numberOfSites, shift) }
        val copied = BooleanArray(numberOfSites)
        val target = arrayOfNulls<ByteArray>(source.size)
        order.forEachIndexed { site, from ->
            require(from in 0 until numberOfSites) { "The order names site $from of $numberOfSites" }
            require(!copied[from]) { "The order names site $from twice" }
            copied[from] = true
            val segment = site ushr shift
            val local = site and mask
            if (local == 0) target[segment] = ByteArray(sitesInSegment(segment, numberOfSites, shift) * numberOfTaxa)
            val fromSegment = from ushr shift
            val start = (from and mask) * numberOfTaxa
            source[fromSegment]!!.copyInto(target[segment]!!, local * numberOfTaxa, start, start + numberOfTaxa)
            if (--uncopied[fromSegment] == 0) source[fromSegment] = null
        }
        return Array(target.size) { target[it]!! }
    }

    /** Makes room for one more site and returns where it starts in the last segment. */
    private fun reserveSite(): Int {
        require(numberOfSites < Int.MAX_VALUE) { "A genotype table holds at most ${Int.MAX_VALUE} sites" }
        val segment = numberOfSites ushr shift
        val local = numberOfSites and mask
        if (segment == segments.size) {
            val reserved = (expectedSites.toLong() - (segment.toLong() shl shift)).coerceIn(0L, 1L shl shift)
            segments.add(ByteArray(reserved.toInt() * numberOfTaxa))
        }
        val needed = (local + 1) * numberOfTaxa
        val current = segments[segment]
        if (needed > current.size) {
            val grown = if (current.size >= segmentCapacity / 2) segmentCapacity else maxOf(needed, current.size * 2)
            segments[segment] = current.copyOf(grown)
        }
        numberOfSites++
        return local * numberOfTaxa
    }

    private companion object {
        val EMPTY = ByteArray(0)
    }
}

/**
 * A [SiteBlock] whose sites straddle two or more segments of an [InMemoryGenotypeTable]. Like [ByteSiteBlock], it is
 * a view and copies nothing.
 */
private class SegmentedSiteBlock(
    override val sites: IntRange,
    override val numberOfTaxa: Int,
    private val segments: Array<ByteArray>,
    private val shift: Int,
) : SiteBlock {
    private val mask = siteMask(shift)

    override fun genotype(taxon: Int, site: Int): Byte {
        val segment = segment(site)
        if (taxon < 0 || taxon >= numberOfTaxa) throw IndexOutOfBoundsException("Taxon $taxon of $numberOfTaxa")
        return segments[segment][(site and mask) * numberOfTaxa + taxon]
    }

    override fun copySiteGenotypes(site: Int, destination: ByteArray, destinationOffset: Int) {
        val segment = segment(site)
        val start = (site and mask) * numberOfTaxa
        segments[segment].copyInto(destination, destinationOffset, start, start + numberOfTaxa)
    }

    override fun siteStats(site: Int): AlleleStats {
        val segment = segment(site)
        val start = (site and mask) * numberOfTaxa
        return AlleleStats.of(segments[segment], start, start + numberOfTaxa)
    }

    private fun segment(site: Int): Int {
        if (site !in sites) throw IndexOutOfBoundsException("Site $site is not in block $sites")
        return site ushr shift
    }
}

/** A shift that puts every site in one segment: [InMemoryGenotypeTable.wrap] keeps a single array. */
private const val MAX_SEGMENT_SHIFT = 31

/**
 * The shift for segments of [numberOfTaxa]-genotype sites holding at most [segmentBytes]: the largest power of two
 * sites that fits, or one site if a site is wider.
 */
internal fun segmentShift(numberOfTaxa: Int, segmentBytes: Int): Int {
    require(segmentBytes > 0) { "segmentBytes must be positive: $segmentBytes" }
    val sites = if (numberOfTaxa == 0) segmentBytes else segmentBytes / numberOfTaxa
    return if (sites <= 1) 0 else Int.SIZE_BITS - 1 - sites.countLeadingZeroBits()
}

/** The bits of a site index that place it inside its segment. A shift of 31 keeps every non-negative index. */
private fun siteMask(shift: Int): Int = ((1L shl shift) - 1).toInt()

private fun segmentCount(numberOfSites: Int, shift: Int): Int =
    if (numberOfSites == 0) 0 else ((numberOfSites - 1) ushr shift) + 1

private fun sitesInSegment(segment: Int, numberOfSites: Int, shift: Int): Int =
    minOf(1L shl shift, numberOfSites - (segment.toLong() shl shift)).toInt()
