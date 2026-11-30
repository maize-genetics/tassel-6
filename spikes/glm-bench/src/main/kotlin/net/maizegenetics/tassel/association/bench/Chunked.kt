package net.maizegenetics.tassel.association.bench

import kotlinx.coroutines.runBlocking
import kotlinx.io.Buffer
import kotlinx.io.writeString
import net.maizegenetics.tassel.genotype.GenotypeTable
import net.maizegenetics.tassel.io.HapMap
import net.maizegenetics.tassel.position.PositionList
import net.maizegenetics.tassel.taxa.TaxaList
import java.io.File

/**
 * Spike only: a HapMap file with more genotypes than one array can index, read with TASSEL 6's own reader.
 *
 * When the spike ran, `HapMap.read` held a table in one `ByteArray`, so it refused a file with more than
 * `Int.MAX_VALUE` genotypes (2,147 taxa at 1,000,000 sites); PR #224 has since lifted that cap. The 3,000 and
 * 5,000 x 1,000,000 panels are past it. To time the GLM kernel on them anyway, this reader:
 * - passes `HapMap.read` 65,536 sites at a time, so parsing and storage are the production code;
 * - serves the resulting tables as one [GenotypeTable], site `s` being site `s % 65536` of chunk `s / 65536`.
 *
 * The GLM kernel reads genotypes through `GenotypeTable.siteBlocks(taxa = ...)`, whose default implementation calls
 * [GenotypeTable.genotype] for every genotype, so it takes the same path as on an in-memory table, plus one array
 * lookup per genotype. The `size-chunked` rows of `kernel.tsv` include a run on the 1,000 x 1,000,000 panel, which the
 * production reader can hold, to show what that costs.
 */
internal class ChunkedGenotypeTable(
    override val taxa: TaxaList,
    override val positions: PositionList,
    private val chunks: Array<GenotypeTable>,
) : GenotypeTable {
    override fun genotype(taxon: Int, site: Int): Byte = chunks[site ushr SHIFT].genotype(taxon, site and MASK)

    override fun siteGenotypes(site: Int): ByteArray = chunks[site ushr SHIFT].siteGenotypes(site and MASK)

    companion object {
        const val SHIFT = 16
        const val MASK = (1 shl SHIFT) - 1
    }
}

/** Reads [file], a HapMap whose sites are already in position order, as a [ChunkedGenotypeTable]. */
internal fun readHapMapChunked(file: File): GenotypeTable {
    val chunks = ArrayList<GenotypeTable>()
    file.bufferedReader(bufferSize = 1 shl 20).use { reader ->
        var header = reader.readLine() ?: error("empty HapMap: $file")
        while (header.startsWith("##")) header = reader.readLine() ?: error("no header line: $file")
        var buffer = Buffer()
        var lines = 0
        fun flush() {
            val text = Buffer()
            text.writeString(header)
            text.writeByte('\n'.code.toByte())
            text.write(buffer, buffer.size)
            chunks += runBlocking { HapMap.read(text) }
            buffer = Buffer()
            lines = 0
        }
        while (true) {
            val line = reader.readLine() ?: break
            buffer.writeString(line)
            buffer.writeByte('\n'.code.toByte())
            if (++lines == 1 shl ChunkedGenotypeTable.SHIFT) flush()
        }
        if (lines > 0) flush()
    }
    require(chunks.isNotEmpty()) { "no sites: $file" }
    val taxa = chunks.first().taxa
    val names = taxa.map { it.name }
    for (chunk in chunks) require(chunk.taxa.map { it.name } == names) { "taxa differ between chunks of $file" }
    for (chunk in chunks.dropLast(1)) {
        require(chunk.numberOfSites == 1 shl ChunkedGenotypeTable.SHIFT) { "short chunk inside $file" }
    }
    // PositionList checks that the sites are in order across chunk boundaries too.
    val positions = PositionList(chunks.flatMap { it.positions })
    return ChunkedGenotypeTable(taxa, positions, chunks.toTypedArray())
}
