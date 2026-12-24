package net.maizegenetics.tassel.association

import net.maizegenetics.tassel.genotype.GenotypeTable
import net.maizegenetics.tassel.genotype.SiteBlock
import net.maizegenetics.tassel.join.GenotypePhenotype

/**
 * [inner] with [onRead] called for each marker a scan reads from a site block, on the worker that reads it: to count the
 * markers read, to fail or cancel at one of them, or to hold a worker up.
 */
internal class WatchedGenotypes(private val inner: GenotypeTable, private val onRead: (site: Int) -> Unit) :
    GenotypeTable by inner {
    override fun siteBlocks(blockSize: Int, taxa: IntArray?): Sequence<SiteBlock> =
        inner.siteBlocks(blockSize, taxa).map { block ->
            object : SiteBlock by block {
                override fun copySiteGenotypes(site: Int, destination: ByteArray, destinationOffset: Int) {
                    onRead(site)
                    block.copySiteGenotypes(site, destination, destinationOffset)
                }
            }
        }
}

/** This input with [onRead] called for each marker a scan reads. */
internal fun FastAssociationData.watched(onRead: (site: Int) -> Unit): FastAssociationData = FastAssociationData.of(
    GenotypePhenotype(WatchedGenotypes(data.genotypes, onRead), data.phenotype, data.genotypeRows()),
)
