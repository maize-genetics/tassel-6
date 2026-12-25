package net.maizegenetics.tassel.association

import kotlinx.coroutines.Dispatchers
import kotlinx.coroutines.runBlocking
import kotlinx.coroutines.withContext
import net.maizegenetics.tassel.dataset.DataSet
import net.maizegenetics.tassel.genotype.GenotypeTable
import net.maizegenetics.tassel.genotype.Nucleotide
import net.maizegenetics.tassel.phenotype.AttributeType
import net.maizegenetics.tassel.phenotype.NumericAttribute
import net.maizegenetics.tassel.phenotype.PhenotypeTable
import net.maizegenetics.tassel.position.Chromosome
import net.maizegenetics.tassel.position.Position
import net.maizegenetics.tassel.position.PositionList
import net.maizegenetics.tassel.taxa.TaxaList
import java.io.File
import java.util.concurrent.TimeUnit
import kotlin.random.Random
import kotlin.test.Test
import kotlin.test.assertContains
import kotlin.test.assertEquals

/**
 * More tests than an `Int` counts, in a heap that could not hold a hundredth of them (tassel-6#287): a child JVM with
 * [HEAP] runs `fast-association` on 6 taxa, [MARKERS] markers, and [TRAITS] traits, 2.2 billion pairs, of which a sparse
 * `maxP` reports next to none. A byte a pair would be 16 times the heap.
 */
class FastAssociationMemoryTest {
    @Test
    fun billionsOfTestsRunInAFixedHeapAndAreCounted() {
        val java = File(System.getProperty("java.home"), "bin/java").path
        val process = ProcessBuilder(
            java,
            "-Xmx$HEAP",
            "-XX:+ExitOnOutOfMemoryError",
            "-cp",
            System.getProperty("java.class.path"),
            FastAssociationMemoryChild::class.java.name,
        ).redirectErrorStream(true).start()
        val output = process.inputStream.bufferedReader().readText()
        check(process.waitFor(10, TimeUnit.MINUTES)) { "the child did not finish" }
        assertEquals(0, process.exitValue(), output)
        assertContains(output, "kernel=Tiled tests=${MARKERS.toLong() * TRAITS} markers=$MARKERS")
    }

    internal companion object {
        const val HEAP = "128m"
        const val MARKERS = 110_000
        const val TRAITS = 20_000
    }
}

/** The child process of [FastAssociationMemoryTest]. */
internal object FastAssociationMemoryChild {
    /** The three ways to call a marker here: every marker varies, so every marker is tested. */
    private val calls = listOf("AA AC CC CC AA AC", "AC AA CC AA CC CC", "CC AA AA AC CC AA")
        .map { site -> site.split(" ").map { Nucleotide.genotype(it) } }

    private class Repeated(override val taxa: TaxaList, sites: Int) : GenotypeTable {
        override val positions = PositionList(List(sites) { Position(Chromosome.of(1), it + 1) })

        override fun genotype(taxon: Int, site: Int): Byte = calls[site % calls.size][taxon]
    }

    @JvmStatic
    fun main(args: Array<String>) {
        val random = Random(287)
        val names = List(6) { "t$it" }
        val traits = List(FastAssociationMemoryTest.TRAITS) { t ->
            NumericAttribute("y$t", AttributeType.data, FloatArray(names.size) { random.nextFloat() })
        }
        val phenotype = PhenotypeTable(listOf(PhenotypeTable.taxa(names)) + traits)
        val genotypes = Repeated(TaxaList.of(names), FastAssociationMemoryTest.MARKERS)
        val input = runBlocking { FastAssociationData.of(DataSet.of(genotypes, phenotype)) }
        val profile = FastScanProfile()
        val none = object : AssociationSink {
            override suspend fun accept(chunk: AssociationChunk) = Unit
        }
        val summary = runBlocking(Dispatchers.Default) {
            withContext(profile) { fastAssociation(input, FastAssociationOptions(maxP = 1e-12), none) }
        }
        val tests = profile.workers.sumOf { it.tests }
        println("kernel=${summary.kernel} tests=$tests markers=${profile.workers.sumOf { it.markers }}")
    }
}
