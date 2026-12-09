package net.maizegenetics.tassel.association

import kotlinx.coroutines.Dispatchers
import kotlinx.coroutines.runBlocking
import net.maizegenetics.tassel.dataset.DataSet
import net.maizegenetics.tassel.genotype.GenotypeTable
import net.maizegenetics.tassel.position.Chromosome
import net.maizegenetics.tassel.position.Position
import net.maizegenetics.tassel.position.PositionList
import net.maizegenetics.tassel.taxa.TaxaList
import java.io.File
import java.nio.file.Files
import java.util.concurrent.TimeUnit
import kotlin.test.Test
import kotlin.test.assertContains
import kotlin.test.assertEquals
import kotlin.test.assertNotEquals
import kotlin.test.assertTrue

/**
 * Peak memory of a streamed scan (tassel-6#209). A child JVM with a fixed heap of [HEAP] runs `glm` on [TAXA] taxa,
 * [MARKERS] markers, and 3 traits with `saveToFile`, and finishes; the same run kept in memory, whose table holds
 * 846,000 records and 909,000 effects, runs out of that heap. The genotypes are [PATTERN] stored sites repeated, so the
 * input costs almost nothing and the heap is the scan's and the results'.
 *
 * Measured on JDK 25: the streamed run needs 48 to 64 MB at 50,000 and at 100,000 markers alike, and the run kept in
 * memory 128 to 192 MB at 50,000 and 256 to 320 MB at 100,000, so [HEAP] is twice the one and half the other.
 */
class StreamingMemoryTest {
    private class Child(val exitCode: Int, val output: String)

    private fun child(mode: String, directory: File): Child {
        val java = File(System.getProperty("java.home"), "bin/java").path
        val process = ProcessBuilder(
            java,
            "-Xmx$HEAP",
            "-XX:+ExitOnOutOfMemoryError",
            "-cp",
            System.getProperty("java.class.path"),
            StreamingMemoryChild::class.java.name,
            mode,
            directory.path,
            MARKERS.toString(),
        ).redirectErrorStream(true).start()
        val output = process.inputStream.bufferedReader().readText()
        check(process.waitFor(10, TimeUnit.MINUTES)) { "the $mode child did not finish" }
        return Child(process.exitValue(), output)
    }

    @Test
    fun aStreamedScanRunsInAFixedHeapThatCannotHoldTheTable() {
        val directory = Files.createTempDirectory("tassel-209-memory").toFile()
        try {
            val streamed = child("stream", directory)
            assertEquals(0, streamed.exitCode, streamed.output)
            assertContains(streamed.output, "records=0 effects=0")
            // A header and one row per (trait, marker), and the effects beside them.
            val statistics = File(directory, "sites.txt")
            assertEquals(1 + 3L * MARKERS, statistics.useLines { lines -> lines.count().toLong() })
            assertTrue(File(directory, "alleles.txt").length() > statistics.length() / 4)

            val memory = child("memory", directory)
            assertNotEquals(0, memory.exitCode, memory.output)
            assertContains(memory.output, "OutOfMemoryError")
        } finally {
            directory.deleteRecursively()
        }
    }

    internal companion object {
        const val HEAP = "128m"
        const val TAXA = 300
        const val MARKERS = 100_000
        const val PATTERN = 200
    }
}

/** The child process of [StreamingMemoryTest]: `stream <directory> <markers>` or `memory <directory> <markers>`. */
internal object StreamingMemoryChild {
    @JvmStatic
    fun main(args: Array<String>) {
        val (mode, directory, markers) = args
        val files = when (mode) {
            "stream" -> GlmFiles(File(directory, "sites").path, File(directory, "alleles").path)
            "memory" -> null
            else -> error("mode: $mode")
        }
        val table = runBlocking(Dispatchers.Default) {
            val design =
                randomGlmDesign(seed = 209, taxa = StreamingMemoryTest.TAXA, markers = StreamingMemoryTest.PATTERN)
            val genotypes = RepeatedSites(design.genotypes().single(), markers.toInt())
            val data = AssociationData.of(DataSet.of(genotypes, design.phenotypes().single()))
            glmTable(data, GenotypeMarkerSource.of(data.data), files = files)
        }
        println("records=${table.size} effects=${table.effectCount} tested=${table.summary.records}")
    }
}

/** [base]'s sites repeated until there are [sites], on one chromosome; only [base] is stored. */
private class RepeatedSites(private val base: GenotypeTable, sites: Int) : GenotypeTable {
    override val taxa: TaxaList = base.taxa
    override val positions = PositionList((0 until sites).map { Position(Chromosome.of(1), it + 1) })

    override fun genotype(taxon: Int, site: Int): Byte = base.genotype(taxon, site % base.numberOfSites)
}
