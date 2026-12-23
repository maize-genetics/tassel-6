package net.maizegenetics.tassel.association

import kotlinx.coroutines.runBlocking
import net.maizegenetics.tassel.stats.PValueCorrection
import java.io.File
import java.nio.file.Files
import java.util.concurrent.TimeUnit
import kotlin.test.Test
import kotlin.test.assertContains
import kotlin.test.assertEquals
import kotlin.test.assertTrue

/**
 * The report writers in a fixed heap (tassel-6#279). A child JVM with a heap of [HEAP] streams a synthetic GLM scan
 * ([SyntheticReportScan]: 4 traits, [MARKERS] markers, chunks of [CHUNK_MARKERS]) to TASSEL 5's reports and the modern
 * ones with BH, as a run does: 155 MiB of reports in 1.19 million rows, three times the heap, with every row of the
 * modern statistics spilled and filled in at the end, and the other traits' TASSEL 5 rows spilled by trait (114 MiB of
 * spill files).
 *
 * The heap holds one chunk of the scan, the writers' bounded buffers ([ReportBuffers]: 8,192 characters of text per open
 * file and 64 KiB for a replay), and what BH keeps until the end, which is most of it: 12 bytes a row for the streamed
 * adjustments, and 8 bytes per counted test and per main test for the corrections and lambda GC, about 9 MiB here and
 * up to twice that while their arrays grow. Measured on JDK 25: the child runs in 20 MB and runs out of memory in 16 MB,
 * so [HEAP] is more than twice what it needs.
 *
 * With a report writer beside the scan (tassel-6#280), the child runs the scan through an [AssociationCollector], which
 * hands the writer each chunk on the JVM's I/O pool, so the heap holds a second chunk, the one being written, in the
 * same [HEAP].
 */
class ReportWriterMemoryTest {
    @Test
    fun aReportSeveralTimesTheHeapIsWrittenInIt() = writeInAChild(overlapped = false)

    @Test
    fun aReportSeveralTimesTheHeapIsWrittenInItBesideTheScan() = writeInAChild(overlapped = true)

    private fun writeInAChild(overlapped: Boolean) {
        val directory = Files.createTempDirectory("tassel-279-memory").toFile()
        try {
            val java = File(System.getProperty("java.home"), "bin/java").path
            val process = ProcessBuilder(
                java,
                "-Xmx$HEAP",
                "-XX:+ExitOnOutOfMemoryError",
                "-cp",
                System.getProperty("java.class.path"),
                ReportWriterMemoryChild::class.java.name,
                directory.path,
                if (overlapped) "overlapped" else "synchronous",
            ).redirectErrorStream(true).start()
            val output = process.inputStream.bufferedReader().readText()
            check(process.waitFor(10, TimeUnit.MINUTES)) { "the child did not finish" }
            assertEquals(0, process.exitValue(), output)
            assertContains(output, "peak_open=5")

            val reports = directory.listFiles().orEmpty().sortedBy { it.name }
            assertEquals(listOf("alleles.tsv", "alleles.txt", "sites.tsv", "sites.txt"), reports.map { it.name })
            val bytes = reports.sumOf { it.length() }
            assertTrue(bytes > REPORT_MIB * 1024L * 1024L, "$bytes bytes")
            // A header line, and a row per (trait, marker) but the last trait's, which TASSEL 5 does not report.
            val statistics = File(directory, "sites.txt").useLines { lines -> lines.count().toLong() }
            assertEquals(1 + 3L * MARKERS, statistics)
            val last = File(directory, "sites.tsv").useLines { lines -> lines.last() }
            assertContains(last, "mårker_${MARKERS - 1}")
        } finally {
            directory.deleteRecursively()
        }
    }

    internal companion object {
        const val HEAP = "48m"
        const val MARKERS = 60_000
        const val CHUNK_MARKERS = 1_024
        const val REPORT_MIB = 150
    }
}

/** The child process of [ReportWriterMemoryTest]: `<directory> synchronous|overlapped`. */
internal object ReportWriterMemoryChild {
    @JvmStatic
    fun main(args: Array<String>) {
        val (directory, writing) = args
        val traits = listOf("t1", "tråit-2", "t3", "trait-ø")
        val scan = SyntheticReportScan(traits, ReportWriterMemoryTest.MARKERS, ReportWriterMemoryTest.CHUNK_MARKERS)
        val provenance = AnalysisProvenance("glm", version = "test", parameters = mapOf("report" to "both"))
        val profile = AssociationProfile()
        val writer = ReportWriter(checkNotNull(reportWriterDispatcher()), profile).takeIf { writing == "overlapped" }
        runBlocking {
            val stream = GlmReportStream.open(
                traits,
                GlmFiles(File(directory, "sites").path, File(directory, "alleles").path, AssociationReport.both),
                GlmLayout.Genotype,
                permutations = false,
                appendAddDom = false,
                provenance = provenance,
                correction = PValueCorrection.bh,
                profile = if (writer != null) writer.streamProfile else profile,
            )
            if (writer == null) {
                val collector = MultipleTestingSink(PValueCorrection.bh, stream)
                for (chunk in scan.chunks) collector.accept(chunk)
                stream.finish(provenance, collector.finish(traits))
            } else {
                val collector = AssociationCollector(
                    1.0,
                    MaxPRule.Glm,
                    traits,
                    stream,
                    PValueCorrection.bh,
                    profile = profile,
                    writer = writer,
                )
                collector.collect(
                    scan = { for (chunk in scan.chunks) collector.accept(chunk) },
                    finish = { finish(provenance) },
                )
            }
        }
        println(
            "rows=${profile.rows} bytes=${profile.reportIo.bytes} spill_bytes=${profile.spillIo.bytes} " +
                "opens=${profile.files.opens} peak_open=${profile.files.peak} text_chars=${profile.peakTextChars} " +
                "replay_bytes=${profile.peakReplayBytes}",
        )
    }
}
