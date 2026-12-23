package net.maizegenetics.tassel.association

import kotlinx.coroutines.test.runTest
import kotlinx.io.buffered
import kotlinx.io.files.Path
import kotlinx.io.files.SystemFileSystem
import kotlinx.io.files.SystemTemporaryDirectory
import kotlinx.io.readByteArray
import net.maizegenetics.tassel.stats.PValueCorrection
import kotlin.random.Random
import kotlin.test.AfterTest
import kotlin.test.Test
import kotlin.test.assertEquals
import kotlin.test.assertFailsWith
import kotlin.test.assertTrue

/**
 * The streamed report writers' buffers (tassel-6#279). A synthetic scan ([SyntheticReportScan]) with several traits, a
 * trait whose legacy segments are empty, and names that are not ASCII, is streamed with the default buffers and with
 * buffers of a character or a byte, which drain after every row and replay a byte at a time, and odd sizes between.
 * Every size writes the in-memory writers' bytes, in TASSEL 5's trait order with the adjusted p-values filled in. What
 * the writers hold, and the files they keep open, stay the same however many rows a scan has.
 */
class AssociationReportBuffersTest {
    private val directory = Path(SystemTemporaryDirectory, "tassel-279-${Random.nextLong().toULong()}")

    @AfterTest
    fun deleteDirectory() {
        if (!SystemFileSystem.exists(directory)) return
        SystemFileSystem.list(directory).forEach { SystemFileSystem.delete(it) }
        SystemFileSystem.delete(directory)
    }

    private fun path(name: String) = Path(directory, name).toString()

    private fun bytes(name: String): ByteArray = SystemFileSystem.source(Path(path(name))).buffered().use {
        it.readByteArray()
    }

    private fun text(name: String): String = bytes(name).decodeToString()

    private fun left(): List<String> = SystemFileSystem.list(directory).map { it.name }.sorted()

    private val provenance = AnalysisProvenance("glm", version = "test", parameters = mapOf("report" to "both"))

    private val sizes = listOf(
        "default" to ReportBuffers(),
        "one" to ReportBuffers(textChars = 1, replayBytes = 1),
        "odd" to ReportBuffers(textChars = 37, replayBytes = 53),
    )

    /** Streams [scan] to GLM reports named [name], with BH collected before the stream as a run collects it. */
    private suspend fun streamGlm(
        scan: SyntheticReportScan,
        name: String,
        buffers: ReportBuffers,
        profile: AssociationProfile? = null,
        chunks: Sequence<AssociationChunk> = scan.chunks,
    ): MultipleTesting {
        val stream = GlmReportStream.open(
            scan.traits,
            GlmFiles(path("$name.sites"), path("$name.alleles"), AssociationReport.both),
            GlmLayout.Genotype,
            permutations = false,
            appendAddDom = false,
            provenance = provenance,
            correction = PValueCorrection.bh,
            profile = profile,
            buffers = buffers,
        )
        val collector = MultipleTestingSink(PValueCorrection.bh, stream)
        for (chunk in chunks) collector.accept(chunk)
        val testing = collector.finish(scan.traits)
        stream.finish(provenance, testing)
        return testing
    }

    /** The table a collector builds from [chunks]: the adjusted values filled in, and the lambda GC in the summary. */
    private fun memoryTable(
        chunks: List<AssociationChunk>,
        testing: MultipleTesting?,
        models: List<MixedModelSummary> = emptyList(),
    ) = AssociationTable.of(
        chunks.flatMap { it.records }.map { r ->
            val adjusted = testing?.takeIf { r.counted }?.log10Adjusted(r.trait, r.test, r.log10P)
            if (adjusted == null) r else r.copy(log10PAdjusted = adjusted)
        },
        chunks.flatMap { it.effects },
        provenance,
        AssociationSummary(inflation = testing?.inflation.orEmpty()),
        models,
    )

    @Test
    fun everyBufferSizeWritesTheInMemoryGlmReports() = runTest {
        val scan = SyntheticReportScan(TRAITS, markers = 120, chunkMarkers = 25)
        val runs = sizes.map { (name, buffers) -> name to streamGlm(scan, name, buffers) }
        val memory = memoryTable(scan.chunks.toList(), runs.first().second)
        val expected = mapOf(
            "sites.txt" to buildString { memory.writeGlmStatistics(this, form = NumberForm.Full) },
            "alleles.txt" to buildString { memory.writeGlmEffects(this, form = NumberForm.Full) },
            "sites.tsv" to buildString { memory.writeModernStatistics(this) },
            "alleles.tsv" to buildString { memory.writeModernEffects(this) },
        )
        // The scan is what this test needs: several traits' rows interleaved, adjusted values, and multi-byte names.
        assertTrue(expected.getValue("sites.tsv").contains("mårker_119"))
        assertTrue(expected.getValue("sites.txt").lines().drop(1).map { it.substringBefore('\t') }.distinct().size > 2)
        for ((name, _) in runs) {
            for ((file, bytes) in expected) assertEquals(bytes, text("$name.$file"), "$name.$file")
        }
        assertEquals(runs.flatMap { (name, _) -> expected.keys.map { "$name.$it" } }.sorted(), left())
    }

    @Test
    fun everyBufferSizeWritesTheSameMlmReports() = runTest {
        val scan = SyntheticReportScan(TRAITS, markers = 60, chunkMarkers = 16)
        val chunks = mlmChunks(scan)
        for ((name, buffers) in sizes) {
            val stream = MlmReportStream.open(
                MlmFiles(path(name), AssociationReport.both),
                compression = true,
                correction = PValueCorrection.bh,
                buffers = buffers,
            )
            val collector = MultipleTestingSink(PValueCorrection.bh, stream)
            for (chunk in chunks) collector.accept(chunk)
            stream.finish(provenance, collector.finish(scan.traits))
        }
        val files = left().filter { it.startsWith("default.") }.map { it.removePrefix("default.") }
        // Statistics, effects, compression, residuals of each fitted trait, and the two modern reports.
        assertEquals(3 + (TRAITS.size - 1) + 2, files.size, files.toString())
        for ((name, _) in sizes.drop(1)) {
            for (file in files) assertTrue(bytes("default.$file").contentEquals(bytes("$name.$file")), "$name.$file")
        }
        val statistics = text("default.mlm_statistics.txt")
        assertTrue(statistics.contains("t1\tNone\t") && !statistics.contains("trait-ø\tNone\t"), statistics.take(400))
    }

    @Test
    fun everyBufferSizeWritesTheInMemoryFastAssociationReport() = runTest {
        val chunks = SyntheticReportScan(TRAITS, markers = 50, chunkMarkers = 9).chunks
            .map { chunk ->
                AssociationChunk(
                    chunk.sequence,
                    chunk.records.filter {
                        it.test ==
                            AssociationTestKind.Genotype
                    },
                )
            }
            .toList()
        val expected = buildString { memoryTable(chunks, testing = null).writeFastAssociation(this, NumberForm.Full) }
        for ((name, buffers) in sizes) {
            val stream = FastAssociationReportStream.open(FastAssociationFiles(path(name)), buffers = buffers)
            for (chunk in chunks) stream.accept(chunk)
            stream.finish(provenance, testing = null)
            assertEquals(expected, text("$name.txt"), name)
        }
    }

    @Test
    fun aTraitWithNoRowsAndAChunkWithNoRowsSpillNothing() = runTest {
        val scan = SyntheticReportScan(TRAITS, markers = 40, chunkMarkers = 10)
        val stream = GlmReportStream.open(
            scan.traits,
            GlmFiles(path("sites"), path("alleles"), AssociationReport.both),
            GlmLayout.Genotype,
            permutations = false,
            appendAddDom = false,
            provenance = provenance,
            correction = PValueCorrection.bh,
        )
        val collector = MultipleTestingSink(PValueCorrection.bh, stream)
        val chunks = scan.chunks.toList()
        collector.accept(chunks[0])
        collector.accept(AssociationChunk(1, emptyList()))
        for (chunk in chunks.drop(
            1,
        )) {
            collector.accept(AssociationChunk(chunk.sequence + 1, chunk.records, chunk.effects))
        }
        // Each trait with rows has a spill file of its own but the first, whose rows go straight to the report; the
        // last trait has no TASSEL 5 rows and no effects, so it has none; the modern reports spill all their rows.
        val traits = 1 until TRAITS.lastIndex
        val spills = traits.flatMap { listOf(".sites.txt.$it.part", ".alleles.txt.$it.part") } + ".sites.tsv.0.part"
        assertEquals(spills.sorted(), left().filter { it.matches(SPILL) })
        val testing = collector.finish(scan.traits)
        stream.finish(provenance, testing)
        assertEquals(listOf("alleles.tsv", "alleles.txt", "sites.tsv", "sites.txt"), left())

        val memory = memoryTable(chunks, testing)
        assertEquals(buildString { memory.writeGlmStatistics(this, form = NumberForm.Full) }, text("sites.txt"))
        assertEquals(buildString { memory.writeModernStatistics(this) }, text("sites.tsv"))
    }

    @Test
    fun buffersAndOpenFilesDoNotGrowWithTheRows() = runTest {
        val buffers = ReportBuffers(textChars = 256, replayBytes = 512)
        fun longest(name: String, measure: (String) -> Int) =
            listOf("sites.txt", "sites.tsv", "alleles.txt", "alleles.tsv").maxOf { file ->
                text("$name.$file").lines().maxOf(measure)
            }
        suspend fun run(traits: List<String>, markers: Int): AssociationProfile {
            val profile = AssociationProfile()
            val name = "${traits.size}x$markers"
            val testing = streamGlm(SyntheticReportScan(traits, markers, chunkMarkers = 50), name, buffers, profile)
            // Text: a header, which goes in whole, or the buffer and the row that filled it, with its newline. The
            // replay: its window, or the rows it collected and the one that filled them.
            val header = modernStatisticsHeader(provenance, testing.inflation).length
            val rowChars = longest(name) { it.length } + 1
            val rowBytes = longest(name) { it.encodeToByteArray().size } + 1
            assertTrue(profile.peakTextChars <= maxOf(header, buffers.textChars + rowChars), name)
            assertTrue(profile.peakReplayBytes <= buffers.replayBytes + rowBytes, name)
            return profile
        }
        val small = run(TRAITS, markers = 100)
        val large = run(TRAITS, markers = 1_000)
        val wide = run(TRAITS + listOf("t5", "t6", "t7", "t8"), markers = 1_000)
        assertTrue(large.rows > 9 * small.rows)
        // Four reports' temporary files, and one spill file at a time, however many rows and traits.
        for (profile in listOf(small, large, wide)) {
            assertEquals(5, profile.files.peak)
            assertEquals(0, profile.files.open)
        }
        assertTrue(large.spillIo.bytes > 9 * small.spillIo.bytes)
    }

    @Test
    fun aSpilledRowWithoutItsEmptyCellsIsRefused() {
        val opened = OpenedFiles()
        val report = opened.open(path("r.tsv"), header = null)
        opened.create()
        report.write(0, "a\tb\tc\n")
        val late = object : LateCells {
            override val column = 1

            override fun fills(row: Int) = true

            override fun write(row: Int, out: Cells) = out.text("x")
        }
        val error = assertFailsWith<IllegalArgumentException> { opened.finish(header = { "h\n" }, late = { late }) }
        assertEquals("Not a row with empty adjusted cells: a\tb\tc", error.message)
        opened.discard()
    }

    @Test
    fun spilledRowsGetTheirCellsByteForByte() {
        val opened = OpenedFiles(buffers = ReportBuffers(textChars = 3, replayBytes = 4))
        val report = opened.open(path("r.tsv"), header = null)
        opened.create()
        // A long first cell that is not ASCII, a row that keeps its empty cells, and a last row without a newline.
        report.write(0, "ålpha-ålpha-ålpha\t\t\tz\nb\t\t\ty\n")
        report.write(0, "ç\t\t\tx")
        val late = object : LateCells {
            override val column = 1

            override fun fills(row: Int) = row != 1

            override fun write(row: Int, out: Cells) {
                out.text("p$row")
                out.integer(-row)
            }
        }
        opened.finish(header = { "h\n" }, late = { late })
        assertEquals("h\nålpha-ålpha-ålpha\tp0\t0\tz\nb\t\t\ty\nç\tp2\t-2\tx\n", text("r.tsv"))
    }

    /** [scan] as an MLM scan sends it: trait by trait, each trait's null model in a chunk of its own first. */
    private fun mlmChunks(scan: SyntheticReportScan): List<AssociationChunk> {
        val glm = scan.chunks.toList()
        val chunks = ArrayList<AssociationChunk>()
        for ((index, trait) in scan.traits.withIndex()) {
            chunks +=
                AssociationChunk(
                    chunks.size,
                    emptyList(),
                    mixedModel = nullModel(
                        trait,
                        fit =
                        index != scan.traits.lastIndex,
                    ),
                )
            for (chunk in glm) {
                chunks += AssociationChunk(
                    chunks.size,
                    chunk.records.filter { it.trait == trait }.map { it.copy(model = AssociationModel.Mlm) },
                    chunk.effects.filter { it.trait == trait },
                )
            }
        }
        return chunks
    }

    private fun nullModel(trait: String, fit: Boolean) = if (fit) {
        MixedModelSummary(
            trait,
            observations = 90,
            taxa = 90,
            rank = 3,
            notInKinship = 0,
            delta = 0.5,
            geneticVariance = 1.25,
            residualVariance = 0.625,
            logLikelihood = -120.5,
            tassel5MinusTwoLogLikelihood = 241.0,
            residualTaxa = (0 until 90).map { "taxon_$it" },
            residuals = DoubleArray(90) { it * 0.01 - 0.45 },
            compressionLevels = listOf(CompressionLevel(90, 90, 1.0, -120.5, 241.0, 1.25, 0.625)),
        )
    } else {
        MixedModelSummary(trait, observations = 90, taxa = 90, rank = -1, notInKinship = 0, failure = "not positive")
    }

    private companion object {
        val TRAITS = listOf("t1", "tråit-2", "t3", "trait-ø")

        /** A spill file's name: `.<report>.<segment>.part`. */
        val SPILL = Regex("""\..+\.\d+\.part""")
    }
}
