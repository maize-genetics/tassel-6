package net.maizegenetics.tassel.association

import kotlinx.coroutines.test.runTest
import kotlinx.coroutines.withContext
import kotlinx.io.Buffer
import kotlinx.io.buffered
import kotlinx.io.files.Path
import kotlinx.io.files.SystemFileSystem
import kotlinx.io.files.SystemTemporaryDirectory
import kotlinx.io.readString
import net.maizegenetics.tassel.dataset.DataSet
import net.maizegenetics.tassel.io.HapMap
import net.maizegenetics.tassel.phenotype.PhenotypeFiles
import net.maizegenetics.tassel.stats.PValueCorrection
import net.maizegenetics.tassel.testing.TestData
import kotlin.random.Random
import kotlin.test.AfterTest
import kotlin.test.Test
import kotlin.test.assertEquals
import kotlin.test.assertFailsWith
import kotlin.test.assertTrue
import kotlin.time.Duration
import kotlin.time.TimeSource

/**
 * The stage profile of tassel-6#276: stages that are exclusive and add up, streamed reports that are byte for byte the
 * same with a profile as without, with their stages, rows, and bytes counted, and a writer-only replay that writes the
 * same bytes again from the captured chunks.
 */
class AssociationProfileTest {
    private val directory = Path(SystemTemporaryDirectory, "tassel-276-${Random.nextLong().toULong()}")

    @AfterTest
    fun deleteDirectory() = delete(directory)

    private fun delete(path: Path) {
        if (!SystemFileSystem.exists(path)) return
        if (SystemFileSystem.metadataOrNull(path)?.isDirectory == true) SystemFileSystem.list(path).forEach(::delete)
        SystemFileSystem.delete(path)
    }

    private fun path(run: String, name: String) = Path(directory, run, name).toString()

    private fun read(name: String): String = SystemFileSystem.source(Path(name)).buffered().use { it.readString() }

    private fun size(name: String): Long = checkNotNull(SystemFileSystem.metadataOrNull(Path(name))).size

    /** Lines below a report's header: TASSEL 5's is one line, a modern report's its `#` lines and the column names. */
    private fun rows(name: String): Long =
        read(name).lineSequence().count { it.isNotEmpty() && !it.startsWith("#") } - 1L

    /** Spins until the monotonic clock moves, so a stage cannot take no time at all. */
    private fun tick() {
        val mark = TimeSource.Monotonic.markNow()
        while (mark.elapsedNow() == Duration.ZERO) continue
    }

    @Test
    fun stagesAreExclusiveAndAddUp() {
        val profile = AssociationProfile()
        val answer = profile.stage(AssociationStage.Read) {
            tick()
            profile.stage(AssociationStage.Format) { tick() }
            profile.stage(AssociationStage.Format) { 42 }
        }
        assertEquals(42, answer)
        assertEquals(1, profile.calls(AssociationStage.Read))
        assertEquals(2, profile.calls(AssociationStage.Format))
        assertEquals(0, profile.calls(AssociationStage.Write))
        assertTrue(profile.seconds(AssociationStage.Read) > 0.0 && profile.seconds(AssociationStage.Format) > 0.0)
        assertEquals(
            profile.totalSeconds,
            profile.seconds(AssociationStage.Read) + profile.seconds(AssociationStage.Format),
            1e-9,
        )
        assertFailsWith<IllegalStateException> { profile.exit() }
        assertEquals(7, (null as AssociationProfile?).stage(AssociationStage.Write) { 7 })

        val lines = buildString { profile.writeTsv(this) }.trimEnd('\n').split('\n').map { it.split('\t') }
        assertEquals(listOf("measure", "kind", "seconds", "calls", "bytes", "rows"), lines[0])
        assertEquals(listOf("total", "total"), lines[1].take(2))
        assertEquals(
            AssociationStage.entries.map { listOf(it.label, "stage") } +
                listOf(listOf("report_io", "nested"), listOf("spill_io", "nested")),
            lines.drop(2).map { it.take(2) },
        )
        assertEquals(listOf("format", "stage"), lines[2 + AssociationStage.Format.ordinal].take(2))
        assertEquals("2", lines[2 + AssociationStage.Format.ordinal][3])
        assertTrue(lines.drop(1).all { Regex("""\d+\.\d{6}""").matches(it[2]) }, lines.toString())
    }

    /**
     * Runs [run] into `off` without a profile and into `on` with a capturing one, checks that both wrote the same bytes
     * and the profile counted them, replays the captured report into `replay`, and returns the run's profile.
     */
    private suspend fun profiled(
        streamedRows: (String) -> Boolean = { true },
        run: suspend (String) -> AssociationTable,
    ): AssociationProfile {
        val plain = run("off")
        val profile = AssociationProfile(capture = true)
        val profiled = withContext(profile) { run("on") }
        assertEquals(plain.files.map { Path(it).name }, profiled.files.map { Path(it).name })
        assertEquals(plain.files.map(::read), profiled.files.map(::read))
        assertEquals(plain.summary, profiled.summary)
        assertEquals(profiled.files.sumOf(::size), profile.reportIo.bytes)
        assertEquals(profiled.files.filter(streamedRows).sumOf(::rows), profile.rows)
        assertTrue(profile.rows > 0)

        val report = profile.captured.single()
        assertEquals(profiled.files, report.files)
        assertTrue(
            report.chunkCount > 1 && report.records > 0,
            "${report.chunkCount} chunks, ${report.records} records",
        )
        val replay = AssociationProfile()
        val replayed = report.replay({ path("replay", Path(it).name) }, replay)
        assertEquals(profiled.files.map { path("replay", Path(it).name) }, replayed)
        assertEquals(profiled.files.map(::read), replayed.map(::read))
        assertEquals(profile.rows, replay.rows)
        assertEquals(profile.reportIo.bytes, replay.reportIo.bytes)
        assertEquals(profile.spillIo.bytes, replay.spillIo.bytes)
        for (stage in listOf(AssociationStage.Align, AssociationStage.Collect, AssociationStage.Table)) {
            assertEquals(0, replay.calls(stage), "a replay only writes, but entered ${stage.label}")
        }
        return profile
    }

    @Test
    fun streamedGlmReportsAreTheSameWithAProfile() = runTest(ReportWriting.synchronous) {
        val profile = profiled { run ->
            val data = AssociationData.of(randomGlmDesign(seed = 276, taxa = 60, markers = 300))
            // Small blocks, so the second and third traits' legacy rows spill, and BH fills in the modern statistics.
            glmTable(
                data,
                GenotypeMarkerSource.of(data.data),
                GlmOptions(blockSize = 50, correction = PValueCorrection.bh),
                mapOf("report" to "both"),
                files = GlmFiles(path(run, "s"), path(run, "a"), AssociationReport.both),
            )
        }
        assertEquals(1, profile.calls(AssociationStage.Align))
        val stages = listOf(
            AssociationStage.Collect,
            AssociationStage.Adjust,
            AssociationStage.Table,
            AssociationStage.Format,
            AssociationStage.Write,
            AssociationStage.Spill,
            AssociationStage.Replay,
            AssociationStage.Close,
        )
        for (stage in stages) assertTrue(profile.calls(stage) > 0, "${stage.label} was never entered")
        // One for each of the four reports, and one for moving them over their paths (tassel-6#308).
        assertEquals(5, profile.calls(AssociationStage.Close))
        assertTrue(profile.spillIo.bytes > 0)
    }

    @Test
    fun aReportWriterBesideTheRunKeepsItsStagesApart() = runTest(overlappedWriting) {
        val profile = profiled { run ->
            val data = AssociationData.of(randomGlmDesign(seed = 276, taxa = 60, markers = 300))
            glmTable(
                data,
                GenotypeMarkerSource.of(data.data),
                GlmOptions(blockSize = 50, correction = PValueCorrection.bh),
                mapOf("report" to "both"),
                files = GlmFiles(path(run, "s"), path(run, "a"), AssociationReport.both),
            )
        }
        // The writer formats, writes, spills, replays and closes the reports, and the run waits for it (tassel-6#280).
        val writers = listOf(
            AssociationStage.Format,
            AssociationStage.Write,
            AssociationStage.Spill,
            AssociationStage.Replay,
            AssociationStage.Close,
        )
        for (stage in writers) {
            assertEquals(0, profile.calls(stage), "the run entered ${stage.label}")
            assertTrue(profile.writerCalls(stage) > 0, "the writer never entered ${stage.label}")
        }
        assertEquals(5, profile.writerCalls(AssociationStage.Close))
        assertTrue(profile.calls(AssociationStage.Wait) > 0)
        for (stage in listOf(AssociationStage.Collect, AssociationStage.Table)) {
            assertTrue(profile.calls(stage) > 0, "${stage.label} was never entered")
            assertEquals(0, profile.writerCalls(stage), "the writer entered ${stage.label}")
        }
        // The run computes the adjustments, and the writer indexes the modern rows they go into.
        assertTrue(profile.calls(AssociationStage.Adjust) > 0)
        assertTrue(profile.writerCalls(AssociationStage.Adjust) > 0)
        val tsv = StringBuilder().also { profile.writeTsv(it) }.lines()
        val writerLines = tsv.filter { "\twriter\t" in it }.map { it.substringBefore('\t') }
        assertEquals((listOf(AssociationStage.Adjust) + writers).map { "writer_${it.label}" }, writerLines)
    }

    @Test
    fun streamedMlmReportsAreTheSameWithAProfile() = runTest(ReportWriting.synchronous) {
        val (data, kinship) = randomMlmDesign(seed = 276, taxa = 60, markers = 120)
        val profile = profiled({ !Path(it).name.contains(".residuals_") }) { run ->
            mlmTable(
                data,
                kinship,
                GenotypeMarkerSource.of(data.data),
                MlmOptions(blockSize = 40, correction = PValueCorrection.bh),
                mapOf("report" to "both"),
                files = MlmFiles(path(run, "run"), AssociationReport.both),
            )
        }
        for (stage in listOf(AssociationStage.Format, AssociationStage.Spill, AssociationStage.Replay)) {
            assertTrue(profile.calls(stage) > 0, "${stage.label} was never entered")
        }
    }

    @Test
    fun theStreamedFastAssociationReportIsTheSameWithAProfile() = runTest(ReportWriting.synchronous) {
        fun buffer(text: String) = Buffer().also { it.write(text.encodeToByteArray()) }
        val genotypes = HapMap.read(buffer(TestData.readText("association/glm_synthetic.hmp.txt")))
        val traits = PhenotypeFiles.read(buffer(TestData.readText("association/fast_synthetic_traits.txt"))).table
        val input = FastAssociationData.of(DataSet.of(genotypes, traits))
        val profile = profiled { run ->
            val options = FastAssociationOptions(maxP = 1.0, chunkRecords = 4)
            fastAssociationTable(input, options, workers = 1, files = FastAssociationFiles(path(run, "fast")))
        }
        assertEquals(0, profile.calls(AssociationStage.Spill))
        // One for the report, and one for moving it over its path (tassel-6#308).
        assertEquals(2, profile.calls(AssociationStage.Close))
    }
}
