package net.maizegenetics.tassel.association

import kotlinx.coroutines.CompletableDeferred
import kotlinx.coroutines.awaitCancellation
import kotlinx.coroutines.cancelAndJoin
import kotlinx.coroutines.launch
import kotlinx.coroutines.test.TestScope
import kotlinx.coroutines.test.runTest
import kotlinx.io.Buffer
import kotlinx.io.IOException
import kotlinx.io.buffered
import kotlinx.io.files.Path
import kotlinx.io.files.SystemFileSystem
import kotlinx.io.files.SystemTemporaryDirectory
import kotlinx.io.readString
import kotlinx.io.writeString
import net.maizegenetics.tassel.dataset.DataSet
import net.maizegenetics.tassel.io.HapMap
import net.maizegenetics.tassel.ops.ProgressReporter
import net.maizegenetics.tassel.phenotype.PhenotypeFiles
import net.maizegenetics.tassel.stats.PValueCorrection
import net.maizegenetics.tassel.testing.TestData
import kotlin.random.Random
import kotlin.test.AfterTest
import kotlin.test.BeforeTest
import kotlin.test.Test
import kotlin.test.assertContains
import kotlin.test.assertEquals
import kotlin.test.assertFailsWith
import kotlin.test.assertTrue

/**
 * What a streamed association run leaves on disk when it does not finish (tassel-6#277): cancelled while it writes,
 * failed while it writes, failed while it finishes its reports, or refused because two reports would share a file. Each
 * run writes into a directory that already holds files of its own (one named like a spill file of the run's), and when
 * it stops, every report and spill file it made is gone and those files are as they were.
 *
 * Not pinned here: a run that stops deletes whatever was at the paths it claimed, so a file or empty directory that
 * already had one of its report names is gone too; see the handoff of tassel-6#277.
 */
class AssociationReportCleanupTest {
    private val directory = Path(SystemTemporaryDirectory, "tassel-277-cleanup-${Random.nextLong().toULong()}")

    /** Files the run did not make; `.sites.txt.7.part` is named as a spill file of `sites.txt` would be. */
    private val unrelated = mapOf("notes.txt" to "keep\n", "sites.txt.old" to "old\n", ".sites.txt.7.part" to "mine\n")

    private val provenance = AnalysisProvenance("glm", version = "test")

    @BeforeTest
    fun writeUnrelatedFiles() {
        SystemFileSystem.createDirectories(directory)
        for ((name, text) in unrelated) {
            SystemFileSystem.sink(Path(directory, name)).buffered().use { it.writeString(text) }
        }
    }

    @AfterTest
    fun deleteDirectory() {
        SystemFileSystem.list(directory).forEach { SystemFileSystem.delete(it) }
        SystemFileSystem.delete(directory)
    }

    private fun path(name: String) = Path(directory, name).toString()

    private fun names(): List<String> = SystemFileSystem.list(directory).map { it.name }.sorted()

    private fun lineCount(name: String): Int =
        SystemFileSystem.source(Path(directory, name)).buffered().use { it.readString() }.count { it == '\n' }

    /** Every file in the directory and its text, which must be exactly the unrelated files. */
    private fun assertOnlyUnrelatedFilesLeft() {
        val left = SystemFileSystem.list(directory).associate { file ->
            file.name to SystemFileSystem.source(file).buffered().use { it.readString() }
        }
        assertEquals(unrelated, left)
    }

    /** The run's spill files now in the directory. */
    private fun spills(): List<String> = names().filter { it.endsWith(".part") && it !in unrelated }

    /**
     * Starts [run] and cancels it once its progress reporter sees [written] true after a block, while it waits there as
     * a front end's reporter does; the run must not have finished by then.
     */
    private suspend fun TestScope.cancelOnceWritten(written: () -> Boolean, run: suspend (ProgressReporter) -> Unit) {
        val ready = CompletableDeferred<Unit>()
        val job = launch {
            run(
                ProgressReporter { progress ->
                    if (progress.completed > 0 && written()) {
                        ready.complete(Unit)
                        awaitCancellation()
                    }
                },
            )
        }
        job.invokeOnCompletion { ready.complete(Unit) }
        ready.await()
        assertTrue(job.isActive, "the run finished before it could be cancelled")
        job.cancelAndJoin()
        assertTrue(job.isCancelled)
    }

    @Test
    fun aCancelledGlmRunLeavesOnlyUnrelatedFiles() = runTest {
        val data = AssociationData.of(randomGlmDesign(seed = 9, taxa = 40, markers = 200))
        cancelOnceWritten({ lineCount("sites.txt") > 1 && spills().size >= 3 }) { progress ->
            glmTable(
                data,
                GenotypeMarkerSource.of(data.data),
                GlmOptions(blockSize = 20, correction = PValueCorrection.bh),
                progress = progress,
                files = GlmFiles(path("sites"), path("alleles"), AssociationReport.both),
            )
        }
        assertOnlyUnrelatedFilesLeft()
    }

    @Test
    fun aCancelledMlmRunLeavesOnlyUnrelatedFiles() = runTest {
        val (data, kinship) = randomMlmDesign(seed = 277, taxa = 60, markers = 120)
        val written = { "run.residuals_y1.txt" in names() && lineCount("run.mlm_statistics.txt") > 2 }
        cancelOnceWritten(written) { progress ->
            mlmTable(
                data,
                kinship,
                GenotypeMarkerSource.of(data.data),
                MlmOptions(compression = MlmCompression.Custom(2.0), blockSize = 40),
                progress = progress,
                files = MlmFiles(path("run"), AssociationReport.both),
            )
        }
        assertOnlyUnrelatedFilesLeft()
    }

    @Test
    fun aCancelledFastAssociationRunLeavesOnlyUnrelatedFiles() = runTest {
        fun buffer(name: String) = Buffer().also { it.writeString(TestData.readText(name)) }
        val input = FastAssociationData.of(
            DataSet.of(
                HapMap.read(buffer("association/glm_synthetic.hmp.txt")),
                PhenotypeFiles.read(buffer("association/fast_synthetic_traits.txt")).table,
            ),
        )
        cancelOnceWritten({ lineCount("scan.txt") > 1 }) { progress ->
            fastAssociationTable(
                input,
                FastAssociationOptions(maxP = 1.0, chunkRecords = 3),
                progress = progress,
                files = FastAssociationFiles(path("scan")),
            )
        }
        assertOnlyUnrelatedFilesLeft()
    }

    @Test
    fun aFailureWhileFinishingGlmReportsLeavesOnlyUnrelatedFiles() = runTest {
        val data = AssociationData.of(randomGlmDesign(seed = 9, taxa = 40, markers = 200))
        val stream = GlmReportStream.open(
            data.traits,
            GlmFiles(path("sites"), path("alleles"), AssociationReport.both),
            GlmLayout.Genotype,
            permutations = false,
            appendAddDom = false,
            provenance = provenance,
            correction = PValueCorrection.bh,
        )
        val collector = AssociationCollector(1.0, MaxPRule.Glm, data.traits, stream, PValueCorrection.bh)
        // The statistics finish before the effects, so they are complete and closed when the effects' last spill file,
        // which has gone missing, fails.
        assertFailsWith<IOException> {
            collector.collect(
                scan = {
                    glm(data, GenotypeMarkerSource.of(data.data), GlmOptions(blockSize = 20), collector)
                    assertEquals(
                        listOf(
                            ".alleles.txt.1.part",
                            ".alleles.txt.2.part",
                            ".sites.tsv.0.part",
                            ".sites.txt.1.part",
                            ".sites.txt.2.part",
                        ),
                        spills(),
                    )
                    SystemFileSystem.delete(Path(directory, ".alleles.txt.2.part"))
                },
                finish = { finish(provenance) },
            )
        }
        assertOnlyUnrelatedFilesLeft()
    }

    @Test
    fun aFailureWhileFinishingMlmReportsLeavesOnlyUnrelatedFiles() = runTest {
        val (data, kinship) = randomMlmDesign(seed = 277, taxa = 60, markers = 120)
        val options = MlmOptions(compression = MlmCompression.Custom(2.0), blockSize = 40)
        val stream = MlmReportStream.open(MlmFiles(path("run"), AssociationReport.both), compression = true)
        val collector = AssociationCollector(1.0, MaxPRule.Mlm, data.traits, stream)
        // Every report but the modern effects, which finish last, is complete and closed when their spill file fails.
        assertFailsWith<IOException> {
            collector.collect(
                scan = {
                    mlm(data, kinship, GenotypeMarkerSource.of(data.data), options, collector)
                    assertEquals(listOf(".run.association.tsv.0.part", ".run.association_effects.tsv.0.part"), spills())
                    assertEquals(3, names().count { it.startsWith("run.residuals_") })
                    SystemFileSystem.delete(Path(directory, ".run.association_effects.tsv.0.part"))
                },
                finish = { finish(provenance) },
            )
        }
        assertOnlyUnrelatedFilesLeft()
    }

    @Test
    fun aFailedMlmScanLeavesOnlyUnrelatedFiles() = runTest {
        val (data, kinship) = randomMlmDesign(seed = 277, taxa = 60, markers = 120)
        val genotypes = GenotypeMarkerSource.of(data.data)
        // The second trait's second block fails, after the first trait's reports and residuals are written.
        var blocks = 0
        val failing = object : MarkerSource by genotypes {
            override fun scan(
                observationSets: List<IntArray>,
                options: MarkerOptions,
                blockSize: Int,
            ): Sequence<MarkerBlock> = sequence {
                for (block in genotypes.scan(observationSets, options, blockSize)) {
                    if (++blocks == 5) {
                        assertTrue("run.residuals_y2.txt" in names())
                        error("the genotype file ended early")
                    }
                    yield(block)
                }
            }
        }
        val message = assertFailsWith<IllegalStateException> {
            mlmTable(
                data,
                kinship,
                failing,
                MlmOptions(compression = MlmCompression.Custom(2.0), blockSize = 40, correction = PValueCorrection.bh),
                files = MlmFiles(path("run"), AssociationReport.both),
            )
        }.message
        assertEquals("the genotype file ended early", message)
        assertOnlyUnrelatedFilesLeft()
    }

    @Test
    fun aRunRefusedForADuplicatePathLeavesOnlyUnrelatedFiles() = runTest {
        val data = AssociationData.of(randomGlmDesign(seed = 9, taxa = 40, markers = 20))
        // Both TASSEL 5 reports would go to x.txt; the statistics' file is open when the effects' is refused.
        val message = assertFailsWith<IllegalArgumentException> {
            glmTable(data, GenotypeMarkerSource.of(data.data), files = GlmFiles(path("x"), path("x.txt")))
        }.message.orEmpty()
        assertContains(message, "Two reports would be written to ${path("x.txt")}")
        assertOnlyUnrelatedFilesLeft()
    }
}
