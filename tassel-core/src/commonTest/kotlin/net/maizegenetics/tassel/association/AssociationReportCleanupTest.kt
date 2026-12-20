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
import kotlin.test.assertSame
import kotlin.test.assertTrue

/**
 * What a streamed association run leaves on disk when it does not finish (tassel-6#277, tassel-6#304): cancelled while
 * it writes, failed while it writes, failed while it finishes its reports, or refused because two reports would share a
 * file. Each run writes into a directory that already holds files of its own, and when it stops, every report and spill
 * file it made is gone and those files are as they were.
 *
 * Among them are a file and an empty directory named as two of the GLM runs' spill files would be, so those runs spill
 * to other names and leave both alone, and a file named as a spill file no run here writes. Some tests add files at
 * the run's own report paths, or directories where a report would go: a refused run leaves them as they were, and a
 * failed run never deletes a directory. A run that fails after it has replaced an earlier report with its own deletes
 * that report too, because TASSEL 5's reports are written in place.
 */
class AssociationReportCleanupTest {
    private val directory = Path(SystemTemporaryDirectory, "tassel-277-cleanup-${Random.nextLong().toULong()}")

    /**
     * Files the run did not make. `.sites.txt.7.part` is named as a spill file of `sites.txt` for a trait no run here
     * has, and `.alleles.txt.2.part` as the GLM runs' spill file of the third trait's effects.
     */
    private val unrelated = mapOf(
        "notes.txt" to "keep\n",
        "sites.txt.old" to "old\n",
        ".sites.txt.7.part" to "mine\n",
        ".alleles.txt.2.part" to "mine too\n",
    )

    /** An empty directory the run did not make, named as the GLM runs' spill file of the second trait's statistics. */
    private val unrelatedDirectory = ".sites.txt.1.part"

    private val provenance = AnalysisProvenance("glm", version = "test")

    @BeforeTest
    fun writeUnrelatedFiles() {
        SystemFileSystem.createDirectories(Path(directory, unrelatedDirectory))
        for ((name, text) in unrelated) write(name, text)
    }

    @AfterTest
    fun deleteDirectory() = deleteTree(directory)

    private fun deleteTree(path: Path) {
        if (SystemFileSystem.metadataOrNull(path)?.isDirectory == true) {
            SystemFileSystem.list(path).forEach(::deleteTree)
        }
        SystemFileSystem.delete(path)
    }

    private fun path(name: String) = Path(directory, name).toString()

    private fun write(name: String, text: String) =
        SystemFileSystem.sink(Path(directory, name)).buffered().use { it.writeString(text) }

    private fun read(file: Path): String = SystemFileSystem.source(file).buffered().use { it.readString() }

    private fun names(): List<String> = SystemFileSystem.list(directory).map { it.name }.sorted()

    private fun lineCount(name: String): Int = read(Path(directory, name)).count { it == '\n' }

    /** Everything under [under]: each file's text by its path below [under], and each directory as `path/` to "". */
    private fun tree(under: Path = directory, prefix: String = ""): Map<String, String> = buildMap {
        for (entry in SystemFileSystem.list(under)) {
            val name = prefix + entry.name
            if (SystemFileSystem.metadataOrNull(entry)?.isDirectory == true) {
                put("$name/", "")
                putAll(tree(entry, "$name/"))
            } else {
                put(name, read(entry))
            }
        }
    }

    /** The directory holds exactly what the run did not make, as it was, and [also]. */
    private fun assertOnlyUnrelatedFilesLeft(also: Map<String, String> = emptyMap()) {
        assertEquals(unrelated + ("$unrelatedDirectory/" to "") + also, tree())
    }

    /** The run's spill files now in the directory. */
    private fun spills(): List<String> =
        names().filter { it.endsWith(".part") && it !in unrelated && it != unrelatedDirectory }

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
        // which has gone missing, fails. Two spill files have other names, because the unrelated ones have theirs.
        assertFailsWith<IOException> {
            collector.collect(
                scan = {
                    glm(data, GenotypeMarkerSource.of(data.data), GlmOptions(blockSize = 20), collector)
                    assertEquals(
                        listOf(
                            ".alleles.txt.1.part",
                            ".alleles.txt.2-2.part",
                            ".sites.tsv.0.part",
                            ".sites.txt.1-2.part",
                            ".sites.txt.2.part",
                        ),
                        spills(),
                    )
                    SystemFileSystem.delete(Path(directory, ".alleles.txt.2-2.part"))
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
        // An earlier run's statistics, which this run replaces, and its third trait's residuals, which this run never
        // reaches: the first is deleted with this run's reports, and the second is left.
        write("run.mlm_statistics.txt", "an earlier run\n")
        write("run.residuals_y3.txt", "an earlier run\n")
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
        assertOnlyUnrelatedFilesLeft(mapOf("run.residuals_y3.txt" to "an earlier run\n"))
    }

    @Test
    fun aRunRefusedForADuplicatePathLeavesEveryFileAsItWas() = runTest {
        val data = AssociationData.of(randomGlmDesign(seed = 9, taxa = 40, markers = 20))
        // Earlier reports at every path either run claims.
        val earlier = mapOf(
            "x.txt" to "an earlier x.txt\n",
            "out.tsv.txt" to "an earlier out.tsv.txt\n",
            "out.tsv" to "an earlier out.tsv\n",
            "out.txt" to "an earlier out.txt\n",
        )
        for ((name, text) in earlier) write(name, text)

        // Both TASSEL 5 reports would go to x.txt, the statistics' path claimed first.
        val legacy = assertFailsWith<IllegalArgumentException> {
            glmTable(data, GenotypeMarkerSource.of(data.data), files = GlmFiles(path("x"), path("x.txt")))
        }.message.orEmpty()
        assertContains(legacy, "Two reports would be written to ${path("x.txt")}")
        assertOnlyUnrelatedFilesLeft(earlier)

        // The modern statistics and effects would both go to out.tsv, the last of the four paths claimed.
        val modern = assertFailsWith<IllegalArgumentException> {
            glmTable(
                data,
                GenotypeMarkerSource.of(data.data),
                files = GlmFiles(path("out.tsv"), path("out"), AssociationReport.both),
            )
        }.message.orEmpty()
        assertContains(modern, "Two reports would be written to ${path("out.tsv")}")
        assertOnlyUnrelatedFilesLeft(earlier)

        // A refused run makes no directory either.
        assertFailsWith<IllegalArgumentException> {
            glmTable(data, GenotypeMarkerSource.of(data.data), files = GlmFiles(path("new/x"), path("new/x.txt")))
        }
        assertOnlyUnrelatedFilesLeft(earlier)
    }

    /** What a directory in the run's way holds: nothing, or one file. */
    private val directories = listOf(emptyMap(), mapOf("inner.txt" to "inside\n"))

    /** Makes a directory at [name] holding [inside], and returns it as [tree] lists it. */
    private fun directoryAt(name: String, inside: Map<String, String>): Map<String, String> {
        SystemFileSystem.createDirectories(Path(directory, name))
        for ((file, text) in inside) write("$name/$file", text)
        return mapOf("$name/" to "") + inside.mapKeys { "$name/${it.key}" }
    }

    /** What this platform throws when a file is created at [name], a directory. */
    private fun creatingFails(name: String): String? =
        assertFailsWith<IOException> { SystemFileSystem.sink(Path(directory, name)) }.message

    /** Runs [mlmTable] with every report under `run`, expecting it to fail as creating a file at [failsAt] fails. */
    private suspend fun assertMlmRunFailsAt(failsAt: String, options: MlmOptions) {
        val (data, kinship) = randomMlmDesign(seed = 277, taxa = 60, markers = 120)
        val error = assertFailsWith<IOException> {
            mlmTable(
                data,
                kinship,
                GenotypeMarkerSource.of(data.data),
                options,
                files = MlmFiles(path("run"), AssociationReport.both),
            )
        }
        // The error is the failed create, with no failed delete beside it or in its place.
        assertEquals(creatingFails(failsAt), error.message)
        assertEquals(emptyList(), error.suppressedExceptions)
    }

    @Test
    fun aFailedRunLeavesADirectoryAtOneOfItsPaths() = runTest {
        // The second trait's residuals cannot be written to a directory, so the run fails as that trait's null model
        // arrives, with the first trait's reports and residuals written.
        val residuals = "run.residuals_y2.txt"
        for (inside in directories) {
            val left = directoryAt(residuals, inside)
            assertMlmRunFailsAt(residuals, MlmOptions(compression = MlmCompression.Custom(2.0), blockSize = 40))
            assertOnlyUnrelatedFilesLeft(left)
            deleteTree(Path(directory, residuals))
        }
    }

    @Test
    fun aRunThatCannotCreateAReportLeavesWhatIsThere() = runTest {
        // The effects' path is a directory, so the run fails while it creates its reports, after it has created the
        // statistics.
        val effects = "run.mlm_effects.txt"
        for (inside in directories) {
            val left = directoryAt(effects, inside)
            assertMlmRunFailsAt(effects, MlmOptions())
            assertOnlyUnrelatedFilesLeft(left)
            deleteTree(Path(directory, effects))
        }
    }

    @Test
    fun aRunBesideFilesNamedLikeItsSpillFilesWritesTheSameReports() = runTest {
        val data = AssociationData.of(randomGlmDesign(seed = 9, taxa = 40, markers = 200))
        val source = GenotypeMarkerSource.of(data.data)
        val options = GlmOptions(blockSize = 20, correction = PValueCorrection.bh)
        // The same run into a directory of its own, where every spill file has its first name.
        val clean = Path(directory, "clean")
        fun inClean(name: String) = Path(clean, name).toString()
        glmTable(data, source, options, files = GlmFiles(inClean("sites"), inClean("alleles"), AssociationReport.both))
        val reports = tree(clean)
        assertEquals(listOf("alleles.tsv", "alleles.txt", "sites.tsv", "sites.txt"), reports.keys.sorted())

        glmTable(data, source, options, files = GlmFiles(path("sites"), path("alleles"), AssociationReport.both))
        assertOnlyUnrelatedFilesLeft(reports + mapOf("clean/" to "") + reports.mapKeys { "clean/${it.key}" })
    }

    @Test
    fun cleanupGoesOnWhenADeleteFailsAndThrowsTheRunsError() {
        val undeletable = setOf(path("b.txt"), path("d.txt"))
        val opened = OpenedFiles(
            delete = { if (it.toString() in undeletable) throw IOException("cannot delete $it") else deleteFile(it) },
        )
        val a = opened.open(path("a.txt"), "a\n")
        opened.open(path("b.txt"), "b\n")
        val c = opened.open(path("c.txt"), header = null)
        opened.create()
        a.write(1, "spilled\n")
        c.write(0, "spilled\n")
        opened.writeWhole(path("d.txt")) { it.append("whole\n") }
        opened.writeWhole(path("e.txt")) { it.append("whole\n") }
        assertEquals(listOf(".a.txt.1.part", ".c.txt.0.part"), spills())

        // Every file but the two that cannot be deleted is gone, and the run's own error is what is thrown.
        val failure = IllegalStateException("the run failed")
        val thrown = assertFailsWith<IllegalStateException> { rethrowAfterDiscard(failure) { opened.discard() } }
        assertSame(failure, thrown)
        val delete = thrown.suppressedExceptions.single()
        assertEquals("cannot delete ${path("b.txt")}", delete.message)
        assertEquals(listOf("cannot delete ${path("d.txt")}"), delete.suppressedExceptions.map { it.message })
        assertOnlyUnrelatedFilesLeft(mapOf("b.txt" to "b\n", "d.txt" to "whole\n"))
    }
}
