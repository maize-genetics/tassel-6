package net.maizegenetics.tassel.association

import kotlinx.coroutines.CompletableDeferred
import kotlinx.coroutines.Dispatchers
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
import kotlin.test.assertFalse
import kotlin.test.assertSame
import kotlin.test.assertTrue

/**
 * What a streamed association run leaves on disk when it does not finish (tassel-6#277, tassel-6#304, tassel-6#308):
 * cancelled while it writes, failed while it writes, failed while it finishes its reports, or refused because two
 * reports would share a file or a report path is a directory. Each run writes into a directory that already holds files
 * of its own, and when it stops, every temporary and spill file it made is gone and those files are as they were.
 *
 * Among them are files and an empty directory named as some of the GLM and MLM runs' temporary and spill files would
 * be, so those runs write to other names and leave them alone, and a file named as a spill file no run here writes.
 * Most tests add earlier reports at the run's own report paths. A run writes each report to a temporary file and moves
 * it over its path only once every report has finished, so while it runs, and after it stops, each report path holds
 * what it held before. A run never deletes a directory.
 *
 * Every case runs with the reports written on the scan's coroutine ([ReportWriting.synchronous]), and again in
 * [OverlappedAssociationReportCleanupTest] with a report writer beside the scan (tassel-6#280).
 */
open class AssociationReportCleanupTest {
    /** The dispatcher of a report writer beside each run here, or null when each writes on the scan's coroutine. */
    internal open val writer: WatchedDispatcher? = null

    private val writing: ReportWriting get() = writer?.let { ReportWriting.overlapped(it) } ?: ReportWriting.synchronous

    private val directory = Path(SystemTemporaryDirectory, "tassel-277-cleanup-${Random.nextLong().toULong()}")

    /**
     * Files the run did not make. `.sites.txt.7.part` is named as a spill file of `sites.txt` for a trait no run here
     * has, `.alleles.txt.2.part` as the GLM runs' spill file of the third trait's effects, `.sites.txt.part` as the GLM
     * runs' temporary statistics report, and `.run.residuals_y1.txt.part` as the MLM runs' temporary residuals of the
     * first trait.
     */
    private val unrelated = mapOf(
        "notes.txt" to "keep\n",
        "sites.txt.old" to "old\n",
        ".sites.txt.7.part" to "mine\n",
        ".alleles.txt.2.part" to "mine too\n",
        ".sites.txt.part" to "mine as well\n",
        ".run.residuals_y1.txt.part" to "and mine\n",
    )

    /** An empty directory the run did not make, named as the GLM runs' spill file of the second trait's statistics. */
    private val unrelatedDirectory = ".sites.txt.1.part"

    /** Earlier reports at every path the GLM runs here write. */
    private val earlierGlm = mapOf(
        "sites.txt" to "an earlier sites.txt\n",
        "sites.tsv" to "an earlier sites.tsv\n",
        "alleles.txt" to "an earlier alleles.txt\n",
        "alleles.tsv" to "an earlier alleles.tsv\n",
    )

    /**
     * Earlier reports at some of the paths the MLM runs here write, the first trait's residuals among them, and at the
     * third trait's residuals, which a run that fails at the second trait never reaches.
     */
    private val earlierMlm = mapOf(
        "run.mlm_statistics.txt" to "an earlier run.mlm_statistics.txt\n",
        "run.association.tsv" to "an earlier run.association.tsv\n",
        "run.residuals_y1.txt" to "an earlier run.residuals_y1.txt\n",
        "run.residuals_y3.txt" to "an earlier run.residuals_y3.txt\n",
    )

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

    private fun writeAll(files: Map<String, String>) {
        for ((name, text) in files) write(name, text)
    }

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

    /** Whether [name] is one of the run's temporary and spill files: a hidden `.part` file it made. */
    private fun isRunPart(name: String): Boolean =
        name.startsWith(".") && name.endsWith(".part") && name !in unrelated && name != unrelatedDirectory

    /** The run's temporary and spill files now in the directory. */
    private fun partFiles(): List<String> = names().filter(::isRunPart)

    /** The run's spill files now in the directory: `.<report>.<segment>.part`, or `-2`, `-3`, and so on. */
    private fun spills(): List<String> = partFiles().filter { SPILL.matches(it) }

    /** The run's temporary reports now in the directory: `.<report>.part`, or `-2`, `-3`, and so on. */
    private fun temporaries(): List<String> = partFiles().filterNot { SPILL.matches(it) }

    /**
     * Every path but the run's temporary and spill files holds what it held before the run: what the run did not make,
     * and the [earlier] reports at its own paths.
     */
    private fun assertReportPathsAsTheyWere(earlier: Map<String, String>) {
        // One listing: a report writer beside the scan may be writing the run's files meanwhile (tassel-6#280).
        assertEquals(unrelated + ("$unrelatedDirectory/" to "") + earlier, tree().filterKeys { !isRunPart(it) })
    }

    /**
     * Waits until the report writer beside the run, if any, has written every chunk it was given, as the scan's
     * coroutine has on the synchronous path whenever it runs (tassel-6#280).
     */
    private suspend fun writerCaughtUp() {
        writer?.idle()
    }

    /**
     * Starts [run] and cancels it once its progress reporter sees [written] true after a block, while it waits there as
     * a front end's reporter does; the run must not have finished by then. While it waits, every report path holds what
     * it held before the run: what the run did not make, and the [earlier] reports.
     */
    private suspend fun TestScope.cancelOnceWritten(
        written: () -> Boolean,
        earlier: Map<String, String>,
        run: suspend (ProgressReporter) -> Unit,
    ) {
        val ready = CompletableDeferred<Unit>()
        val job = launch {
            run(
                ProgressReporter { progress ->
                    if (progress.completed > 0) writerCaughtUp()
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
        assertReportPathsAsTheyWere(earlier)
        job.cancelAndJoin()
        assertTrue(job.isCancelled)
    }

    @Test
    fun aCancelledGlmRunLeavesOnlyUnrelatedFiles() = runTest(writing) {
        writeAll(earlierGlm)
        val data = AssociationData.of(randomGlmDesign(seed = 9, taxa = 40, markers = 200))
        // The statistics go to .sites.txt-2.part, because an unrelated file has the first name.
        cancelOnceWritten({ lineCount(".sites.txt-2.part") > 1 && spills().size >= 3 }, earlierGlm) { progress ->
            glmTable(
                data,
                GenotypeMarkerSource.of(data.data),
                GlmOptions(blockSize = 20, correction = PValueCorrection.bh),
                progress = progress,
                files = GlmFiles(path("sites"), path("alleles"), AssociationReport.both),
            )
        }
        assertOnlyUnrelatedFilesLeft(earlierGlm)
    }

    @Test
    fun aCancelledMlmRunLeavesOnlyUnrelatedFiles() = runTest(writing) {
        writeAll(earlierMlm)
        val (data, kinship) = randomMlmDesign(seed = 277, taxa = 60, markers = 120)
        // The first trait's residuals go to .run.residuals_y1.txt-2.part, because an unrelated file has the first name.
        val written = { ".run.residuals_y1.txt-2.part" in names() && lineCount(".run.mlm_statistics.txt.part") > 2 }
        cancelOnceWritten(written, earlierMlm) { progress ->
            mlmTable(
                data,
                kinship,
                GenotypeMarkerSource.of(data.data),
                MlmOptions(compression = MlmCompression.Custom(2.0), blockSize = 40),
                progress = progress,
                files = MlmFiles(path("run"), AssociationReport.both),
            )
        }
        assertOnlyUnrelatedFilesLeft(earlierMlm)
    }

    @Test
    fun aCancelledFastAssociationRunLeavesOnlyUnrelatedFiles() = runTest(writing) {
        val earlier = mapOf("scan.txt" to "an earlier scan.txt\n")
        writeAll(earlier)
        fun buffer(name: String) = Buffer().also { it.writeString(TestData.readText(name)) }
        val input = FastAssociationData.of(
            DataSet.of(
                HapMap.read(buffer("association/glm_synthetic.hmp.txt")),
                PhenotypeFiles.read(buffer("association/fast_synthetic_traits.txt")).table,
            ),
        )
        cancelOnceWritten({ lineCount(".scan.txt.part") > 1 }, earlier) { progress ->
            fastAssociationTable(
                input,
                FastAssociationOptions(maxP = 1.0, chunkRecords = 3),
                progress = progress,
                files = FastAssociationFiles(path("scan")),
            )
        }
        assertOnlyUnrelatedFilesLeft(earlier)
    }

    @Test
    fun aFailureWhileFinishingGlmReportsLeavesOnlyUnrelatedFiles() = runTest(writing) {
        writeAll(earlierGlm)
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
        val collector = AssociationCollector(
            1.0,
            MaxPRule.Glm,
            data.traits,
            stream,
            PValueCorrection.bh,
            writer = reportWriter(StreamingAnalysis.Glm),
        )
        // The statistics finish before the effects, so they are complete and closed, but not yet moved over their
        // paths, when the effects' last spill file, which has gone missing, fails. Three files have other names,
        // because the unrelated ones have theirs.
        assertFailsWith<IOException> {
            collector.collect(
                scan = {
                    glm(data, GenotypeMarkerSource.of(data.data), GlmOptions(blockSize = 20), collector)
                    writerCaughtUp()
                    assertEquals(
                        listOf(".alleles.tsv.part", ".alleles.txt.part", ".sites.tsv.part", ".sites.txt-2.part"),
                        temporaries(),
                    )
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
                    assertReportPathsAsTheyWere(earlierGlm)
                    SystemFileSystem.delete(Path(directory, ".alleles.txt.2-2.part"))
                },
                finish = { finish(provenance) },
            )
        }
        assertOnlyUnrelatedFilesLeft(earlierGlm)
    }

    @Test
    fun aFailureWhileFinishingMlmReportsLeavesOnlyUnrelatedFiles() = runTest(writing) {
        writeAll(earlierMlm)
        val (data, kinship) = randomMlmDesign(seed = 277, taxa = 60, markers = 120)
        val options = MlmOptions(compression = MlmCompression.Custom(2.0), blockSize = 40)
        val stream = MlmReportStream.open(MlmFiles(path("run"), AssociationReport.both), compression = true)
        val collector =
            AssociationCollector(1.0, MaxPRule.Mlm, data.traits, stream, writer = reportWriter(StreamingAnalysis.Mlm))
        // Every report but the modern effects, which finish last, is complete and closed when their spill file fails.
        assertFailsWith<IOException> {
            collector.collect(
                scan = {
                    mlm(data, kinship, GenotypeMarkerSource.of(data.data), options, collector)
                    writerCaughtUp()
                    assertEquals(listOf(".run.association.tsv.0.part", ".run.association_effects.tsv.0.part"), spills())
                    assertEquals(3, temporaries().count { it.startsWith(".run.residuals_") })
                    assertReportPathsAsTheyWere(earlierMlm)
                    SystemFileSystem.delete(Path(directory, ".run.association_effects.tsv.0.part"))
                },
                finish = { finish(provenance) },
            )
        }
        assertOnlyUnrelatedFilesLeft(earlierMlm)
    }

    @Test
    fun aFailedMlmScanLeavesOnlyUnrelatedFiles() = runTest(writing) {
        writeAll(earlierMlm)
        val (data, kinship) = randomMlmDesign(seed = 277, taxa = 60, markers = 120)
        val genotypes = GenotypeMarkerSource.of(data.data)
        // The second trait's second block fails, after the first trait's reports and residuals are written to their
        // temporary files.
        var blocks = 0
        val failing = object : MarkerSource by genotypes {
            override fun scan(
                observationSets: List<IntArray>,
                options: MarkerOptions,
                blockSize: Int,
            ): Sequence<MarkerBlock> = sequence {
                for (block in genotypes.scan(observationSets, options, blockSize)) {
                    if (++blocks == 5) {
                        assertTrue(".run.residuals_y2.txt.part" in names())
                        assertReportPathsAsTheyWere(earlierMlm)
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
        // The earlier reports at the paths this run wrote are as they were, and so are the third trait's residuals.
        assertOnlyUnrelatedFilesLeft(earlierMlm)
    }

    @Test
    fun aRunMovesItsReportsOverEarlierOnesOnlyOnceItHasFinished() = runTest(writing) {
        val (data, kinship) = randomMlmDesign(seed = 277, taxa = 60, markers = 120)
        val compression = MlmCompression.Custom(2.0)
        val options = MlmOptions(compression = compression, blockSize = 40, correction = PValueCorrection.bh)
        // The same run into a directory of its own gives the reports.
        val clean = Path(directory, "clean")
        mlmTable(
            data,
            kinship,
            GenotypeMarkerSource.of(data.data),
            options,
            files = MlmFiles(Path(clean, "run").toString(), AssociationReport.both),
        )
        val reports = tree(clean)
        deleteTree(clean)
        // Five reports and each trait's residuals, the earlier reports' paths among them.
        assertEquals(8, reports.size)
        assertTrue(earlierMlm.keys.all { it in reports })

        writeAll(earlierMlm)
        var checked = 0
        val table = mlmTable(
            data,
            kinship,
            GenotypeMarkerSource.of(data.data),
            options,
            progress = ProgressReporter {
                assertReportPathsAsTheyWere(earlierMlm)
                if (".run.residuals_y3.txt.part" in names()) checked++
            },
            files = MlmFiles(path("run"), AssociationReport.both),
        )
        assertTrue(checked > 0, "no block was checked after the last trait's residuals were written")
        assertEquals(reports.keys.sorted(), table.files.map { Path(it).name }.sorted())
        assertOnlyUnrelatedFilesLeft(reports)
    }

    @Test
    fun aRunRefusedForADuplicatePathLeavesEveryFileAsItWas() = runTest(writing) {
        val data = AssociationData.of(randomGlmDesign(seed = 9, taxa = 40, markers = 20))
        // Earlier reports at every path either run claims.
        val earlier = mapOf(
            "x.txt" to "an earlier x.txt\n",
            "out.tsv.txt" to "an earlier out.tsv.txt\n",
            "out.tsv" to "an earlier out.tsv\n",
            "out.txt" to "an earlier out.txt\n",
        )
        writeAll(earlier)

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

    /** The error of a run with a directory at the report path [name]. */
    private fun aDirectoryAt(name: String) = "Cannot write a report to ${path(name)}, which is a directory"

    @Test
    fun aFailedRunLeavesADirectoryAtOneOfItsPaths() = runTest(writing) {
        writeAll(earlierMlm)
        val (data, kinship) = randomMlmDesign(seed = 277, taxa = 60, markers = 120)
        // The second trait's residuals cannot be moved over a directory, so the run fails as that trait's null model
        // arrives, with the first trait's reports and residuals written to their temporary files.
        val residuals = "run.residuals_y2.txt"
        for (inside in directories) {
            val left = directoryAt(residuals, inside)
            val error = assertFailsWith<IOException> {
                mlmTable(
                    data,
                    kinship,
                    GenotypeMarkerSource.of(data.data),
                    MlmOptions(compression = MlmCompression.Custom(2.0), blockSize = 40),
                    files = MlmFiles(path("run"), AssociationReport.both),
                )
            }
            // The error is the refused path, with no failed delete beside it or in its place.
            assertEquals(aDirectoryAt(residuals), error.message)
            assertEquals(emptyList(), error.suppressedExceptions)
            assertOnlyUnrelatedFilesLeft(earlierMlm + left)
            deleteTree(Path(directory, residuals))
        }
    }

    @Test
    fun aDirectoryAtAReportPathIsRefusedBeforeTheScan() = runTest(writing) {
        writeAll(earlierMlm)
        val (data, kinship) = randomMlmDesign(seed = 277, taxa = 60, markers = 120)
        val genotypes = GenotypeMarkerSource.of(data.data)
        var scanned = false
        val watched = object : MarkerSource by genotypes {
            override fun scan(
                observationSets: List<IntArray>,
                options: MarkerOptions,
                blockSize: Int,
            ): Sequence<MarkerBlock> {
                scanned = true
                return genotypes.scan(observationSets, options, blockSize)
            }
        }
        // The effects' path, the second the stream claims, is a directory, so the run is refused before it creates
        // any file, the statistics' temporary file included.
        val effects = "run.mlm_effects.txt"
        for (inside in directories) {
            val left = directoryAt(effects, inside)
            val error = assertFailsWith<IOException> {
                mlmTable(data, kinship, watched, MlmOptions(), files = MlmFiles(path("run"), AssociationReport.both))
            }
            assertEquals(aDirectoryAt(effects), error.message)
            assertEquals(emptyList(), error.suppressedExceptions)
            assertFalse(scanned, "the run scanned the markers before it was refused")
            assertOnlyUnrelatedFilesLeft(earlierMlm + left)
            deleteTree(Path(directory, effects))
        }
    }

    @Test
    fun aDirectoryMadeAtAReportPathDuringTheRunIsRefusedBeforeAnyReportMoves() {
        val earlier = mapOf("a.txt" to "an earlier a.txt\n")
        writeAll(earlier)
        val opened = OpenedFiles()
        opened.open(path("a.txt"), "a\n")
        opened.open(path("b.txt"), "b\n")
        opened.create()
        opened.writeWhole(path("c.txt")) { it.append("whole\n") }
        val left = directoryAt("b.txt", emptyMap())

        val error = assertFailsWith<IOException> { opened.finish(header = { null }) }
        assertEquals(aDirectoryAt("b.txt"), error.message)
        assertReportPathsAsTheyWere(earlier + left)
        opened.discard()
        assertOnlyUnrelatedFilesLeft(earlier + left)
    }

    @Test
    fun aFailedMoveNamesItsReportAndTheReportsMovedBeforeItStay() {
        val earlier = mapOf("b.txt" to "an earlier b.txt\n", "c.txt" to "an earlier c.txt\n")
        writeAll(earlier)
        val opened = OpenedFiles(
            move = { from, to ->
                if (to.toString() == path("b.txt")) throw IOException("the disk is gone")
                SystemFileSystem.atomicMove(from, to)
            },
        )
        val reports = listOf("a.txt", "b.txt", "c.txt").map { opened.open(path(it), "$it\n") }
        opened.create()
        for (report in reports) report.write(1, "spilled\n")
        opened.writeWhole(path("d.txt")) { it.append("whole\n") }

        val error = assertFailsWith<IOException> { opened.finish(header = { null }) }
        assertEquals("Cannot move the finished report to ${path("b.txt")}: the disk is gone", error.message)
        assertEquals("the disk is gone", error.cause?.message)
        // a.txt moved before b.txt failed, so it stays; cleanup deletes the temporary files of b.txt, c.txt, and d.txt.
        opened.discard()
        assertOnlyUnrelatedFilesLeft(earlier + ("a.txt" to "a.txt\nspilled\n"))
    }

    @Test
    fun aRunBesideFilesNamedLikeItsOwnHiddenFilesWritesTheSameReports() = runTest(writing) {
        val data = AssociationData.of(randomGlmDesign(seed = 9, taxa = 40, markers = 200))
        val source = GenotypeMarkerSource.of(data.data)
        val options = GlmOptions(blockSize = 20, correction = PValueCorrection.bh)
        // The same run into a directory of its own, where every temporary and spill file has its first name.
        val clean = Path(directory, "clean")
        fun inClean(name: String) = Path(clean, name).toString()
        glmTable(data, source, options, files = GlmFiles(inClean("sites"), inClean("alleles"), AssociationReport.both))
        val reports = tree(clean)
        assertEquals(listOf("alleles.tsv", "alleles.txt", "sites.tsv", "sites.txt"), reports.keys.sorted())

        // Here the run replaces the earlier reports at its paths once it has finished.
        writeAll(earlierGlm)
        glmTable(data, source, options, files = GlmFiles(path("sites"), path("alleles"), AssociationReport.both))
        assertOnlyUnrelatedFilesLeft(reports + mapOf("clean/" to "") + reports.mapKeys { "clean/${it.key}" })
    }

    @Test
    fun cleanupGoesOnWhenADeleteFailsAndThrowsTheRunsError() {
        val undeletable = setOf(path(".b.txt.part"), path(".d.txt.part"))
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
        assertEquals(listOf(".a.txt.part", ".b.txt.part", ".c.txt.part", ".d.txt.part", ".e.txt.part"), temporaries())

        // Every file but the two that cannot be deleted is gone, and the run's own error is what is thrown.
        val failure = IllegalStateException("the run failed")
        val thrown = assertFailsWith<IllegalStateException> { rethrowAfterDiscard(failure) { opened.discard() } }
        assertSame(failure, thrown)
        val delete = thrown.suppressedExceptions.single()
        assertEquals("cannot delete ${path(".b.txt.part")}", delete.message)
        assertEquals(listOf("cannot delete ${path(".d.txt.part")}"), delete.suppressedExceptions.map { it.message })
        assertOnlyUnrelatedFilesLeft(mapOf(".b.txt.part" to "b\n", ".d.txt.part" to "whole\n"))
    }

    private companion object {
        /** A spill file's name: `.<report>.<segment>.part`, or `-2`, `-3`, and so on before `.part`. */
        val SPILL = Regex("""\..+\.\d+(-\d+)?\.part""")
    }
}

/**
 * [AssociationReportCleanupTest] with a report writer beside each scan (tassel-6#280): the platform's where it has one,
 * the JVM's I/O pool, and `Dispatchers.Default` on the others, so wasmJs and Native take the overlapped path as well.
 */
class OverlappedAssociationReportCleanupTest : AssociationReportCleanupTest() {
    override val writer = WatchedDispatcher(reportWriterDispatcher() ?: Dispatchers.Default)
}
