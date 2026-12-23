package net.maizegenetics.tassel.association

import kotlinx.coroutines.test.runTest
import kotlinx.io.Buffer
import kotlinx.io.buffered
import kotlinx.io.files.Path
import kotlinx.io.files.SystemFileSystem
import kotlinx.io.files.SystemTemporaryDirectory
import kotlinx.io.readString
import net.maizegenetics.tassel.dataset.DataSet
import net.maizegenetics.tassel.io.HapMap
import net.maizegenetics.tassel.ops.InvalidParametersException
import net.maizegenetics.tassel.ops.ProgressReporter
import net.maizegenetics.tassel.ops.TasselOperations
import net.maizegenetics.tassel.phenotype.PhenotypeFiles
import net.maizegenetics.tassel.testing.SuspendLazy
import net.maizegenetics.tassel.testing.TestData
import net.maizegenetics.tassel.testing.assertMatchesGolden
import kotlin.random.Random
import kotlin.test.AfterTest
import kotlin.test.Test
import kotlin.test.assertContains
import kotlin.test.assertEquals
import kotlin.test.assertFailsWith
import kotlin.test.assertFalse
import kotlin.test.assertNull
import kotlin.test.assertTrue

/**
 * The `fast-association` operation (#246): its TASSEL 5 parameters, its compact report against the #244 synthetic
 * goldens, and `writeToFile`, which streams the report as the scan runs, holding one chunk of rows at a time, and
 * writes at full precision what the in-memory table would.
 */
class FastAssociationOperationTest {
    private companion object {
        val genotypes = SuspendLazy { HapMap.read(buffer(TestData.readText("association/glm_synthetic.hmp.txt"))) }
        val traits = SuspendLazy { phenotype(TestData.readText("association/fast_synthetic_traits.txt")) }

        const val HEADER = "Trait\tMarker\tChr\tPos\tdf\tr2\tp\n"

        /** The synthetic goldens' 8 tested markers (2 of the 10 are invariant), times 3 traits. */
        const val PAIRS = 24

        fun buffer(text: String) = Buffer().also { it.write(text.encodeToByteArray()) }

        suspend fun phenotype(text: String) = PhenotypeFiles.read(buffer(text)).table

        /** The synthetic traits and `flat`, a trait with no variation. */
        val flat = SuspendLazy {
            val lines = TestData.readText("association/fast_synthetic_traits.txt").trimEnd('\n').split('\n')
            phenotype(
                lines.mapIndexed { i, line ->
                    line + when (i) {
                        0 -> ""
                        1 -> "\tdata"
                        2 -> "\tflat"
                        else -> "\t1.5"
                    }
                }.joinToString("\n", postfix = "\n"),
            )
        }
    }

    private val directory = Path(SystemTemporaryDirectory, "tassel-246-${Random.nextLong().toULong()}")

    @AfterTest
    fun deleteDirectory() {
        if (!SystemFileSystem.exists(directory)) return
        SystemFileSystem.list(directory).forEach { SystemFileSystem.delete(it) }
        SystemFileSystem.delete(directory)
    }

    private fun path(name: String) = Path(directory, name).toString()

    private fun read(name: String): String = SystemFileSystem.source(Path(name)).buffered().use { it.readString() }

    private fun left(): List<String> {
        if (!SystemFileSystem.exists(directory)) return emptyList()
        return SystemFileSystem.list(directory).map { it.name }.sorted()
    }

    private suspend fun run(vararg values: Pair<String, Any?>, input: DataSet? = null): AssociationTable =
        fastAssociationOperation.run(
            input ?: DataSet.of(genotypes(), traits()),
            fastAssociationOperation.bind(mapOf(*values)),
        )

    /** The one report a front end writes for [table]. */
    private fun written(table: AssociationTable) = buildString { table.reportParts().single().write(this) }

    @Test
    fun theSpecIsTassel5sPlugin() {
        val operation = fastAssociationOperation
        assertEquals("fast-association", operation.id)
        assertEquals("FastMultithreadedAssociationPlugin", operation.legacyPlugin)
        assertEquals(DataSet::class, operation.inputType)
        assertEquals(AssociationTable::class, operation.outputType)
        val legacy = mapOf(
            "maxP" to "MaxPValue",
            "writeToFile" to "writeToFile",
            "outputFile" to "outputFile",
            "maxThreads" to "maxThreads",
        )
        legacy.forEach { (name, tassel5) -> assertEquals(name, operation.parameterByLegacyName(tassel5)?.name) }
        assertNull(operation.parameterByLegacyName("genotypeComponent"), "declared by TASSEL 5 and never read")
        assertEquals(0.001, operation.parameter("maxP")?.default)
        // The first release's model stays the default (#248); EqtlAssociationPlugin's addOnly is not a legacy name.
        assertEquals(MarkerEncoding.additive, operation.parameter("encoding")?.default)
        assertNull(operation.parameterByLegacyName("addOnly"))
        assertEquals(MissingGenotypes.imputeMean, operation.parameter("missingGenotypes")?.default)
        assertEquals(false, operation.parameter("writeToFile")?.default)
        assertNull(operation.parameter("maxThreads")?.default)

        val registry = TasselOperations.registry
        assertEquals(operation, registry["fast-association"])
        assertEquals(operation, registry.byLegacyPlugin("FastMultithreadedAssociationPlugin"))
    }

    @Test
    fun theResultIsTassel5sCompactReport() = runTest {
        val all = run("maxP" to 1.0)
        val part = all.reportParts().single()
        assertEquals("fast_association", part.name)
        assertEquals(".txt", part.extension)
        assertMatchesGolden("golden/fast-association-synthetic/intersect.max-p-1.txt", written(all))
        assertMatchesGolden("golden/fast-association-synthetic/intersect.default.txt", written(run()))

        // The rows a front end shows are the rows it writes.
        val lines = written(all).trimEnd('\n').split('\n').map { it.split('\t') }
        assertEquals(lines.first(), part.table.columnNames)
        assertEquals(lines.drop(1), (0 until part.table.rowCount).map { part.table.cells(it) })
        assertEquals(PAIRS, part.table.rowCount)

        assertEquals(FAST_ASSOCIATION, all.provenance.operation)
        assertEquals("1.0", all.provenance.parameters["maxP"])
        assertEquals("imputeMean", all.provenance.parameters["missingGenotypes"])
        assertEquals(emptyList(), all.warnings)
    }

    @Test
    fun writeToFileStreamsTheInMemoryReportAtFullPrecision() = runTest {
        val memory = run("maxP" to 1.0)
        val streamed = run("maxP" to 1.0, "writeToFile" to true, "outputFile" to path("scan"))

        assertEquals(listOf(path("scan.txt")), streamed.files)
        assertEquals(listOf("scan.txt"), left())
        val text = read(path("scan.txt"))
        assertEquals(buildString { memory.writeFastAssociation(this, NumberForm.Full) }, text)
        assertMatchesGolden("golden/fast-association-synthetic/intersect.max-p-1.full.txt", text)

        // The table keeps the counts and the provenance, and none of the rows, so no front end writes them again.
        assertEquals(0, streamed.size)
        assertEquals(memory.summary, streamed.summary)
        assertEquals(memory.provenance.excludedMarkers, streamed.provenance.excludedMarkers)
        assertEquals(emptyList(), streamed.reportParts())
        assertEquals(emptyList(), streamed.warnings)
    }

    /**
     * `encoding = additiveDominance` (#248) through the operation: the rounded report is TASSEL 5's EqtlAssociationPlugin
     * report, and the streamed one holds the same rows at full precision, which match its full golden once departure F1
     * (the df of a 2-df test) is set aside.
     */
    @Test
    fun additiveDominanceStreamsTheRowsItHoldsInMemory() = runTest {
        val encoding = "encoding" to MarkerEncoding.additiveDominance
        val memory = run("maxP" to 1.0, encoding)
        assertMatchesGolden("golden/fast-association-dominance-synthetic/intersect.max-p-1.txt", written(memory))
        assertMatchesGolden("golden/fast-association-dominance-synthetic/intersect.default.txt", written(run(encoding)))
        assertEquals("additiveDominance", memory.provenance.parameters["encoding"])
        assertEquals(setOf(1.0, 2.0), memory.records.map { it.numeratorDf }.toSet())

        val streamed = run("maxP" to 1.0, encoding, "writeToFile" to true, "outputFile" to path("dominance"))
        val text = read(path("dominance.txt"))
        assertEquals(buildString { memory.writeFastAssociation(this, NumberForm.Full) }, text)
        FastAssociationDepartures.assertFullMatches(
            "golden/fast-association-dominance-synthetic/intersect.max-p-1.full.txt",
            text,
        )
        assertEquals(0, streamed.size)
        assertEquals(memory.summary, streamed.summary)
        assertEquals(memory.provenance.model, streamed.provenance.model)
    }

    @Test
    fun aStreamHoldsOneChunkOfRowsAtATime() = runTest {
        val input = FastAssociationData.of(DataSet.of(genotypes(), traits()))
        val unfiltered = FastAssociationOptions(maxP = 1.0)
        val table = fastAssociationTable(input, unfiltered)
        val expected = buildString { table.writeFastAssociation(this, NumberForm.Full) }
        // 3 traits: runs of max(chunkRecords / 3, workers) markers.
        for ((chunkRecords, workers, bound) in listOf(Triple(4, 1, 3), Triple(4, 2, 6), Triple(9, 2, 9))) {
            val name = path("chunks-$chunkRecords-$workers")
            val temporary = path(".chunks-$chunkRecords-$workers.txt.part")
            val stream = FastAssociationReportStream.open(FastAssociationFiles(name))
            var rows = 0
            var chunks = 0
            var largest = 0
            val sink = object : AssociationSink {
                override suspend fun accept(chunk: AssociationChunk) {
                    stream.accept(chunk)
                    rows += chunk.records.size
                    chunks++
                    largest = maxOf(largest, chunk.records.size)
                    // Every row accepted so far is in the report's temporary file, so nothing is held after a
                    // chunk; the report's own path has nothing until the stream finishes (tassel-6#308).
                    assertEquals(1 + rows, read(temporary).count { it == '\n' }, "after chunk $chunks")
                    assertFalse(SystemFileSystem.exists(Path("$name.txt")))
                }
            }
            fastAssociation(input, unfiltered.copy(chunkRecords = chunkRecords), sink, workers = workers)
            stream.finish(AnalysisProvenance(FAST_ASSOCIATION), testing = null)
            assertTrue(largest <= bound, "chunkRecords $chunkRecords, $workers workers: a chunk of $largest records")
            assertTrue(chunks > 1)
            assertEquals(PAIRS, rows)
            assertEquals(expected, read("$name.txt"))
        }
    }

    @Test
    fun aThresholdThatKeepsNothingStillWritesTheHeader() = runTest {
        // The smallest p of the synthetic scan is about 2.7e-12.
        val memory = run("maxP" to 1e-30)
        assertEquals(0, memory.size)
        assertEquals(HEADER, written(memory))
        assertEquals(0, memory.reportParts().single().table.rowCount)

        val streamed = run("maxP" to 1e-30, "writeToFile" to true, "outputFile" to path("none.txt"))
        assertEquals(listOf(path("none.txt")), streamed.files)
        assertEquals(HEADER, read(path("none.txt")))
    }

    /**
     * `maxP` is recorded in Java's spelling on every platform, by the operation and by the kernel called directly;
     * Kotlin/Wasm's own is `0.000001` (tassel-6#303).
     */
    @Test
    fun maxPIsRecordedAsJavaWritesIt() = runTest {
        assertEquals("1.0E-30", run("maxP" to 1e-30).provenance.parameters["maxP"])
        val input = FastAssociationData.of(DataSet.of(genotypes(), traits()))
        val direct = fastAssociationTable(input, FastAssociationOptions(maxP = 1e-6))
        assertEquals("1.0E-6", direct.provenance.parameters["maxP"])
    }

    @Test
    fun theParametersAreChecked() = runTest {
        val noFile = assertFailsWith<IllegalArgumentException> { run("writeToFile" to true) }
        assertContains(noFile.message.orEmpty(), "writeToFile writes the results to outputFile; give it")

        val drop = assertFailsWith<IllegalArgumentException> { run("missingGenotypes" to "drop") }
        assertContains(drop.message.orEmpty(), "use glm with encoding = additive")

        assertFailsWith<InvalidParametersException> { fastAssociationOperation.bind(mapOf("maxP" to 1.5)) }
        assertFailsWith<InvalidParametersException> { fastAssociationOperation.bind(mapOf("maxThreads" to 0)) }

        // Without writeToFile, TASSEL 5 ignores outputFile; so does TASSEL 6, and says so.
        val ignored = run("maxP" to 1.0, "outputFile" to path("ignored"))
        val warning = "fast-association: outputFile is written only with writeToFile, as in TASSEL 5; nothing was " +
            "written there"
        assertEquals(listOf(warning), ignored.warnings)
        assertEquals(emptyList(), left())
        assertEquals(PAIRS, ignored.size)

        // The workers do not change the result.
        assertEquals(ignored.records.toList(), run("maxP" to 1.0, "maxThreads" to 1).records.toList())
    }

    /** Neither marker model tests replicated taxa or an incomplete phenotype, and a refused run writes no report (#283). */
    @Test
    fun bothMarkerModelsRefuseReplicatesAndMissingValues() = runTest {
        val lines = TestData.readText("association/fast_synthetic_traits.txt").trimEnd('\n').split('\n')
        val incomplete = lines.take(3) + lines[3].replace("16.166", "NaN") + lines.drop(4)
        val cases = mapOf(
            "taxon 'S01' has 2 observations" to lines + lines[3],
            "There is missing data in the phenotype y1 (1 of 36 observations" to incomplete,
        )
        for ((message, rows) in cases) {
            val input = DataSet.of(genotypes(), phenotype(rows.joinToString("\n", postfix = "\n")))
            for (encoding in listOf("additive", "additiveDominance")) {
                val error = assertFailsWith<IllegalArgumentException>("$encoding: $message") {
                    run("encoding" to encoding, "writeToFile" to true, "outputFile" to path("refused"), input = input)
                }
                assertContains(error.message.orEmpty(), message)
                assertEquals(emptyList(), left())
            }
        }
    }

    @Test
    fun aTraitWithNoVariationIsLeftOutOfTheStreamWithAWarning() = runTest {
        val streamed = run(
            "maxP" to 1.0,
            "writeToFile" to true,
            "outputFile" to path("flat"),
            input = DataSet.of(genotypes(), flat()),
        )
        val withoutFlat = buildString { run("maxP" to 1.0).writeFastAssociation(this, NumberForm.Full) }
        assertEquals(withoutFlat, read(path("flat.txt")))
        val warning = "fast-association: 1 trait has no variation left once the mean, factors, and covariates are " +
            "fitted, and was not tested: flat"
        assertEquals(listOf(warning), streamed.warnings)
    }

    @Test
    fun aFailedScanLeavesNoFile() = runTest {
        // A scan that fails once the report's temporary file has rows deletes it, and never writes the report.
        val input = FastAssociationData.of(DataSet.of(genotypes(), traits()))
        var rowsWritten = 0
        val failing = ProgressReporter { progress ->
            if (progress.completed > 0) {
                assertFalse(SystemFileSystem.exists(Path(path("failed.txt"))))
                rowsWritten = read(path(".failed.txt.part")).count { it == '\n' } - 1
                error("stopped")
            }
        }
        val stopped = assertFailsWith<IllegalStateException> {
            fastAssociationTable(
                input,
                FastAssociationOptions(maxP = 1.0),
                progress = failing,
                files = FastAssociationFiles(path("failed")),
            )
        }
        assertEquals("stopped", stopped.message)
        assertEquals(PAIRS, rowsWritten)
        assertEquals(emptyList(), left())

        // A run refused when the base model is fitted, here because no trait varies, opens no file.
        val refused = assertFailsWith<IllegalArgumentException> {
            run(
                "traits" to listOf("flat"),
                "writeToFile" to true,
                "outputFile" to path("refused"),
                input = DataSet.of(genotypes(), flat()),
            )
        }
        assertContains(refused.message.orEmpty(), "has no trait to test: flat has no variation left")
        assertEquals(emptyList(), left())
    }
}
