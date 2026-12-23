package net.maizegenetics.tassel.association

import kotlinx.coroutines.test.runTest
import kotlinx.io.buffered
import kotlinx.io.files.Path
import kotlinx.io.files.SystemFileSystem
import kotlinx.io.files.SystemTemporaryDirectory
import kotlinx.io.readString
import net.maizegenetics.tassel.dataset.DataSet
import net.maizegenetics.tassel.filter.SiteFilter
import net.maizegenetics.tassel.filter.filterSites
import net.maizegenetics.tassel.genotype.GenotypeTable
import net.maizegenetics.tassel.io.systemFileSystemAvailable
import net.maizegenetics.tassel.stats.PValueCorrection
import net.maizegenetics.tassel.stats.mixed.MixedModelInputs
import net.maizegenetics.tassel.stats.mixed.NullModelOptions
import net.maizegenetics.tassel.testing.SuspendLazy
import kotlin.random.Random
import kotlin.test.AfterTest
import kotlin.test.Test
import kotlin.test.assertContains
import kotlin.test.assertEquals
import kotlin.test.assertFailsWith
import kotlin.test.assertFalse
import kotlin.test.assertTrue
import kotlin.time.Duration.Companion.minutes

/**
 * Reports streamed to files as the scan runs (tassel-6#209): byte for byte what the in-memory writers write from the
 * same run, on the tutorial, with a table that keeps none of their rows; and no files left behind by a failed run.
 *
 * Every case runs with the reports written on the scan's coroutine ([ReportWriting.synchronous]), and again in
 * [OverlappedAssociationFilesTest] with a report writer beside the scan (tassel-6#280), which writes the same bytes.
 */
open class AssociationFilesTest {
    /** How the runs here write their reports. */
    internal open val writing: ReportWriting = ReportWriting.synchronous

    private companion object {
        /** Two tutorial scans of 3 traits per test; a hosted native runner needs time. */
        val HEAVY = 10.minutes

        val tutorial = SuspendLazy { MixedModelInputs.hapmap("tutorial/mdp_genotype.hmp.txt") }
        val chr9and10Maf = SuspendLazy { filterSites(MixedModelInputs.chr9and10(), SiteFilter(minMaf = 0.05)) }
    }

    private val directory = Path(SystemTemporaryDirectory, "tassel-209-${Random.nextLong().toULong()}")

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

    private suspend fun tutorialData(genotypes: SuspendLazy<GenotypeTable>) = AssociationData.of(
        DataSet.of(genotypes(), MixedModelInputs.traits(), MixedModelInputs.structure()),
        MixedModelInputs.tutorialSpec,
    )

    @Test
    fun streamedGlmReportsAreTheInMemoryReports() = runTest(writing, timeout = HEAVY) {
        val data = tutorialData(tutorial)
        val source = GenotypeMarkerSource.of(data.data)
        // Small blocks, so every report is many chunks and the second and third traits go through spill files. BH puts
        // adjusted p-values in the modern statistics, which the stream fills in at the end (tassel-6#207).
        val options = GlmOptions(appendAddDom = true, blockSize = 200, correction = PValueCorrection.bh)
        val parameters = mapOf("report" to "both", "appendAddDom" to "true")
        val memory = glmTable(data, source, options, parameters)
        val files = GlmFiles(path("sites"), path("alleles.TXT"), AssociationReport.both)
        val streamed = glmTable(data, source, options, parameters, files = files)

        val expected = listOf(path("sites.txt"), path("sites.tsv"), path("alleles.TXT"), path("alleles.tsv"))
        assertEquals(expected, streamed.files)
        assertEquals(expected.map { Path(it).name }.sorted(), left())
        assertEquals(
            buildString {
                memory.writeGlmStatistics(this, GlmLayout.Genotype, NumberForm.Full, appendAddDom = true)
            },
            read(path("sites.txt")),
        )
        assertEquals(buildString { memory.writeModernStatistics(this) }, read(path("sites.tsv")))
        assertEquals(
            buildString { memory.writeGlmEffects(this, GlmLayout.Genotype, NumberForm.Full) },
            read(path("alleles.TXT")),
        )
        assertEquals(buildString { memory.writeModernEffects(this) }, read(path("alleles.tsv")))
        assertTrue(memory.size > 9000 && memory.effectCount > 0, "the tutorial is tested: ${memory.size} records")
        assertTrue(memory.records.count { it.log10PAdjusted.isFinite() } > 9000, "BH adjusts the tutorial's tests")
        assertEquals(3, memory.summary.inflation.size)

        // The table keeps the counts and the provenance, not the rows.
        assertEquals(0, streamed.size)
        assertEquals(0, streamed.effectCount)
        assertEquals(memory.summary, streamed.summary)
        assertEquals(memory.provenance, streamed.provenance)
        assertEquals(memory.traits, streamed.traits)
    }

    @Test
    fun streamedGlmStatisticsHavePermPAndTheMaxPFilter() = runTest(writing, timeout = HEAVY) {
        val data = tutorialData(chr9and10Maf)
        val source = GenotypeMarkerSource.of(data.data)
        val options = GlmOptions(maxP = 0.05, blockSize = 100)
        val permutation = PermutationOptions(5, seed = 209)
        val memory = glmTable(data, source, options, permutation = permutation)
        val streamed = glmTable(data, source, options, permutation = permutation, files = GlmFiles(path("s.txt")))

        assertEquals(listOf(path("s.txt")), streamed.files)
        val stats = read(path("s.txt"))
        assertEquals(
            buildString { memory.writeGlmStatistics(this, GlmLayout.Genotype, NumberForm.Full, permutations = true) },
            stats,
        )
        assertTrue(stats.lineSequence().first().contains("\tperm_p\t"))
        assertTrue(stats.lines().size in 3 until memory.summary.records.toInt(), "maxP kept ${stats.lines().size} rows")
        // Only the statistics were streamed, so the table keeps the effects, which a front end writes.
        assertEquals(0, streamed.size)
        assertEquals(memory.effectCount, streamed.effectCount)
        assertEquals(
            buildString { memory.writeGlmEffects(this) },
            buildString { streamed.writeGlmEffects(this) },
        )
    }

    @Test
    fun streamedMlmReportsAreTheInMemoryReports() = runTest(writing, timeout = HEAVY) {
        val data = tutorialData(chr9and10Maf)
        val kinship = MixedModelInputs.tutorialKinship()
        val source = GenotypeMarkerSource.of(data.data)
        val options = MlmOptions(
            nullModel = NullModelOptions(kinshipTolerance = MixedModelInputs.TUTORIAL_KINSHIP_TOLERANCE),
            compression = MlmCompression.Custom(2.0),
            maxP = 0.5,
            blockSize = 100,
            correction = PValueCorrection.bonferroni,
        )
        val parameters = mapOf("report" to "both", "compression" to "Custom")
        val memory = mlmTable(data, kinship, source, options, parameters)
        val files = MlmFiles(path("run.txt"), AssociationReport.both)
        val streamed = mlmTable(data, kinship, source, options, parameters, files = files)

        val residuals = memory.mlmResiduals()
        assertEquals(3, residuals.size)
        val names = listOf(
            "run.mlm_statistics.txt",
            "run.mlm_effects.txt",
            "run.mlm_compression.txt",
            "run.association.tsv",
            "run.association_effects.tsv",
            "run.residuals_EarHT.txt",
            "run.residuals_dpoll.txt",
            "run.residuals_EarDia.txt",
        )
        assertEquals(names.map { path(it) }, streamed.files)
        assertEquals(names.sorted(), left())
        assertEquals(buildString { memory.writeMlmStatistics(this, NumberForm.Full) }, read(path(names[0])))
        assertEquals(buildString { memory.writeMlmEffects(this, NumberForm.Full) }, read(path(names[1])))
        assertEquals(buildString { memory.writeMlmCompression(this, NumberForm.Full) }, read(path(names[2])))
        assertEquals(buildString { memory.writeModernStatistics(this) }, read(path(names[3])))
        assertEquals(buildString { memory.writeModernEffects(this) }, read(path(names[4])))
        residuals.forEachIndexed { i, phenotype ->
            assertEquals(buildString { phenotype.writeDelimited(this) }, read(path(names[5 + i])))
        }
        assertTrue(memory.size > 1000, "the tutorial is tested: ${memory.size} records")
        assertTrue(memory.records.any { it.log10PAdjusted < 0.0 }, "Bonferroni adjusts the MLM tests")

        assertEquals(0, streamed.size)
        assertEquals(0, streamed.effectCount)
        assertEquals(memory.summary, streamed.summary)
        assertEquals(memory.provenance, streamed.provenance)
        assertEquals(memory.mixedModels.map { it.trait }, streamed.mixedModels.map { it.trait })
    }

    /** A marker that fits its trait exactly has adjusted cells in a streamed report too, `0.0` and `-Infinity` (#324). */
    @Test
    fun streamedExactFitsHaveTheInMemoryAdjustedCells() = runTest(writing) {
        val data = AssociationData.of(exactFitDesign())
        val source = GenotypeMarkerSource.of(data.data)
        for (correction in listOf(PValueCorrection.bh, PValueCorrection.bonferroni)) {
            val options = GlmOptions(correction = correction, blockSize = 4)
            val parameters = mapOf("report" to "modern", "correction" to correction.name)
            val memory = glmTable(data, source, options, parameters)
            val files = GlmFiles(path("exact-$correction"), report = AssociationReport.modern)
            val streamed = glmTable(data, source, options, parameters, files = files)
            assertEquals(memory.summary, streamed.summary)
            val written = read(streamed.files.single())
            assertEquals(buildString { memory.writeModernStatistics(this) }, written)
            val adjusted = MODERN_COLUMNS.indexOf("p_adjusted")
            val zeros = written.lines().map { it.split('\t') }.filter { it.getOrNull(adjusted) == "0.0" }
            assertTrue(zeros.size >= 3, "$correction: ${zeros.size} exact fits")
            assertTrue(zeros.all { it[adjusted + 1] == "-Infinity" }, "$correction")
        }
    }

    @Test
    fun aStreamedTableDoesNotGrowWithTheMarkers() = runTest(writing) {
        suspend fun bytes(markers: Int, name: String): Long {
            val data = AssociationData.of(randomGlmDesign(seed = 9, taxa = 60, markers = markers))
            val table = glmTable(
                data,
                GenotypeMarkerSource.of(data.data),
                GlmOptions(blockSize = 50),
                mapOf("report" to "both"),
                files = GlmFiles(path("$name-s"), path("$name-a"), AssociationReport.both),
            )
            assertEquals(0, table.size)
            assertEquals(0, table.effectCount)
            assertTrue(table.summary.records >= 3L * markers)
            return table.estimatedBytes
        }
        assertEquals(bytes(100, "small"), bytes(2000, "large"))
    }

    @Test
    fun aFailedRunLeavesNoFiles() = runTest(writing) {
        val data = AssociationData.of(randomGlmDesign(seed = 9, taxa = 40, markers = 200))
        val failing = object : MarkerSource by GenotypeMarkerSource.of(data.data) {
            override fun scan(
                observationSets: List<IntArray>,
                options: MarkerOptions,
                blockSize: Int,
            ): Sequence<MarkerBlock> {
                val blocks = GenotypeMarkerSource.of(data.data).scan(observationSets, options, blockSize)
                return sequence {
                    var count = 0
                    for (block in blocks) {
                        if (++count == 3) error("the genotype file ended early")
                        yield(block)
                    }
                }
            }
        }
        val message = assertFailsWith<IllegalStateException> {
            glmTable(
                data,
                failing,
                GlmOptions(blockSize = 20),
                files = GlmFiles(path("s"), path("a"), AssociationReport.both),
            )
        }.message
        assertEquals("the genotype file ended early", message)
        assertEquals(emptyList(), left())
    }

    @Test
    fun twoReportsCannotShareAFile() = runTest(writing) {
        val data = AssociationData.of(randomGlmDesign(seed = 9, taxa = 40, markers = 20))
        val message = assertFailsWith<IllegalArgumentException> {
            glmTable(
                data,
                GenotypeMarkerSource.of(data.data),
                files = GlmFiles(path("out.tsv"), path("out"), AssociationReport.both),
            )
        }.message.orEmpty()
        assertContains(message, "Two reports would be written to ${path("out.tsv")}")
        assertEquals(emptyList(), left())
    }

    @Test
    fun filesAreNamedAsTassel5AndTheCommandLineNameThem() {
        assertEquals("s.txt", withTxt("s"))
        assertEquals("s.TXT", withTxt("s.TXT"))
        assertEquals("s.tsv.txt", withTxt("s.tsv"))
        assertEquals("s.tsv", besideTsv("s.txt"))
        assertEquals("s.tsv", besideTsv("s.TSV"))
        assertEquals("s.csv.tsv", besideTsv("s.csv"))
        val both = setOf(".txt", ".tsv")
        assertEquals("run.mlm_statistics.txt", partPath("run", "mlm_statistics", ".txt", both))
        assertEquals("run.mlm_statistics.txt", partPath("run.txt", "mlm_statistics", ".txt", both))
        assertEquals("run.association.tsv", partPath("run.txt", "association", ".tsv", both))
        assertEquals("run.TXT.mlm_statistics.txt", partPath("run.TXT", "mlm_statistics", ".txt", both))
        assertEquals("run.txt.association.tsv", partPath("run.txt", "association", ".tsv", setOf(".tsv")))
    }

    @Test
    fun theOperationsCheckTheirFileParameters() = runTest(writing) {
        // Every test target has a file system: JVM, Native, and Node. A web browser does not.
        assertTrue(systemFileSystemAvailable())
        assertContains(streamingNeedsFiles("glm: saveToFile"), "a web browser has no file system")
        val set = randomGlmDesign(seed = 9, taxa = 40, markers = 20)
        val message = assertFailsWith<IllegalArgumentException> {
            glmOperation.run(set, glmOperation.bind(mapOf("saveToFile" to true)))
        }.message.orEmpty()
        assertContains(message, "give at least one of them")

        val table = glmOperation.run(
            set,
            glmOperation.bind(mapOf("saveToFile" to true, "siteFile" to path("stats"), "report" to "both")),
        )
        assertEquals(listOf(path("stats.txt"), path("stats.tsv")), table.files)
        assertEquals(listOf("glm_genotypes", "association_effects"), table.reportParts().map { it.name })
        assertFalse(table.warnings.any { "saveToFile" in it })
    }
}

/** [AssociationFilesTest] with a report writer beside each scan (tassel-6#280). */
class OverlappedAssociationFilesTest : AssociationFilesTest() {
    override val writing: ReportWriting = overlappedWriting
}
