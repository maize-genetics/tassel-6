package net.maizegenetics.tassel.association

import kotlinx.coroutines.test.runTest
import kotlinx.io.buffered
import kotlinx.io.files.Path
import kotlinx.io.files.SystemFileSystem
import kotlinx.io.files.SystemTemporaryDirectory
import kotlinx.io.readString
import net.maizegenetics.tassel.association.AssociationTestKind.Additive
import net.maizegenetics.tassel.association.AssociationTestKind.Dominance
import net.maizegenetics.tassel.association.AssociationTestKind.Genotype
import net.maizegenetics.tassel.stats.Log10PAdjustment
import net.maizegenetics.tassel.stats.PValueCorrection
import kotlin.math.nextUp
import kotlin.random.Random
import kotlin.test.AfterTest
import kotlin.test.Test
import kotlin.test.assertEquals
import kotlin.test.assertFalse

/**
 * The association report matrix (tassel-6#277): every output contract, written from one small hand-built scan by the
 * in-memory writer in each number form and by the stream that writes it to a file as the scan runs, against bytes
 * pinned here. A change to how a number is spelled, to the order rows are written in, or to a header, changes a byte.
 *
 * The scan has two traits over three markers, interleaved as a kernel sends them, with a tested marker, a skipped one
 * TASSEL 5 reports and one it does not, a failed one TASSEL 5 reports, missing additive and dominance tests, and cells
 * on each side of [NumberForm.Tassel]'s switch to scientific notation (below 0.001 and from 10^6) and of
 * [NumberForm.Full]'s (below 0.001 and from 10^7), with an infinity, a negative zero, and `NaN`. [NumberForm.Tassel],
 * TASSEL 5's `-export`, which a front end writes, puts every negative number in scientific notation, as TASSEL 5's
 * `DoubleFormat` does. The streams write [NumberForm.Full], as TASSEL 5's `saveToFile`, `-mlmOutputFile`, and
 * `writeToFile` do. The modern reports have one spelling: every digit, and an empty cell for `NaN`.
 *
 * Genuinely variable metadata: the modern reports' `##tassel_version=` line, the build's version (here `test`), and on
 * the command line the `##parameter.` lines of the file-path parameters (`siteFile`, `alleleFile`, `outputFile`), which
 * name the files written. Two runs of the same inputs write the same bytes but for those lines
 * (`AssociationReportMatrixCliTest`).
 */
class AssociationReportMatrixTest {
    private val directory = Path(SystemTemporaryDirectory, "tassel-277-${Random.nextLong().toULong()}")

    @AfterTest
    fun deleteDirectory() {
        if (!SystemFileSystem.exists(directory)) return
        SystemFileSystem.list(directory).forEach { SystemFileSystem.delete(it) }
        SystemFileSystem.delete(directory)
    }

    private fun path(name: String) = Path(directory, name).toString()

    private fun read(name: String): String = SystemFileSystem.source(Path(path(name))).buffered().use {
        it.readString()
    }

    private fun left(): List<String> = SystemFileSystem.list(directory).map { it.name }.sorted()

    /**
     * The scan's provenance; its `note` parameter holds a tab and a line break, which a header line cannot. Its
     * permutation thresholds, and an alpha in a key, sit on each side of Java's switch to scientific notation (below
     * 0.001 and from 10^7), where Kotlin/Wasm's `Double.toString` writes `0.0001234` and `10000000.0` (tassel-6#303).
     */
    private val provenance = AnalysisProvenance(
        operation = "glm",
        version = "test",
        parameters = mapOf("report" to "both", "note" to "a\tb\nc"),
        inputs = listOf(AnalysisInput("traits", taxa = 90, markers = 3, observations = 178), AnalysisInput("kinship")),
        model = "trait ~ 1 + marker[genotype]; traits=t1,t2",
        seed = 209,
        permutations = PermutationSummary(
            5,
            mapOf(
                "t1" to mapOf(0.05 to 1.234e-4, 5.0e-4 to 2.5e-7),
                "t2" to mapOf(0.05 to 0.0123, 0.5 to 1.0e7),
            ),
        ),
        excludedObservations = mapOf("t2.missing" to 2),
        excludedMarkers = mapOf("ClassSize" to 1),
        excludedTraits = mapOf(NO_VARIATION to listOf("t3", "t4")),
    )

    private val provenanceLines = text(
        "##tassel_version=test",
        "##operation=glm",
        "##parameter.report=both",
        "##parameter.note=a b c",
        "##input=traits taxa=90 markers=3 observations=178",
        "##input=kinship",
        "##model=trait ~ 1 + marker[genotype]; traits=t1,t2",
        "##seed=209",
        "##permutations=5",
        "##permutation_threshold.t1.0.05=1.234E-4",
        "##permutation_threshold.t1.5.0E-4=2.5E-7",
        "##permutation_threshold.t2.0.05=0.0123",
        "##permutation_threshold.t2.0.5=1.0E7",
        "##excluded_observations.t2.missing=2",
        "##excluded_markers.ClassSize=1",
        "##excluded_traits.NoVariation=t3,t4",
    )

    // ---- The GLM scan ----

    private fun record(trait: String, marker: Int, model: AssociationModel = AssociationModel.Glm) =
        AssociationRecord(trait, marker, MARKERS[marker], CHROMOSOMES[marker], POSITIONS[marker], model = model)

    private fun effect(trait: String, marker: Int, allele: String, observations: Int, estimate: Double) =
        AssociationEffect(
            trait,
            marker,
            MARKERS[marker],
            CHROMOSOMES[marker],
            POSITIONS[marker],
            allele,
            observations,
            estimate,
        )

    private val glmChunks = listOf(
        AssociationChunk(
            0,
            listOf(
                record("t1", 0).copy(
                    observations = 90, minorObs = 12, statistic = 12.5, numeratorDf = 2.0, denominatorDf = 87.0,
                    p = 1.0e-10, log10P = -10.0, rSquared = 0.123456789, markerMeanSquare = 1234567.0,
                    errorMeanSquare = 2.5e-4, modelDf = 4.0, modelMeanSquare = 1.0e7,
                ),
                record("t1", 0).copy(
                    test = Additive,
                    statistic = 3.25,
                    numeratorDf = 1.0,
                    denominatorDf = 87.0,
                    p = 0.1,
                    log10P = -1.0,
                    effect = -0.75,
                ),
                record("t1", 0).copy(
                    test = Dominance,
                    statistic = 0.5,
                    numeratorDf = 1.0,
                    denominatorDf = 87.0,
                    p = 0.01,
                    log10P = -2.0,
                    effect = 0.125,
                ),
                record("t2", 0).copy(
                    observations = 88, minorObs = 30, statistic = 1.5, numeratorDf = 1.0, denominatorDf = 86.0,
                    p = 0.01, log10P = -2.0, rSquared = 0.01, markerMeanSquare = 3.0, errorMeanSquare = 2.0,
                    modelDf = 3.0, modelMeanSquare = 4.0,
                ),
                record("t1", 1).copy(
                    status = AssociationStatus.Skipped,
                    skipReason = SkipReason.Monomorphic,
                    observations = 90,
                    minorObs = 0,
                    numeratorDf = 0.0,
                    denominatorDf = 89.0,
                ),
                record("t2", 1).copy(
                    status = AssociationStatus.Skipped,
                    skipReason = SkipReason.ClassSize,
                    observations = 88,
                    message = "class\tsize\nbelow 5",
                ),
            ),
            listOf(
                effect("t1", 0, "A", 40, 1.5).copy(standardError = 0.25),
                effect("t1", 0, "C", 50, 0.0),
                effect("t2", 0, "A", 38, -2.25e-5),
                effect("t2", 0, "C", 50, 0.0),
            ),
        ),
        AssociationChunk(
            1,
            listOf(
                // The marker explains the trait exactly: F is infinite, and p and its adjusted value are 0 (#324).
                record("t1", 2).copy(
                    observations = 90, minorObs = 5, statistic = Double.POSITIVE_INFINITY, numeratorDf = 1.0,
                    denominatorDf = 85.0, p = 0.0, log10P = Double.NEGATIVE_INFINITY, rSquared = 1.0,
                    markerMeanSquare = 6.0, errorMeanSquare = 0.0, modelDf = 2.0, modelMeanSquare = 7.0,
                ),
                record("t2", 2).copy(
                    status = AssociationStatus.Failed,
                    message = GLM_EXACT_FIT,
                    observations = 88,
                    minorObs = 7,
                ),
            ),
            listOf(effect("t1", 2, "G", 85, 1.0e7), effect("t1", 2, "T", 5, -0.0)),
        ),
    )

    /** Bonferroni over families of 10, so a counted `log10 p` gains exactly 1. */
    private val testing = MultipleTesting(
        PValueCorrection.bonferroni,
        listOf(GenomicInflation("t1", 1, 1.0625), GenomicInflation("t2", 1, 0.5)),
        listOf("t1" to Genotype, "t1" to Additive, "t1" to Dominance, "t2" to Genotype)
            .associate { (trait, test) -> TestFamily(trait, test) to Log10PAdjustment.bonferroni(10) },
    )

    /** The table a collector builds from the scan: the adjusted values filled in, and the lambda GC in the summary. */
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

    private val glmStatisticsTassel = table(
        GLM_STATISTICS_PIN,
        "t1|m1|1|100|12.5|1.0E-10|0.12346|3.25|0.1|0.5|0.01|2|1.2346E6|87|2.5E-4|4|1.0E7|12",
        "t1|m2|1|200|NaN|NaN|NaN|NaN|NaN|NaN|NaN|0|NaN|89|NaN|NaN|NaN|0",
        "t1|m3|2|50|Infinity|0|1|NaN|NaN|NaN|NaN|1|6|85|0|2|7|5",
        "t2|m1|1|100|1.5|0.01|0.01|NaN|NaN|NaN|NaN|1|3|86|2|3|4|30",
        "t2|m3|2|50|NaN|NaN|NaN|NaN|NaN|NaN|NaN|NaN|NaN|NaN|NaN|NaN|NaN|7",
    )

    private val glmStatisticsFull = table(
        GLM_STATISTICS_PIN,
        "t1|m1|1|100|12.5|1.0E-10|0.123456789|3.25|0.1|0.5|0.01|2.0|1234567.0|87.0|2.5E-4|4.0|1.0E7|12",
        "t1|m2|1|200|NaN|NaN|NaN|NaN|NaN|NaN|NaN|0.0|NaN|89.0|NaN|NaN|NaN|0",
        "t1|m3|2|50|Infinity|0.0|1.0|NaN|NaN|NaN|NaN|1.0|6.0|85.0|0.0|2.0|7.0|5",
        "t2|m1|1|100|1.5|0.01|0.01|NaN|NaN|NaN|NaN|1.0|3.0|86.0|2.0|3.0|4.0|30",
        "t2|m3|2|50|NaN|NaN|NaN|NaN|NaN|NaN|NaN|NaN|NaN|NaN|NaN|NaN|NaN|7",
    )

    private val glmEffectsTassel = table(
        "Trait|Marker|Chr|Pos|Obs|Allele|Estimate",
        "t1|m1|1|100|40|A|1.5",
        "t1|m1|1|100|50|C|0",
        "t1|m3|2|50|85|G|1.0E7",
        "t1|m3|2|50|5|T|-0",
        "t2|m1|1|100|38|A|-2.25E-5",
        "t2|m1|1|100|50|C|0",
    )

    private val glmEffectsFull = table(
        "Trait|Marker|Chr|Pos|Obs|Allele|Estimate",
        "t1|m1|1|100|40|A|1.5",
        "t1|m1|1|100|50|C|0.0",
        "t1|m3|2|50|85|G|1.0E7",
        "t1|m3|2|50|5|T|-0.0",
        "t2|m1|1|100|38|A|-2.25E-5",
        "t2|m1|1|100|50|C|0.0",
    )

    /** The modern statistics: rows in the order the scan sent them, not trait by trait. */
    private val glmModernStatistics = text("#schema=association/3") + provenanceLines +
        text("##lambda_gc.t1=1.0625", "##lambda_gc.t2=0.5") + table(
            MODERN_HEADER,
            modern(
                "t1", "0", "m1", "1", "100", "glm", "genotype", "observations" to "90", "minor_obs" to "12",
                "statistic" to "12.5", "df1" to "2.0", "df2" to "87.0", "p" to "1.0E-10", "log10_p" to "-10.0",
                "p_adjusted" to "1.0E-9", "log10_p_adjusted" to "-9.0", "r_squared" to "0.123456789",
                "marker_ms" to "1234567.0", "error_ms" to "2.5E-4", "model_df" to "4.0", "model_ms" to "1.0E7",
            ),
            modern(
                "t1", "0", "m1", "1", "100", "glm", "additive", "effect" to "-0.75", "statistic" to "3.25",
                "df1" to "1.0", "df2" to "87.0", "p" to "0.1", "log10_p" to "-1.0", "p_adjusted" to "1.0",
                "log10_p_adjusted" to "0.0",
            ),
            modern(
                "t1", "0", "m1", "1", "100", "glm", "dominance", "effect" to "0.125", "statistic" to "0.5",
                "df1" to "1.0", "df2" to "87.0", "p" to "0.01", "log10_p" to "-2.0", "p_adjusted" to "0.1",
                "log10_p_adjusted" to "-1.0",
            ),
            modern(
                "t2", "0", "m1", "1", "100", "glm", "genotype", "observations" to "88", "minor_obs" to "30",
                "statistic" to "1.5", "df1" to "1.0", "df2" to "86.0", "p" to "0.01", "log10_p" to "-2.0",
                "p_adjusted" to "0.1", "log10_p_adjusted" to "-1.0", "r_squared" to "0.01", "marker_ms" to "3.0",
                "error_ms" to "2.0", "model_df" to "3.0", "model_ms" to "4.0",
            ),
            modern(
                "t1", "1", "m2", "1", "200", "glm", "genotype", "observations" to "90", "minor_obs" to "0",
                "df1" to "0.0", "df2" to "89.0", "status" to "skipped", "skip_reason" to "Monomorphic",
            ),
            modern(
                "t2", "1", "m2", "1", "200", "glm", "genotype", "observations" to "88", "status" to "skipped",
                "skip_reason" to "ClassSize", "message" to "class size below 5",
            ),
            modern(
                "t1", "2", "m3", "2", "50", "glm", "genotype", "observations" to "90", "minor_obs" to "5",
                "statistic" to "Infinity", "df1" to "1.0", "df2" to "85.0", "p" to "0.0", "log10_p" to "-Infinity",
                "p_adjusted" to "0.0", "log10_p_adjusted" to "-Infinity", "r_squared" to "1.0", "marker_ms" to "6.0",
                "error_ms" to "0.0", "model_df" to "2.0", "model_ms" to "7.0",
            ),
            modern(
                "t2", "2", "m3", "2", "50", "glm", "genotype", "observations" to "88", "minor_obs" to "7",
                "status" to "failed", "message" to GLM_EXACT_FIT,
            ),
        )

    private val modernEffects = text("#schema=association-effects/1") + provenanceLines + table(
        MODERN_EFFECTS_HEADER,
        "t1|0|m1|1|100|A|40|1.5|0.25",
        "t1|0|m1|1|100|C|50|0.0|",
        "t2|0|m1|1|100|A|38|-2.25E-5|",
        "t2|0|m1|1|100|C|50|0.0|",
        "t1|2|m3|2|50|G|85|1.0E7|",
        "t1|2|m3|2|50|T|5|-0.0|",
    )

    @Test
    fun glmReportsInMemoryAndStreamed() = runTest {
        val memory = memoryTable(glmChunks, testing)
        assertBytes(glmStatisticsTassel, buildString { memory.writeGlmStatistics(this) })
        assertBytes(glmStatisticsFull, buildString { memory.writeGlmStatistics(this, form = NumberForm.Full) })
        assertBytes(glmEffectsTassel, buildString { memory.writeGlmEffects(this) })
        assertBytes(glmEffectsFull, buildString { memory.writeGlmEffects(this, form = NumberForm.Full) })
        assertBytes(glmModernStatistics, buildString { memory.writeModernStatistics(this) })
        assertBytes(modernEffects, buildString { memory.writeModernEffects(this) })

        // The second trait's rows go through spill files, which finishing appends and deletes.
        val stream = GlmReportStream.open(
            listOf("t1", "t2"),
            GlmFiles(path("sites"), path("alleles"), AssociationReport.both),
            GlmLayout.Genotype,
            permutations = false,
            appendAddDom = false,
            provenance = provenance,
            correction = PValueCorrection.bonferroni,
        )
        glmChunks.forEach { stream.accept(it) }
        stream.finish(provenance, testing)
        assertEquals(listOf("alleles.tsv", "alleles.txt", "sites.tsv", "sites.txt"), left())
        assertBytes(glmStatisticsFull, read("sites.txt"))
        assertBytes(glmEffectsFull, read("alleles.txt"))
        assertBytes(glmModernStatistics, read("sites.tsv"))
        assertBytes(modernEffects, read("alleles.tsv"))
    }

    @Test
    fun glmReportLayoutsWithPermutationsAndAddDomAndDosages() {
        val memory = memoryTable(glmChunks, testing = null)
        val withExtras = buildString {
            memory.writeGlmStatistics(this, form = NumberForm.Full, permutations = true, appendAddDom = true)
        }.lines()
        assertEquals(
            "Trait|Marker|Chr|Pos|marker_F|p|perm_p|marker_Rsq|add_F|add_p|dom_F|dom_p|marker_df|marker_MS|error_df|" +
                "error_MS|model_df|model_MS|minorObs|addEffect|domEffect",
            withExtras[0].replace('\t', '|'),
        )
        assertEquals(
            "t1|m1|1|100|12.5|1.0E-10|NaN|0.123456789|3.25|0.1|0.5|0.01|2.0|1234567.0|87.0|2.5E-4|4.0|1.0E7|12|" +
                "-0.75|0.125",
            withExtras[1].replace('\t', '|'),
        )
        val dosage = buildString { memory.writeGlmStatistics(this, GlmLayout.ReferenceProbability) }.lines()
        assertEquals(
            "Trait|Marker|Chr|Pos|marker_F|p|marker_Rsq|marker_df|marker_MS|error_df|error_MS|model_df|model_MS",
            dosage[0].replace('\t', '|'),
        )
        assertEquals("t1|m1|1|100|12.5|1.0E-10|0.12346|2|1.2346E6|87|2.5E-4|4|1.0E7", dosage[1].replace('\t', '|'))
        val dosageEffects = buildString { memory.writeGlmEffects(this, GlmLayout.ReferenceProbability) }.lines()
        assertEquals(
            listOf("Trait|Marker|Chr|Pos|Estimate", "t1|m1|1|100|1.5"),
            dosageEffects.take(2).map {
                it.replace('\t', '|')
            },
        )
    }

    // ---- The MLM scan ----

    private val mixedModels = listOf(
        MixedModelSummary(
            "t1", observations = 90, taxa = 90, rank = 3, notInKinship = 0, delta = 0.5, geneticVariance = 1.25,
            residualVariance = 0.625, logLikelihood = -100.5, tassel5MinusTwoLogLikelihood = 150.0625,
            residualTaxa = listOf("A", "B", "C"), residuals = doubleArrayOf(0.5, -1.25, 1.0e-5), groups = 45,
            compressionLevels = listOf(
                CompressionLevel(90, 90, 1.0, -100.5, 150.0625, 1.25, 0.625),
                CompressionLevel(45, 45, 2.0, -101.0, 151.0625, 2.5e-4, 1234567.0),
            ),
        ),
        MixedModelSummary(
            "t2",
            observations = 88,
            taxa = 88,
            rank = -1,
            notInKinship = 2,
            failure = "the kinship matrix is not usable",
        ),
    )

    private fun mlm(trait: String, marker: Int) = record(trait, marker, AssociationModel.Mlm).copy(
        varianceEstimation = VarianceEstimation.P3d,
        geneticVariance = 1.25,
        residualVariance = 0.625,
        logLikelihood = -100.5,
    )

    /** Each trait's null model comes in a chunk of its own, before the trait's markers. */
    private val mlmChunks = listOf(
        AssociationChunk(0, emptyList(), mixedModel = mixedModels[0]),
        AssociationChunk(
            1,
            listOf(
                mlm("t1", 0).copy(
                    observations = 90,
                    statistic = 4.5,
                    numeratorDf = 2.0,
                    denominatorDf = 85.0,
                    p = 0.001,
                    log10P = -3.0,
                    rSquared = 0.0625,
                ),
                mlm("t1", 0).copy(
                    test = Additive,
                    effect = 0.25,
                    statistic = 3.0,
                    numeratorDf = 1.0,
                    denominatorDf = 85.0,
                    p = 0.01,
                    log10P = -2.0,
                ),
                mlm("t1", 0).copy(
                    test = Dominance,
                    effect = -0.125,
                    statistic = 1.0,
                    numeratorDf = 1.0,
                    denominatorDf = 85.0,
                    p = 0.1,
                    log10P = -1.0,
                ),
                // TASSEL 5's MLM drops a marker with nothing to test, without a row.
                mlm("t1", 1).copy(status = AssociationStatus.Skipped, skipReason = SkipReason.NotEstimable),
            ),
            listOf(effect("t1", 0, "A", 40, 0.5), effect("t1", 0, "C", 50, 0.0)),
        ),
        AssociationChunk(
            2,
            listOf(
                mlm("t1", 2).copy(
                    observations = 90,
                    statistic = 0.25,
                    numeratorDf = 1.0,
                    denominatorDf = 86.0,
                    p = 1.0,
                    log10P = 0.0,
                    rSquared = 0.001,
                    flags = "boundary-low",
                ),
            ),
            listOf(effect("t1", 2, "G", 85, 9.999e-4), effect("t1", 2, "T", 5, 0.0)),
        ),
        AssociationChunk(3, emptyList(), mixedModel = mixedModels[1]),
        AssociationChunk(
            4,
            listOf(
                record("t2", 0, AssociationModel.Mlm).copy(
                    status = AssociationStatus.Failed,
                    message = "null model failed: the kinship matrix is not usable",
                ),
            ),
        ),
    )

    private val mlmTesting = MultipleTesting(
        PValueCorrection.bonferroni,
        listOf(GenomicInflation("t1", 2, 1.0625), GenomicInflation("t2", 0, Double.NaN)),
        listOf(Genotype, Additive, Dominance).associate { TestFamily("t1", it) to Log10PAdjustment.bonferroni(10) },
    )

    private val mlmStatisticsTassel = table(
        MLM_STATISTICS_PIN,
        "t1|None|||0|NaN|NaN|NaN|NaN|NaN|NaN|NaN|NaN|87|NaN|1.25|0.625|150.0625",
        "t1|m1|1|100|2|4.5|0.001|0.25|3|0.01|-1.25E-1|1|0.1|85|0.0625|1.25|0.625|150.0625",
        "t1|m3|2|50|1|0.25|1|NaN|NaN|NaN|NaN|NaN|NaN|86|0.001|1.25|0.625|150.0625",
    )

    private val mlmStatisticsFull = table(
        MLM_STATISTICS_PIN,
        "t1|None|||0|NaN|NaN|NaN|NaN|NaN|NaN|NaN|NaN|87|NaN|1.25|0.625|150.0625",
        "t1|m1|1|100|2|4.5|0.001|0.25|3.0|0.01|-0.125|1.0|0.1|85.0|0.0625|1.25|0.625|150.0625",
        "t1|m3|2|50|1|0.25|1.0|NaN|NaN|NaN|NaN|NaN|NaN|86.0|0.001|1.25|0.625|150.0625",
    )

    private val mlmEffectsTassel = table(
        "Trait|Marker|Locus|Site|Allele|Effect|Obs",
        "t1|m1|1|100|A|0.5|40",
        "t1|m1|1|100|C|0|50",
        "t1|m3|2|50|G|9.999E-4|85",
        "t1|m3|2|50|T|0|5",
    )

    private val mlmEffectsFull = table(
        "Trait|Marker|Locus|Site|Allele|Effect|Obs",
        "t1|m1|1|100|A|0.5|40",
        "t1|m1|1|100|C|0.0|50",
        "t1|m3|2|50|G|9.999E-4|85",
        "t1|m3|2|50|T|0.0|5",
    )

    private val mlmCompressionTassel = table(
        "Trait|# groups|Compression|-2LnLk|Var_genetic|Var_error",
        "t1|90|1|150.0625|1.25|0.625",
        "t1|45|2|151.0625|2.5E-4|1.2346E6",
    )

    private val mlmCompressionFull = table(
        "Trait|# groups|Compression|-2LnLk|Var_genetic|Var_error",
        "t1|90|1.0|150.0625|1.25|0.625",
        "t1|45|2.0|151.0625|2.5E-4|1234567.0",
    )

    /** The residuals are stored as `Float`, as TASSEL 5 stores them. */
    private val mlmResiduals = text("<Phenotype>") + table("taxa|data", "Taxa|t1", "A|0.5", "B|-1.25", "C|1.0E-5")

    private val mlmModernStatistics = text("#schema=association/3") + provenanceLines +
        text("##lambda_gc.t1=1.0625", "##lambda_gc.t2=NaN") + table(
            MODERN_HEADER,
            modern(
                "t1", "0", "m1", "1", "100", "mlm", "genotype", "observations" to "90", "statistic" to "4.5",
                "df1" to "2.0", "df2" to "85.0", "p" to "0.001", "log10_p" to "-3.0", "p_adjusted" to "0.01",
                "log10_p_adjusted" to "-2.0", "r_squared" to "0.0625", *MLM_VARIANCE,
            ),
            modern(
                "t1", "0", "m1", "1", "100", "mlm", "additive", "effect" to "0.25", "statistic" to "3.0",
                "df1" to "1.0", "df2" to "85.0", "p" to "0.01", "log10_p" to "-2.0", "p_adjusted" to "0.1",
                "log10_p_adjusted" to "-1.0", *MLM_VARIANCE,
            ),
            modern(
                "t1", "0", "m1", "1", "100", "mlm", "dominance", "effect" to "-0.125", "statistic" to "1.0",
                "df1" to "1.0", "df2" to "85.0", "p" to "0.1", "log10_p" to "-1.0", "p_adjusted" to "1.0",
                "log10_p_adjusted" to "0.0", *MLM_VARIANCE,
            ),
            modern(
                "t1", "1", "m2", "1", "200", "mlm", "genotype", *MLM_VARIANCE, "status" to "skipped",
                "skip_reason" to "NotEstimable",
            ),
            modern(
                "t1", "2", "m3", "2", "50", "mlm", "genotype", "observations" to "90", "statistic" to "0.25",
                "df1" to "1.0", "df2" to "86.0", "p" to "1.0", "log10_p" to "0.0", "p_adjusted" to "1.0",
                "log10_p_adjusted" to "0.0", "r_squared" to "0.001", *MLM_VARIANCE, "flags" to "boundary-low",
            ),
            modern(
                "t2", "0", "m1", "1", "100", "mlm", "genotype", "status" to "failed",
                "message" to "null model failed: the kinship matrix is not usable",
            ),
        )

    private val mlmModernEffects = text("#schema=association-effects/1") + provenanceLines + table(
        MODERN_EFFECTS_HEADER,
        "t1|0|m1|1|100|A|40|0.5|",
        "t1|0|m1|1|100|C|50|0.0|",
        "t1|2|m3|2|50|G|85|9.999E-4|",
        "t1|2|m3|2|50|T|5|0.0|",
    )

    @Test
    fun mlmReportsInMemoryAndStreamed() = runTest {
        val memory = memoryTable(mlmChunks, mlmTesting, mixedModels)
        assertBytes(mlmStatisticsTassel, buildString { memory.writeMlmStatistics(this) })
        assertBytes(mlmStatisticsFull, buildString { memory.writeMlmStatistics(this, NumberForm.Full) })
        assertBytes(mlmEffectsTassel, buildString { memory.writeMlmEffects(this) })
        assertBytes(mlmEffectsFull, buildString { memory.writeMlmEffects(this, NumberForm.Full) })
        assertBytes(mlmCompressionTassel, buildString { memory.writeMlmCompression(this) })
        assertBytes(mlmCompressionFull, buildString { memory.writeMlmCompression(this, NumberForm.Full) })
        // A trait whose null model failed has no residuals.
        assertBytes(mlmResiduals, buildString { memory.mlmResiduals().single().writeDelimited(this) })
        assertBytes(mlmModernStatistics, buildString { memory.writeModernStatistics(this) })
        assertBytes(mlmModernEffects, buildString { memory.writeModernEffects(this) })

        val stream = MlmReportStream.open(
            MlmFiles(path("run"), AssociationReport.both),
            compression = true,
            correction = PValueCorrection.bonferroni,
        )
        mlmChunks.forEach { stream.accept(it) }
        stream.finish(provenance, mlmTesting)
        val names = listOf(
            "run.mlm_statistics.txt",
            "run.mlm_effects.txt",
            "run.mlm_compression.txt",
            "run.association.tsv",
            "run.association_effects.tsv",
            "run.residuals_t1.txt",
        )
        assertEquals(names.map { path(it) }, stream.files)
        assertEquals(names.sorted(), left())
        assertBytes(mlmStatisticsFull, read(names[0]))
        assertBytes(mlmEffectsFull, read(names[1]))
        assertBytes(mlmCompressionFull, read(names[2]))
        assertBytes(mlmModernStatistics, read(names[3]))
        assertBytes(mlmModernEffects, read(names[4]))
        assertBytes(mlmResiduals, read(names[5]))
    }

    // ---- The FastAssociation scan ----

    /** Marker by marker, the traits in order within a marker: the order the report keeps. */
    private val fastChunks = listOf(
        AssociationChunk(
            0,
            listOf(
                record("t1", 0).copy(test = Additive, numeratorDf = 1.0, rSquared = 0.123456789, p = 1.0e-10),
                record("t2", 0).copy(
                    test = AssociationTestKind.AdditiveDominance,
                    numeratorDf = 2.0,
                    rSquared = 2.5e-4,
                    p = 0.001,
                ),
            ),
        ),
        AssociationChunk(
            1,
            listOf(record("t1", 2).copy(test = Additive, numeratorDf = 1.0, rSquared = 0.5, p = 9.999e-4)),
        ),
    )

    @Test
    fun fastAssociationReportInMemoryAndStreamed() = runTest {
        val tassel = table(
            "Trait|Marker|Chr|Pos|df|r2|p",
            "t1|m1|1|100|1|0.12346|1.0E-10",
            "t2|m1|1|100|2|2.5E-4|0.001",
            "t1|m3|2|50|1|0.5|9.999E-4",
        )
        val full = table(
            "Trait|Marker|Chr|Pos|df|r2|p",
            "t1|m1|1|100|1|0.123456789|1.0E-10",
            "t2|m1|1|100|2|2.5E-4|0.001",
            "t1|m3|2|50|1|0.5|9.999E-4",
        )
        val memory = memoryTable(fastChunks, testing = null)
        assertBytes(tassel, buildString { memory.writeFastAssociation(this) })
        assertBytes(full, buildString { memory.writeFastAssociation(this, NumberForm.Full) })

        val stream = FastAssociationReportStream.open(FastAssociationFiles(path("scan.TXT")))
        fastChunks.forEach { stream.accept(it) }
        stream.finish(provenance, testing = null)
        assertEquals(listOf("scan.TXT"), left())
        assertBytes(full, read("scan.TXT"))
    }

    // ---- Through the collector: ties, no hits, and chunks out of order ----

    /** Four markers of `t1`: p at the threshold, one ulp above it, `NaN` (monomorphic), and 0; one effect each. */
    private fun thresholdChunks(model: AssociationModel) =
        listOf(0.25, 0.25.nextUp(), Double.NaN, 0.0).mapIndexed { i, p ->
            val tested = AssociationRecord("t1", i, "m$i", "1", i + 1, model = model, numeratorDf = 1.0, p = p)
            val row = if (p.isNaN()) {
                tested.copy(status = AssociationStatus.Skipped, skipReason = SkipReason.Monomorphic, numeratorDf = 0.0)
            } else {
                tested
            }
            AssociationChunk(i, listOf(row), listOf(AssociationEffect("t1", i, "m$i", "1", i + 1, "A", 10, 1.0)))
        }

    /** The markers of report [name]'s rows; a modern report's marker is its third column. */
    private fun markersIn(name: String): List<String> {
        val column = if (name.endsWith(".tsv")) 2 else 1
        return read(name).lines().drop(1).filter { it.isNotEmpty() && !it.startsWith("#") && !it.startsWith("trait\t") }
            .map { it.split('\t')[column] }
    }

    @Test
    fun theMaxPFilterKeepsTiesAndEachAnalysisItsOwnNaNRule() = runTest {
        // GLM keeps p <= maxP and drops a row with no p; chunks arrive last first and are written in order.
        val glm = AssociationCollector(
            0.25,
            MaxPRule.Glm,
            listOf("t1"),
            GlmReportStream.open(
                listOf("t1"),
                GlmFiles(path("g"), path("ge"), AssociationReport.both),
                GlmLayout.Genotype,
                false,
                false,
                provenance,
            ),
        )
        val kept = glm.collect(
            scan = { thresholdChunks(AssociationModel.Glm).reversed().forEach { glm.accept(it) } },
            finish = { finish(provenance) },
        )
        assertEquals(listOf("m0", "m3"), markersIn("g.txt"))
        assertEquals(listOf("m0", "m3"), markersIn("g.tsv"))
        assertEquals(listOf("m0", "m3"), markersIn("ge.txt"))
        assertEquals(listOf("m0", "m3"), markersIn("ge.tsv"))
        assertEquals(4, kept.summary.records)

        // MLM drops only p > maxP, so the monomorphic marker stays.
        val mlm = AssociationCollector(
            0.25,
            MaxPRule.Mlm,
            listOf("t1"),
            MlmReportStream.open(MlmFiles(path("m"), AssociationReport.both), compression = false),
        )
        mlm.collect(
            scan = { thresholdChunks(AssociationModel.Mlm).forEach { mlm.accept(it) } },
            finish = { finish(provenance) },
        )
        assertEquals(listOf("m0", "m2", "m3"), markersIn("m.mlm_statistics.txt"))
        assertEquals(listOf("m0", "m2", "m3"), markersIn("m.association.tsv"))
        assertEquals(listOf("m0", "m2", "m3"), markersIn("m.mlm_effects.txt"))
    }

    @Test
    fun aScanWithNoHitsStillWritesEveryHeader() = runTest {
        val glm = AssociationCollector(
            1e-30,
            MaxPRule.Glm,
            listOf("t1", "t2"),
            GlmReportStream.open(
                listOf("t1", "t2"),
                GlmFiles(path("g"), path("ge"), AssociationReport.both),
                GlmLayout.Genotype,
                false,
                false,
                provenance,
            ),
        )
        val none = glm.collect(scan = { glm.accept(glmChunks[0]) }, finish = { finish(provenance) })
        assertBytes(glmStatisticsFull.substringBefore('\n') + "\n", read("g.txt"))
        assertBytes(glmEffectsFull.substringBefore('\n') + "\n", read("ge.txt"))
        // Lambda GC is over every test, not only those the filter kept: each trait has one.
        assertEquals(listOf(1, 1), none.summary.inflation.map { it.tests })
        val lambda = text(*inflationHeaderLines(none.summary.inflation).toTypedArray())
        assertBytes(text("#schema=association/3") + provenanceLines + lambda + table(MODERN_HEADER), read("g.tsv"))
        assertBytes(
            text("#schema=association-effects/1") + provenanceLines + table(MODERN_EFFECTS_HEADER),
            read("ge.tsv"),
        )

        // An MLM scan with no hits keeps each trait's null model row, compression rows, and residuals.
        val mlm = AssociationCollector(
            1e-30,
            MaxPRule.Mlm,
            listOf("t1", "t2"),
            MlmReportStream.open(MlmFiles(path("m"), AssociationReport.legacy), compression = true),
        )
        mlm.collect(scan = { mlmChunks.forEach { mlm.accept(it) } }, finish = { finish(provenance) })
        assertBytes(mlmStatisticsFull.lines().take(2).joinToString("\n") + "\n", read("m.mlm_statistics.txt"))
        assertBytes(mlmEffectsFull.substringBefore('\n') + "\n", read("m.mlm_effects.txt"))
        assertBytes(mlmCompressionFull, read("m.mlm_compression.txt"))
        assertBytes(mlmResiduals, read("m.residuals_t1.txt"))
    }

    private fun assertBytes(expected: String, actual: String) {
        assertFalse('\r' in actual, "a report has \\n line endings only")
        assertEquals(expected, actual)
    }

    private companion object {
        val MARKERS = listOf("m1", "m2", "m3")
        val CHROMOSOMES = listOf("1", "1", "2")
        val POSITIONS = listOf(100, 200, 50)

        const val GLM_STATISTICS_PIN = "Trait|Marker|Chr|Pos|marker_F|p|marker_Rsq|add_F|add_p|dom_F|dom_p|marker_df|" +
            "marker_MS|error_df|error_MS|model_df|model_MS|minorObs"

        const val MLM_STATISTICS_PIN = "Trait|Marker|Chr|Pos|df|F|p|add_effect|add_F|add_p|dom_effect|dom_F|dom_p|" +
            "errordf|MarkerR2|Genetic Var|Residual Var|-2LnLikelihood"

        /** The modern statistics columns, pinned apart from [MODERN_COLUMNS]. */
        const val MODERN_HEADER = "trait|marker_index|marker|chr|pos|model|test|encoding|effect_allele|" +
            "comparison_allele|observations|taxa|allele_count|allele_frequency|minor_allele_count|minor_obs|effect|" +
            "standard_error|ci_lower|ci_upper|statistic|df1|df2|p|log10_p|p_adjusted|log10_p_adjusted|r_squared|" +
            "marker_ms|error_ms|model_df|model_ms|perm_p|genetic_variance|residual_variance|heritability|" +
            "variance_estimation|log_likelihood|flags|status|skip_reason|message"

        const val MODERN_EFFECTS_HEADER =
            "trait|marker_index|marker|chr|pos|allele|observations|estimate|standard_error"

        val MLM_VARIANCE = arrayOf(
            "genetic_variance" to "1.25",
            "residual_variance" to "0.625",
            "variance_estimation" to "p3d",
            "log_likelihood" to "-100.5",
        )

        /** Each of [rows], its cells separated by `|`, as a report line. */
        fun table(vararg rows: String): String = rows.joinToString("") { it.replace('|', '\t') + "\n" }

        fun text(vararg lines: String): String = lines.joinToString("") { "$it\n" }

        /**
         * A modern statistics row of `|` separated cells: the identity, model, and test, then the named [cells]; every
         * other cell is empty but `encoding` (`genotype`), `variance_estimation` (`none`), and `status` (`ok`).
         */
        fun modern(
            trait: String,
            index: String,
            marker: String,
            chromosome: String,
            position: String,
            model: String,
            test: String,
            vararg cells: Pair<String, String>,
        ): String {
            val given = mapOf(
                "trait" to trait, "marker_index" to index, "marker" to marker, "chr" to chromosome, "pos" to position,
                "model" to model, "test" to test, "encoding" to "genotype", "variance_estimation" to "none",
                "status" to "ok",
            ) + cells
            return MODERN_HEADER.split('|').joinToString("|") { given[it].orEmpty() }
        }
    }
}
