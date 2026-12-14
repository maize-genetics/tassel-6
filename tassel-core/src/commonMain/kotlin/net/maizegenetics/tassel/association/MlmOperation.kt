package net.maizegenetics.tassel.association

import net.maizegenetics.tassel.dataset.DataSet
import net.maizegenetics.tassel.distance.DistanceMatrix
import net.maizegenetics.tassel.distance.KinshipValidation
import net.maizegenetics.tassel.io.systemFileSystemAvailable
import net.maizegenetics.tassel.ops.FileKind
import net.maizegenetics.tassel.ops.operation
import net.maizegenetics.tassel.stats.PValueCorrection
import net.maizegenetics.tassel.stats.mixed.NullModelOptions

/** TASSEL 5's `-mlmVarCompEst`: variance components from the null model once (P3D) or at every marker. */
internal enum class MlmVarianceEstimation { P3D, EachMarker }

/**
 * TASSEL 5's `-mlmCompressionLevel`. TASSEL 5's code default, and TASSEL 6's, is `None` (plan decision Q5); its GUI and
 * manual use `Optimum`.
 */
internal enum class MlmCompressionLevel { None, Optimum, Custom }

/**
 * `mlm`: TASSEL 5's mixed linear model for every trait and marker of a data set and one kinship matrix (ADR-0028).
 *
 * Declared here with its kernel ([mlm]) and registered in `TasselOperations` (tassel-6#200). TASSEL 5's MLM options are pipeline flags, not
 * plugin parameters, so their legacy names are the flags without the dash (`mlmVarCompEst`, `mlmCompressionLevel`,
 * `mlmCustomCompression`, `mlmMaxP`, `mlmOutputFile`). `outputFile` writes every report as each site block is analyzed
 * ([MlmFiles], tassel-6#209), and the result keeps only the null models. Compression is #199's ([compressedNullModel]).
 * The input is the genotypes, the phenotypes, and exactly one kinship `DistanceMatrix`.
 *
 * @see net.maizegenetics.analysis.association.MLMPlugin
 * @see net.maizegenetics.pipeline.TasselPipeline
 */
internal val mlmOperation = operation<DataSet, AssociationTable>(
    id = "mlm",
    legacyPlugin = "MLMPlugin",
    help = "Mixed linear model association of every trait with every marker, with a kinship matrix",
) {
    val traits by stringList(
        help = "The traits to analyze; by default every `data` attribute of the phenotype",
    )
    val covariates by stringList(
        help = "Numeric fixed effects; by default every `covariate` attribute of the phenotype",
    )
    val factors by stringList(
        help = "Categorical fixed effects; by default every `factor` attribute of the phenotype",
    )
    val model by string(
        help = "A model formula for one trait, instead of traits, covariates, and factors, such as " +
            "'dpoll ~ Marker + Q1 + Q2'. Marker is required; every other term is a numeric attribute (a covariate) " +
            "or a factor attribute. Quote a name that is not a plain word with backticks, as in `plant height`. " +
            "-1 and interactions are not supported, and the terms are fitted in TASSEL 5's order whatever their " +
            "order here",
    )
    val encoding by enum(
        MarkerEncoding.genotype,
        help = "How a marker enters the model: genotype (each class a level, TASSEL 5's test), additive (copies of " +
            "the minor allele, one df), or additiveDominance. dosage is not available for mlm yet",
    )
    val minMaf by double(
        default = 0.0,
        range = 0.0..0.5,
        help = "Skip markers whose minor allele frequency is below this; 0 is off",
    )
    val minMac by int(
        default = 0,
        range = 0..Int.MAX_VALUE,
        help = "Skip markers with fewer minor allele copies than this; 0 is off",
    )
    val varianceEstimation by enum(
        MlmVarianceEstimation.P3D,
        legacy = "mlmVarCompEst",
        help = "P3D estimates the variance components once, without markers; EachMarker re-estimates them by REML " +
            "with each marker in the model (slower: a likelihood search per trait and marker)",
    )
    val compression by enum(
        MlmCompressionLevel.None,
        legacy = "mlmCompressionLevel",
        help = "Kinship compression: None fits the random effect over the taxa; Optimum clusters the taxa on the " +
            "kinship (UPGMA) and keeps the number of groups whose null model has the best likelihood, trying up to " +
            "a few hundred (slower); Custom uses customCompression taxa per group",
    )
    val customCompression by double(
        default = 1.0,
        range = 1.0..Double.MAX_VALUE,
        legacy = "mlmCustomCompression",
        help = "Taxa per group when compression is Custom: the taxa are clustered into round(taxa / " +
            "customCompression) groups, which must be at least 2; 1 is no compression",
    )
    val maxP by double(
        default = 1.0,
        range = 0.0..1.0,
        legacy = "mlmMaxP",
        help = "Only markers with p <= maxP are reported; markers with no p are kept, as TASSEL 5 keeps them",
    )
    val correction by enum(
        PValueCorrection.none,
        help = "Adjust each trait's p-values for the markers tested: bonferroni, or bh (Benjamini and Hochberg's " +
            "false discovery rate), as R's p.adjust does, from log10 p so that p-values too small for a double keep " +
            "their order. Each kind of test (genotype, additive, dominance) is adjusted on its own over every marker " +
            "the trait was tested at, maxP or not. The values are in the modern report's p_adjusted and " +
            "log10_p_adjusted columns (report = modern or both); TASSEL 5's reports have no place for them",
    )
    val kinshipTolerance by double(
        default = KinshipValidation.DEFAULT_TOLERANCE,
        range = 0.0..1.0,
        help = "How indefinite the kinship may be: its smallest eigenvalue may be as low as -kinshipTolerance times " +
            "the largest. TASSEL 5 accepts any kinship; its tutorial kinship needs about 0.01",
    )
    val outputFile by file(
        kind = FileKind.Output,
        legacy = "mlmOutputFile",
        help = "The base name of the files the reports are written to as they are computed, instead of keeping them " +
            "in memory: <name>.mlm_statistics.txt, <name>.mlm_effects.txt, and so on, as --output names them. " +
            "Needs a file system, so not in a web browser.",
    )
    val report by enum(
        AssociationReport.legacy,
        help = "Which reports a command line writes: TASSEL 5's, the modern tab-separated ones (association.tsv " +
            "and association_effects.tsv), or both",
    )

    run { input, progress ->
        require(outputFile() == null || systemFileSystemAvailable()) { streamingNeedsFiles("mlm: outputFile") }
        require(encoding() != MarkerEncoding.dosage) { "mlm: encoding = dosage is not available for mlm yet" }
        val kinships = input.distanceMatrices()
        require(kinships.size == 1) {
            "mlm needs exactly one kinship matrix among its inputs; got ${kinships.size}"
        }
        val data = AssociationData.of(
            DataSet(input.items.filter { it !is DistanceMatrix }),
            associationSpec("mlm", model(), traits(), covariates(), factors()),
            progress,
            operation = "mlm",
        )
        val variance = when (varianceEstimation()) {
            MlmVarianceEstimation.P3D -> VarianceEstimation.P3d
            MlmVarianceEstimation.EachMarker -> VarianceEstimation.EachMarker
        }
        val options = MlmOptions(
            marker = MarkerOptions(
                encoding = encoding(),
                classOrder = ClassOrder.Mlm,
                minMaf = minMaf(),
                minMac = minMac(),
            ),
            nullModel = NullModelOptions(kinshipTolerance = kinshipTolerance()),
            varianceEstimation = variance,
            compression = when (compression()) {
                MlmCompressionLevel.None -> MlmCompression.None
                MlmCompressionLevel.Optimum -> MlmCompression.Optimum
                MlmCompressionLevel.Custom -> MlmCompression.Custom(customCompression())
            },
            maxP = maxP(),
            blockSize = associationBlockSize(mlmWorkPerMarker(data.observationSets, variance)),
            correction = correction(),
        )
        val parameters = values.toMap().mapNotNull { (name, value) -> value?.let { name to it.toString() } }.toMap()
        val files = outputFile()?.let { MlmFiles(it, report()) }
        mlmTable(data, kinships[0], GenotypeMarkerSource.of(data.data), options, parameters, progress, files = files)
    }
}

/**
 * What one marker costs [mlm], in [glmWorkPerMarker]'s units (tassel-6#269), for [associationBlockSize]. [mlm] scans
 * one trait at a time, so a site block holds one trait's markers and the trait with the most rows among
 * [observationSets] decides it. A marker costs [MLM_MARKER_WORK], plus its rotation into the trait's eigenbasis (`n^2`
 * multiply-adds, [MLM_MULTIPLY_ADDS_PER_UNIT] to a unit); EachMarker adds a REML search of [MLM_REML_WORK_PER_ROW] a
 * row.
 *
 * Fitted to [mlm] in wasm on Node, one worker, one trait: under P3D 28, 44, 300, and 1,100 microseconds a marker at 48,
 * 281, 1,000, and 2,000 rows (`additive`); under EachMarker 460, 2,500, and 9,000 to 10,000 at 48, 281, and 1,000. The
 * median block of [WASM_BLOCK_WORK] was then 18 ms to 26 ms in each of those, as `glm`'s is. Missing calls and
 * compression change what a marker costs, and this count leaves them out; the block size never changes results
 * (ADR-0025).
 */
internal fun mlmWorkPerMarker(observationSets: List<IntArray>, varianceEstimation: VarianceEstimation): Long {
    val n = observationSets.maxOfOrNull { it.size }?.toLong() ?: 0L
    val p3d = MLM_MARKER_WORK + n * n / MLM_MULTIPLY_ADDS_PER_UNIT
    return if (varianceEstimation == VarianceEstimation.EachMarker) p3d + MLM_REML_WORK_PER_ROW * n else p3d
}

/** [mlmWorkPerMarker]'s fixed work of a marker: its encoding, fit, record, and effects. */
internal const val MLM_MARKER_WORK: Long = 1_100L

/** The multiply-adds of a marker's rotation that make one unit of [mlmWorkPerMarker]. */
internal const val MLM_MULTIPLY_ADDS_PER_UNIT: Long = 90L

/** [mlmWorkPerMarker]'s work of EachMarker's REML search, per row of the trait. */
internal const val MLM_REML_WORK_PER_ROW: Long = 360L
