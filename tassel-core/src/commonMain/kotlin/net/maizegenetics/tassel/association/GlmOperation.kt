package net.maizegenetics.tassel.association

import net.maizegenetics.tassel.dataset.DataSet
import net.maizegenetics.tassel.io.systemFileSystemAvailable
import net.maizegenetics.tassel.ops.FileKind
import net.maizegenetics.tassel.ops.operation
import net.maizegenetics.tassel.stats.PValueCorrection
import kotlin.random.Random

/** Which genotype data `glm` tests (TASSEL 5's `genotypeComponent`). `AlleleProbability` is broken in TASSEL 5 and not ported. */
internal enum class GlmGenotypeComponent { Genotype, ReferenceProbability }

/** Which reports a front end writes for an association result ([reportParts], tassel-6#200). */
@Suppress("ktlint:standard:enum-entry-name-case")
internal enum class AssociationReport { legacy, modern, both }

/**
 * What to do with a missing genotype. `glm` and `mlm` implement only `drop`: the marker's test omits the observation.
 * `fast-association` implements only `imputeMean`: the call is coded at the marker's mean (tassel-6#245).
 */
@Suppress("ktlint:standard:enum-entry-name-case")
internal enum class MissingGenotypes { drop, imputeMean }

/**
 * `glm`: TASSEL 5's fixed-effect linear model for every trait and marker of a data set.
 *
 * Declared here with its kernel ([glm]) and registered in `TasselOperations` (tassel-6#200). The parameters that need
 * more work are declared with their TASSEL 5 names, so the command line and the legacy translator keep working, and
 * refused: mean imputation.
 *
 * `saveToFile` writes the statistics to `siteFile` and the genotype effects to `alleleFile` as each site block is
 * analyzed ([GlmFiles], tassel-6#209), and the result keeps none of their rows. TASSEL 5 needs both files; one is
 * enough here, and the other report stays in the result. Without `saveToFile` both names are ignored, as in TASSEL 5,
 * with a warning ([AssociationTable.warnings]).
 *
 * BLUEs (`phenoOnly`, `bluesFile`, `anovaFile`) are the [bluesOperation]'s, because this operation's result has no
 * place for a phenotype. They stay declared under their TASSEL 5 names, so `-FixedEffectLMPlugin -phenoOnly true`
 * is still recognized, and are refused with a pointer to `blues`. So is a data set with a phenotype and no genotypes,
 * for which TASSEL 5 turns `phenoOnly` on by itself.
 *
 * `siteStatsOut` and `siteStatFile` are dead parameters in TASSEL 5 (never read) and are not declared.
 *
 * @see net.maizegenetics.analysis.association.FixedEffectLMPlugin
 */
internal val glmOperation = operation<DataSet, AssociationTable>(
    id = "glm",
    legacyPlugin = "FixedEffectLMPlugin",
    help = "General linear model association of every trait with every marker",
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
            "the minor allele, one df), additiveDominance, or dosage (a numeric value, see genotypeComponent)",
    )
    val genotypeComponent by enum(
        GlmGenotypeComponent.Genotype,
        legacy = "genotypeComponent",
        help = "If the genotype table contains more than one type of genotype data, choose the type to use for the " +
            "analysis. ReferenceProbability tests the reference allele probability as the dosage encoding.",
    )
    val minClassSize by int(
        default = 0,
        range = 0..Int.MAX_VALUE,
        legacy = "minClassSize",
        help = "The minimum acceptable genotype class size. Genotypes in a class with a smaller size will be set " +
            "to missing.",
    )
    val biallelicOnly by boolean(
        default = false,
        legacy = "biallelicOnly",
        help = "Only test sites that are bi-allelic. The alternative is to test sites with two or more alleles.",
    )
    val appendAddDom by boolean(
        default = false,
        legacy = "appendAddDom",
        help = "If true, additive and dominance effect estimates will be added to the stats report for bi-allelic " +
            "sites only. The additive effect will always be non-negative.",
    )
    val maxP by double(
        default = 1.0,
        range = 0.0..1.0,
        legacy = "maxP",
        help = "Only results with p <= maxP will be reported. Default = 1.0.",
    )
    val correction by enum(
        PValueCorrection.none,
        help = "Adjust each trait's p-values for the markers tested: bonferroni, or bh (Benjamini and Hochberg's " +
            "false discovery rate), as R's p.adjust does, from log10 p so that p-values too small for a double keep " +
            "their order. Each kind of test (genotype, additive, dominance) is adjusted on its own over every marker " +
            "the trait was tested at, maxP or not. The values are in the modern report's p_adjusted and " +
            "log10_p_adjusted columns (report = modern or both); TASSEL 5's reports have no place for them",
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
    val missingGenotypes by enum(
        MissingGenotypes.drop,
        help = "drop omits an observation from the tests of a marker it has no genotype at, as TASSEL 5 does",
    )
    val report by enum(
        AssociationReport.legacy,
        help = "Which reports a command line writes: TASSEL 5's, the modern tab-separated ones (association.tsv " +
            "and association_effects.tsv), or both",
    )
    val permute by boolean(
        default = false,
        legacy = "permute",
        help = "Should a permutation analysis be run? Shuffles each trait's base-model residuals nperm times, refits " +
            "every marker, and reports perm_p and per-trait experiment-wise thresholds.",
    )
    val numberOfPermutations by int(
        default = 0,
        range = 0..Int.MAX_VALUE,
        legacy = "nperm",
        help = "The number of permutations to be run for the permutation analysis. Used when permute is true.",
    )
    val seed by int(
        help = "Seed of the permutation generator. Without one, a seed is drawn; either way it is recorded in the " +
            "provenance, so a run can be repeated. TASSEL 5's permutations are unseeded.",
    )
    val phenotypeOnly by boolean(
        default = false,
        legacy = "phenoOnly",
        help = "Analyze the phenotype with no markers and generate BLUEs. Refused by glm, whose result has no place " +
            "for BLUEs: use the blues operation, which writes the BLUEs and the ANOVA report.",
    )
    val saveToFile by boolean(
        default = false,
        legacy = "saveToFile",
        help = "Write the results to siteFile and alleleFile as each site block is analyzed, instead of keeping them " +
            "in memory. Needs a file system, so not in a web browser.",
    )
    val siteFile by file(
        kind = FileKind.Output,
        legacy = "siteFile",
        help = "The name of the file to which the statistics are saved, with .txt added unless it ends with it; " +
            "with report = modern or both, the modern report goes beside it as <name>.tsv. Needs saveToFile.",
    )
    val alleleFile by file(
        kind = FileKind.Output,
        legacy = "alleleFile",
        help = "The name of the file to which the genotype effects are saved, with .txt added unless it ends with " +
            "it; with report = modern or both, the modern report goes beside it as <name>.tsv. Needs saveToFile.",
    )
    val bluesFile by file(
        kind = FileKind.Output,
        legacy = "bluesFile",
        help = "Name of file to which BLUEs values will be saved. Not available from glm; see phenotypeOnly.",
    )
    val anovaFile by file(
        kind = FileKind.Output,
        legacy = "anovaFile",
        help = "Name of file to which the ANOVA report will be saved. Not available from glm; see phenotypeOnly.",
    )

    run { input, progress ->
        require(!permute() || numberOfPermutations() > 0) { "glm: permute needs nperm of at least 1" }
        require(!phenotypeOnly() && bluesFile() == null && anovaFile() == null) {
            "glm: phenoOnly, bluesFile, and anovaFile are the blues operation's: it writes the BLUEs and the ANOVA " +
                "report of a phenotype, which glm's association result has no place for"
        }
        val noGenotypes = input.genotypes().isEmpty() && input.genotypePhenotypes().isEmpty()
        require(!noGenotypes || input.phenotypes().isEmpty()) {
            "glm: there are no genotypes to test. For the BLUEs and the ANOVA of a phenotype alone (TASSEL 5's " +
                "phenoOnly, which it chooses for a phenotype without genotypes), use the blues operation"
        }
        require(!saveToFile() || siteFile() != null || alleleFile() != null) {
            "glm: saveToFile writes to siteFile and alleleFile; give at least one of them"
        }
        require(!saveToFile() || systemFileSystemAvailable()) { streamingNeedsFiles("glm: saveToFile") }
        notYet(missingGenotypes() != MissingGenotypes.drop, "missingGenotypes = ${missingGenotypes()}", "a later task")

        // genotypeComponent ReferenceProbability is TASSEL 5's name for the dosage encoding.
        val markerEncoding = when {
            genotypeComponent() == GlmGenotypeComponent.ReferenceProbability -> {
                require(encoding() == MarkerEncoding.genotype || encoding() == MarkerEncoding.dosage) {
                    "glm: genotypeComponent = ReferenceProbability tests a dosage, not encoding = ${encoding()}"
                }
                MarkerEncoding.dosage
            }
            else -> {
                require(encoding() != MarkerEncoding.dosage) {
                    "glm: encoding = dosage needs genotypeComponent = ReferenceProbability"
                }
                encoding()
            }
        }
        val data = AssociationData.of(
            input,
            associationSpec("glm", model(), traits(), covariates(), factors()),
            progress,
            operation = "glm",
        )
        val source = if (markerEncoding == MarkerEncoding.dosage) {
            GenotypeMarkerSource.withDosage(data.data, progress)
        } else {
            GenotypeMarkerSource.of(data.data)
        }
        val options = GlmOptions(
            marker = MarkerOptions(
                encoding = markerEncoding,
                classOrder = ClassOrder.Glm,
                minClassSize = minClassSize(),
                biallelicOnly = biallelicOnly(),
                minMaf = minMaf(),
                minMac = minMac(),
            ),
            appendAddDom = appendAddDom(),
            maxP = maxP(),
            blockSize = associationBlockSize(glmWorkPerMarker(data.observationSets)),
            correction = correction(),
        )
        val parameters = values.toMap().mapNotNull { (name, value) -> value?.let { name to it.toString() } }.toMap()
        val permutation = if (permute()) {
            PermutationOptions(numberOfPermutations(), seed()?.toLong() ?: Random.nextLong())
        } else {
            null
        }
        val files = if (saveToFile()) GlmFiles(siteFile(), alleleFile(), report()) else null
        glmTable(data, source, options, parameters, progress, permutation = permutation, files = files)
    }
}

/** Why a web browser refuses [parameter], which makes an operation write files of its own (tassel-6#209). */
internal fun streamingNeedsFiles(parameter: String): String =
    "$parameter writes the reports to files while the analysis runs, and a web browser has no file system to write " +
        "them to. Run without it: the result then holds the reports, and they can be saved from there."

private fun notYet(requested: Boolean, what: String, task: String) {
    require(!requested) { "glm: $what is not ported yet ($task)" }
}

/**
 * What one marker costs `glm`'s fast kernel, in units of one observation of the first trait of a group (tassel-6#242),
 * for [associationBlockSize]. A group of traits with the same [observationSets] costs [GLM_GROUP_WORK] plus its
 * observations, since the marker is encoded and factored once per group; each further trait of the group costs
 * [GLM_TRAIT_WORK] plus a sixth of them, for its rotated response and its records.
 *
 * Fitted to the fast kernel in wasm on Node, one worker, `additive`, one to three traits of 48 to 5,000 taxa: 25, 29,
 * 40, 66, and 162 microseconds a marker for one trait of 48, 281, 1,000, 2,000, and 5,000 taxa, and 6 to 48 more for
 * each further trait. A unit was 0.017 to 0.028 microseconds across those fifteen timings.
 */
internal fun glmWorkPerMarker(observationSets: List<IntArray>): Long =
    observationSets.groupBy { it.asList() }.entries.sumOf { (observations, traits) ->
        GLM_GROUP_WORK + observations.size + (traits.size - 1) * (GLM_TRAIT_WORK + observations.size / 6L)
    }

/** [glmWorkPerMarker]'s fixed work of a group of traits at one marker. */
internal const val GLM_GROUP_WORK: Long = 920L

/** [glmWorkPerMarker]'s fixed work of each trait of a group after the first. */
internal const val GLM_TRAIT_WORK: Long = 700L
