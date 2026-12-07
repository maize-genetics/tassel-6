package net.maizegenetics.tassel.association

/**
 * One report of an [AssociationTable], as a front end writes it to a file of its own (ADR-0027, tassel-6#200).
 *
 * @property name Unique within one result. A TASSEL 5-compatible report is named after the data set TASSEL 5 makes for
 *   it: `GLM_Stats_…` is `glm_stats`, `GLM_Genotypes_…` is `glm_genotypes`, `MLM_statistics_for_…` is
 *   `mlm_statistics`, `MLM_effects_for_…` is `mlm_effects`, `MLM_compression_for_…` is `mlm_compression`, and
 *   `Residuals for EarHT.` is `residuals_EarHT`. The modern reports are `association` and `association_effects`.
 * @property extension `.txt` for a TASSEL 5 report, `.tsv` for a modern one.
 */
class AssociationReportPart internal constructor(
    val name: String,
    val extension: String,
    private val writer: (Appendable) -> Unit,
) {
    /** Writes the whole report to [out]. */
    fun write(out: Appendable) = writer(out)
}

/** TASSEL 5's extension for a table export. */
private const val LEGACY_EXTENSION = ".txt"

/** The extension of a modern report. */
private const val MODERN_EXTENSION = ".tsv"

/**
 * The reports a front end writes for this result, in order, as the run's `report` parameter chooses them: TASSEL 5's
 * (`legacy`, the default), the modern ones (`modern`), or both, TASSEL 5's first.
 *
 * TASSEL 5's reports are written as its pipeline `-export` writes them ([NumberForm.Tassel]):
 * - `glm`: `glm_stats` and `glm_genotypes`, in `ReferenceProbabilityFELM`'s layout when `genotypeComponent` is
 *   `ReferenceProbability`, with `perm_p` after a permutation test and `addEffect` and `domEffect` with `appendAddDom`.
 * - `mlm`: `mlm_statistics`, `mlm_effects`, `mlm_compression` when `compression` is not `None` (TASSEL 5 makes it only
 *   then), and one `residuals_<trait>` phenotype for each trait whose null model was fit, in trait order. A trait name
 *   keeps letters, digits, `.`, `-`, and `_`; any other character becomes `_`.
 *
 * The modern reports are `association` ([writeModernStatistics]) and `association_effects` ([writeModernEffects]).
 *
 * A TASSEL 5 report that the kernel streams to a file of its own (plan decision Q4, tassel-6#209) is left out, so a
 * front end never writes a second copy: `glm`'s statistics when `saveToFile` and `siteFile` are set, its genotype effects
 * when `saveToFile` and `alleleFile` are, and every `mlm` report of TASSEL 5's when `outputFile` (TASSEL 5's
 * `-mlmOutputFile`, under which it writes them all) is set.
 *
 * @see net.maizegenetics.analysis.association.AbstractFixedEffectLM.datumList
 * @see net.maizegenetics.analysis.association.CompressedMLMusingDoubleMatrix.solve
 */
fun AssociationTable.reportParts(): List<AssociationReportPart> {
    val parameters = provenance.parameters
    val report = parameters["report"]?.let { AssociationReport.valueOf(it) } ?: AssociationReport.legacy
    return buildList {
        if (report != AssociationReport.modern) addAll(legacyParts(parameters))
        if (report != AssociationReport.legacy) {
            add(AssociationReportPart("association", MODERN_EXTENSION) { writeModernStatistics(it) })
            add(AssociationReportPart("association_effects", MODERN_EXTENSION) { writeModernEffects(it) })
        }
    }
}

private fun AssociationTable.legacyParts(parameters: Map<String, String>): List<AssociationReportPart> =
    when (provenance.operation) {
        "glm" -> glmParts(parameters)
        "mlm" -> if (parameters["outputFile"] != null) emptyList() else mlmParts(parameters)
        else -> throw IllegalArgumentException("No TASSEL 5 report for a '${provenance.operation}' result")
    }

private fun AssociationTable.glmParts(parameters: Map<String, String>): List<AssociationReportPart> {
    val layout = if (parameters["genotypeComponent"] == GlmGenotypeComponent.ReferenceProbability.name) {
        GlmLayout.ReferenceProbability
    } else {
        GlmLayout.Genotype
    }
    val permutations = provenance.permutations != null
    val appendAddDom = parameters["appendAddDom"] == "true"
    val saveToFile = parameters["saveToFile"] == "true"
    return buildList {
        if (!saveToFile || parameters["siteFile"] == null) {
            add(
                AssociationReportPart("glm_stats", LEGACY_EXTENSION) {
                    writeGlmStatistics(it, layout, permutations = permutations, appendAddDom = appendAddDom)
                },
            )
        }
        if (!saveToFile || parameters["alleleFile"] == null) {
            add(AssociationReportPart("glm_genotypes", LEGACY_EXTENSION) { writeGlmEffects(it, layout) })
        }
    }
}

private fun AssociationTable.mlmParts(parameters: Map<String, String>): List<AssociationReportPart> = buildList {
    add(AssociationReportPart("mlm_statistics", LEGACY_EXTENSION) { writeMlmStatistics(it) })
    add(AssociationReportPart("mlm_effects", LEGACY_EXTENSION) { writeMlmEffects(it) })
    val compression = parameters["compression"]
    if (compression != null && compression != MlmCompressionLevel.None.name) {
        add(AssociationReportPart("mlm_compression", LEGACY_EXTENSION) { writeMlmCompression(it) })
    }
    val used = HashSet<String>()
    for (residuals in mlmResiduals()) {
        val trait = fileNamePart(residuals.attributes[1].name)
        var name = "residuals_$trait"
        var copy = 1
        while (!used.add(name)) name = "residuals_${trait}_${++copy}"
        add(AssociationReportPart(name, LEGACY_EXTENSION) { residuals.writeDelimited(it) })
    }
}

/** [text] with every character other than a letter, a digit, `.`, `-`, or `_` replaced by `_`. */
private fun fileNamePart(text: String): String =
    text.map { if (it.isLetterOrDigit() || it == '.' || it == '-' || it == '_') it else '_' }.joinToString("")
