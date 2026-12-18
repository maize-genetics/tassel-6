package net.maizegenetics.tassel.association

/**
 * One report of an [AssociationTable], as a front end writes it to a file of its own (ADR-0027, tassel-6#200).
 *
 * @property name Unique within one result. A TASSEL 5-compatible report is named after the data set TASSEL 5 makes for
 *   it: `GLM_Stats_…` is `glm_stats`, `GLM_Genotypes_…` is `glm_genotypes`, `MLM_statistics_for_…` is
 *   `mlm_statistics`, `MLM_effects_for_…` is `mlm_effects`, `MLM_compression_for_…` is `mlm_compression`, and
 *   `Residuals for EarHT.` is `residuals_EarHT`. The modern reports are `association` and `association_effects`.
 * @property extension `.txt` for a TASSEL 5 report, `.tsv` for a modern one.
 * @property table The report's rows, for a front end that shows it rather than writes it (tassel-6#201). A modern
 *   report's schema and provenance lines are written above the header and are not rows.
 */
class AssociationReportPart internal constructor(
    val name: String,
    val extension: String,
    val table: ReportTable,
    private val writer: (Appendable) -> Unit,
) {
    /** Writes the whole report to [out]. */
    fun write(out: Appendable) = writer(out)
}

/** TASSEL 5's extension for a table export. */
internal const val LEGACY_EXTENSION = ".txt"

/** The extension of a modern report. */
internal const val MODERN_EXTENSION = ".tsv"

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
 * - `fast-association`: `fast_association` ([writeFastAssociation]), TASSEL 5's `Fast Association_…` data set. It has
 *   no `report` parameter, so it has no modern reports.
 *
 * The modern reports are `association` ([writeModernStatistics]) and `association_effects` ([writeModernEffects]).
 *
 * A report that the kernel streamed to a file of its own (plan decision Q4, tassel-6#209) is left out, so a front end
 * never writes a second copy, and the table no longer holds its rows ([streamedReports]): `glm`'s statistics, TASSEL 5's
 * and the modern ones, when `saveToFile` and `siteFile` are set; its effects when `saveToFile` and `alleleFile` are;
 * every `mlm` report when `outputFile` (TASSEL 5's `-mlmOutputFile`, under which it writes them all) is set; and the
 * `fast-association` report when `writeToFile` and `outputFile` are (tassel-6#246).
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
            val streamed = streamedReports(provenance.operation, parameters)
            if (!streamed.statistics) {
                add(
                    AssociationReportPart(MODERN_STATISTICS, MODERN_EXTENSION, modernStatisticsTable()) {
                        writeModernStatistics(it)
                    },
                )
            }
            if (!streamed.effects) {
                add(
                    AssociationReportPart(MODERN_EFFECTS, MODERN_EXTENSION, modernEffectsTable()) {
                        writeModernEffects(it)
                    },
                )
            }
        }
    }
}

/** The name of the modern statistics report. */
internal const val MODERN_STATISTICS = "association"

/** The name of the modern effects report. */
internal const val MODERN_EFFECTS = "association_effects"

/** Which of a run's statistics and effects went to files of their own instead of into its table (tassel-6#209). */
internal data class StreamedReports(val statistics: Boolean, val effects: Boolean)

/**
 * What a `glm`, `mlm`, or `fast-association` run with these [parameters] streamed: `glm`'s statistics when
 * `saveToFile` and `siteFile` are set and its effects when `saveToFile` and `alleleFile` are; everything when `mlm`'s
 * `outputFile` is set, or `fast-association`'s `writeToFile` and `outputFile` both are.
 */
internal fun streamedReports(operation: String, parameters: Map<String, String>): StreamedReports = when (operation) {
    "glm" -> {
        val saveToFile = parameters["saveToFile"] == "true"
        StreamedReports(saveToFile && parameters["siteFile"] != null, saveToFile && parameters["alleleFile"] != null)
    }
    "mlm" -> (parameters["outputFile"] != null).let { StreamedReports(it, it) }
    FAST_ASSOCIATION ->
        (parameters["writeToFile"] == "true" && parameters["outputFile"] != null).let { StreamedReports(it, it) }
    else -> StreamedReports(statistics = false, effects = false)
}

private fun AssociationTable.legacyParts(parameters: Map<String, String>): List<AssociationReportPart> =
    when (provenance.operation) {
        "glm" -> glmParts(parameters)
        "mlm" -> if (parameters["outputFile"] != null) emptyList() else mlmParts(parameters)
        FAST_ASSOCIATION -> if (streamedReports(FAST_ASSOCIATION, parameters).statistics) {
            emptyList()
        } else {
            listOf(
                AssociationReportPart(FAST_ASSOCIATION_REPORT, LEGACY_EXTENSION, fastAssociationReportTable()) {
                    writeFastAssociation(it)
                },
            )
        }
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
    val streamed = streamedReports("glm", parameters)
    return buildList {
        if (!streamed.statistics) {
            val table = glmStatisticsTable(layout, permutations, appendAddDom)
            add(
                AssociationReportPart("glm_stats", LEGACY_EXTENSION, table) {
                    writeGlmStatistics(it, layout, permutations = permutations, appendAddDom = appendAddDom)
                },
            )
        }
        if (!streamed.effects) {
            add(
                AssociationReportPart("glm_genotypes", LEGACY_EXTENSION, glmEffectsTable(layout)) {
                    writeGlmEffects(it, layout)
                },
            )
        }
    }
}

private fun AssociationTable.mlmParts(parameters: Map<String, String>): List<AssociationReportPart> = buildList {
    add(AssociationReportPart("mlm_statistics", LEGACY_EXTENSION, mlmStatisticsTable()) { writeMlmStatistics(it) })
    add(AssociationReportPart("mlm_effects", LEGACY_EXTENSION, mlmEffectsTable()) { writeMlmEffects(it) })
    val compression = parameters["compression"]
    if (compression != null && compression != MlmCompressionLevel.None.name) {
        add(
            AssociationReportPart("mlm_compression", LEGACY_EXTENSION, mlmCompressionTable()) {
                writeMlmCompression(it)
            },
        )
    }
    val names = ResidualNames()
    for (residuals in mlmResiduals()) {
        val name = names.next(residuals.attributes[1].name)
        add(
            AssociationReportPart(name, LEGACY_EXTENSION, phenotypeReportTable(residuals)) {
                residuals.writeDelimited(it)
            },
        )
    }
}

/**
 * Names each trait's residuals report `residuals_<trait>`, in the order asked: a trait name keeps letters, digits, `.`,
 * `-`, and `_`, any other character becomes `_`, and a name already given gets `_2`, `_3`, and so on.
 */
internal class ResidualNames {
    private val used = HashSet<String>()

    fun next(trait: String): String {
        val part = trait.map { if (it.isLetterOrDigit() || it == '.' || it == '-' || it == '_') it else '_' }
            .joinToString("")
        var name = "residuals_$part"
        var copy = 1
        while (!used.add(name)) name = "residuals_${part}_${++copy}"
        return name
    }
}
