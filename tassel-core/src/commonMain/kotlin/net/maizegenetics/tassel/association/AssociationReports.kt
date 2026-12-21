package net.maizegenetics.tassel.association

import net.maizegenetics.tassel.table.DoubleFormat
import net.maizegenetics.tassel.table.doubleToString
import kotlin.math.pow

/** How a `Double` cell is written. */
internal enum class NumberForm {
    /** TASSEL 5's pipeline `-export`: [DoubleFormat], five digits. */
    Tassel,

    /** TASSEL 5's `saveToFile`, and the modern reports: Java's `Double.toString`, every digit. */
    Full,
    ;

    fun format(value: Double): String = when (this) {
        Tassel -> DoubleFormat.format(value)
        Full -> doubleToString(value)
    }
}

/** Which TASSEL 5 GLM class's layout to write. */
internal enum class GlmLayout {
    /** `DiscreteSitesFELM`: marker classes, with optional add/dom columns. */
    Genotype,

    /** `ReferenceProbabilityFELM`: one dosage, no add/dom tests. */
    ReferenceProbability,
}

private val STATS_START = listOf("Trait", "Marker", "Chr", "Pos", "marker_F", "p")

/**
 * Writes TASSEL 5's GLM statistics report: a header, then one row per (trait, marker), trait by trait, with `\n` line
 * endings including after the last row, as `TableReportUtils` writes it.
 *
 * For [GlmLayout.Genotype] the row's main columns come from the marker's omnibus record, `add_F` and `add_p` from its
 * additive record, and `dom_F` and `dom_p` from its dominance record; a test the table lacks is `NaN`. Columns:
 * `Trait, Marker, Chr, Pos, marker_F, p, [perm_p,] marker_Rsq, add_F, add_p, dom_F, dom_p, marker_df, marker_MS,
 * error_df, error_MS, model_df, model_MS, minorObs[, addEffect, domEffect]`. For [GlmLayout.ReferenceProbability]:
 * `Trait, Marker, Chr, Pos, marker_F, p, [perm_p,] marker_Rsq, marker_df, marker_MS, error_df, error_MS, model_df,
 * model_MS`. Skipped markers TASSEL 5 does not report (see `reportedByTassel5`) have no row.
 *
 * @param permutations Write `perm_p` after `p`.
 * @param appendAddDom Write `addEffect` and `domEffect` last (genotype layout only).
 * @see net.maizegenetics.analysis.association.AbstractFixedEffectLM
 * @see net.maizegenetics.analysis.association.DiscreteSitesFELM
 * @see net.maizegenetics.analysis.association.ReferenceProbabilityFELM
 */
internal fun AssociationTable.writeGlmStatistics(
    out: Appendable,
    layout: GlmLayout = GlmLayout.Genotype,
    form: NumberForm = NumberForm.Tassel,
    permutations: Boolean = false,
    appendAddDom: Boolean = false,
) {
    out.appendLine(glmStatisticsHeader(layout, permutations, appendAddDom), '\t')
    for (tests in markerTests(recordOrder().asSequence().map { get(it) })) {
        if (tests.main.reportedByTassel5()) {
            out.appendLine(glmStatisticsCells(tests, layout, form, permutations, appendAddDom), '\t')
        }
    }
}

/** The header of [writeGlmStatistics]. */
internal fun glmStatisticsHeader(layout: GlmLayout, permutations: Boolean, appendAddDom: Boolean): List<String> {
    val genotype = layout == GlmLayout.Genotype
    return buildList {
        addAll(STATS_START)
        if (permutations) add("perm_p")
        add("marker_Rsq")
        if (genotype) addAll(listOf("add_F", "add_p", "dom_F", "dom_p"))
        addAll(listOf("marker_df", "marker_MS", "error_df", "error_MS", "model_df", "model_MS"))
        if (genotype) add("minorObs")
        if (genotype && appendAddDom) addAll(listOf("addEffect", "domEffect"))
    }
}

/** One row of [writeGlmStatistics]: a marker's omnibus record, with `add_*` and `dom_*` from its other tests. */
internal fun glmStatisticsCells(
    tests: MarkerTests,
    layout: GlmLayout,
    form: NumberForm,
    permutations: Boolean,
    appendAddDom: Boolean,
): List<String> = cellList { glmStatisticsRow(tests, layout, form, permutations, appendAddDom) }

/** [glmStatisticsCells], cell by cell. */
internal fun Cells.glmStatisticsRow(
    tests: MarkerTests,
    layout: GlmLayout,
    form: NumberForm,
    permutations: Boolean,
    appendAddDom: Boolean,
) {
    val genotype = layout == GlmLayout.Genotype
    val (main, additive, dominance) = tests
    text(main.trait)
    text(main.marker)
    text(main.chromosome)
    integer(main.position)
    number(main.statistic, form)
    number(main.p, form)
    if (permutations) number(main.permutationP, form)
    number(main.rSquared, form)
    if (genotype) {
        number(additive?.statistic ?: Double.NaN, form)
        number(additive?.p ?: Double.NaN, form)
        number(dominance?.statistic ?: Double.NaN, form)
        number(dominance?.p ?: Double.NaN, form)
    }
    number(main.numeratorDf, form)
    number(main.markerMeanSquare, form)
    number(main.denominatorDf, form)
    number(main.errorMeanSquare, form)
    number(main.modelDf, form)
    number(main.modelMeanSquare, form)
    if (genotype) integer(main.minorObs)
    if (genotype && appendAddDom) {
        number(additive?.effect ?: Double.NaN, form)
        number(dominance?.effect ?: Double.NaN, form)
    }
}

/** The records of one (trait, marker): its omnibus test, and its additive and dominance tests if it has them. */
internal data class MarkerTests(
    val main: AssociationRecord,
    val additive: AssociationRecord? = null,
    val dominance: AssociationRecord? = null,
)

/**
 * Groups [records], in which each (trait, marker)'s records are adjacent with the omnibus test first, as a scan and
 * [AssociationTable.recordOrder] list them.
 */
internal fun markerTests(records: Sequence<AssociationRecord>): Sequence<MarkerTests> = sequence {
    var group: MarkerTests? = null
    for (record in records) {
        val current = group
        if (current != null && record.trait == current.main.trait && record.markerIndex == current.main.markerIndex) {
            group = when (record.test) {
                AssociationTestKind.Additive -> current.copy(additive = record)
                AssociationTestKind.Dominance -> current.copy(dominance = record)
                else -> current
            }
        } else {
            if (current != null) yield(current)
            group = MarkerTests(record)
        }
    }
    group?.let { yield(it) }
}

/** [markerTests] of a list, by index: calls [action] with each (trait, marker)'s tests in order (tassel-6#279). */
internal inline fun forEachMarkerTests(records: List<AssociationRecord>, action: (MarkerTests) -> Unit) {
    var start = 0
    while (start < records.size) {
        val end = markerGroupEnd(records, start)
        action(markerTestsAt(records, start, end))
        start = end
    }
}

/** Where the (trait, marker) group of [records] that starts at [start] ends: the next group's start. */
internal fun markerGroupEnd(records: List<AssociationRecord>, start: Int): Int {
    val main = records[start]
    var end = start + 1
    while (end < records.size && records[end].trait == main.trait && records[end].markerIndex == main.markerIndex) end++
    return end
}

/** The [MarkerTests] of the group of [records] from [start] to [end], as [markerTests] groups them. */
internal fun markerTestsAt(records: List<AssociationRecord>, start: Int, end: Int): MarkerTests {
    var additive: AssociationRecord? = null
    var dominance: AssociationRecord? = null
    for (i in start + 1 until end) {
        val record = records[i]
        when (record.test) {
            AssociationTestKind.Additive -> additive = record
            AssociationTestKind.Dominance -> dominance = record
            else -> {}
        }
    }
    return MarkerTests(records[start], additive, dominance)
}

/**
 * TASSEL 5's GLM writes a row for every marker it tests, for a monomorphic one (marker df 0), and for one with nothing
 * to test after the fixed effects (`NotEstimable`: marker df 0 or error df 0), but never for a marker its filters
 * (`biallelicOnly`, `minClassSize`) drop. Its MLM drops a `NotEstimable` marker without a row. The other skip reasons
 * are TASSEL 6's and have no row. A GLM marker of a trait the fixed effects fit exactly ([GLM_EXACT_FIT]) keeps the row
 * TASSEL 5 writes for it, with `NaN` where TASSEL 5 writes rounding (tassel-6#253); MLM's failed records have none.
 */
internal fun AssociationRecord.reportedByTassel5(): Boolean = reportedByTassel5(model, status, skipReason, message)

/** [AssociationRecord.reportedByTassel5] from the record's cells, for a pass that does not rebuild records. */
internal fun reportedByTassel5(
    model: AssociationModel,
    status: AssociationStatus,
    skipReason: SkipReason?,
    message: String,
): Boolean = status == AssociationStatus.Ok ||
    skipReason == SkipReason.Monomorphic ||
    (model == AssociationModel.Glm && skipReason == SkipReason.NotEstimable) ||
    (model == AssociationModel.Glm && status == AssociationStatus.Failed && message == GLM_EXACT_FIT)

/**
 * Writes TASSEL 5's GLM genotype-effects report, one row per effect, trait by trait: `Trait, Marker, Chr, Pos, Obs,
 * Allele, Estimate`, or `Trait, Marker, Chr, Pos, Estimate` for [GlmLayout.ReferenceProbability].
 *
 * @see net.maizegenetics.analysis.association.AbstractFixedEffectLM
 */
internal fun AssociationTable.writeGlmEffects(
    out: Appendable,
    layout: GlmLayout = GlmLayout.Genotype,
    form: NumberForm = NumberForm.Tassel,
) {
    out.appendLine(glmEffectsHeader(layout), '\t')
    for (row in effectOrder()) out.appendLine(glmEffectCells(effect(row), layout, form), '\t')
}

/** The header of [writeGlmEffects]. */
internal fun glmEffectsHeader(layout: GlmLayout): List<String> = buildList {
    addAll(listOf("Trait", "Marker", "Chr", "Pos"))
    if (layout == GlmLayout.Genotype) addAll(listOf("Obs", "Allele"))
    add("Estimate")
}

/** One row of [writeGlmEffects]. */
internal fun glmEffectCells(e: AssociationEffect, layout: GlmLayout, form: NumberForm): List<String> =
    cellList { glmEffectRow(e, layout, form) }

/** [glmEffectCells], cell by cell. */
internal fun Cells.glmEffectRow(e: AssociationEffect, layout: GlmLayout, form: NumberForm) {
    text(e.trait)
    text(e.marker)
    text(e.chromosome)
    integer(e.position)
    if (layout == GlmLayout.Genotype) {
        integer(e.observations)
        text(e.allele)
    }
    number(e.estimate, form)
}

/** First line of a modern statistics report. */
internal const val ASSOCIATION_SCHEMA = "#schema=association/3"

/** First line of a modern effects report. */
internal const val ASSOCIATION_EFFECTS_SCHEMA = "#schema=association-effects/1"

internal val MODERN_COLUMNS = listOf(
    "trait", "marker_index", "marker", "chr", "pos", "model", "test", "encoding", "effect_allele",
    "comparison_allele", "observations", "taxa", "allele_count", "allele_frequency", "minor_allele_count",
    "minor_obs", "effect", "standard_error", "ci_lower", "ci_upper", "statistic", "df1", "df2", "p", "log10_p",
    "p_adjusted", "log10_p_adjusted", "r_squared", "marker_ms", "error_ms", "model_df", "model_ms", "perm_p",
    "genetic_variance", "residual_variance", "heritability", "variance_estimation", "log_likelihood", "flags", "status",
    "skip_reason", "message",
)

internal val MODERN_EFFECT_COLUMNS = listOf(
    "trait", "marker_index", "marker", "chr", "pos", "allele", "observations", "estimate", "standard_error",
)

/**
 * Writes the modern report: [ASSOCIATION_SCHEMA], the provenance as `##key=value` lines, each trait's lambda GC as a
 * `##lambda_gc.<trait>=` line (tassel-6#207), a header, and one tab separated row per record with every field of
 * [AssociationRecord] in [MODERN_COLUMNS] order. Numbers are written with every digit, a count or double that does not
 * apply is empty, and `log10_p` is explicit. `p_adjusted` and `log10_p_adjusted` are the run's correction, empty
 * without one. Rows keep append order.
 */
internal fun AssociationTable.writeModernStatistics(out: Appendable) {
    out.append(modernStatisticsHeader(provenance, summary.inflation))
    for (row in 0 until size) out.appendLine(modernCells(get(row)), '\t')
}

/** The lines above the rows of [writeModernStatistics]. */
internal fun modernStatisticsHeader(provenance: AnalysisProvenance, inflation: List<GenomicInflation>): String =
    modernHeader(ASSOCIATION_SCHEMA, provenance, MODERN_COLUMNS, inflationHeaderLines(inflation))

/** Writes the effects in the modern form: [ASSOCIATION_EFFECTS_SCHEMA], provenance, a header, and every field. */
internal fun AssociationTable.writeModernEffects(out: Appendable) {
    out.append(modernHeader(ASSOCIATION_EFFECTS_SCHEMA, provenance, MODERN_EFFECT_COLUMNS))
    for (row in 0 until effectCount) out.appendLine(modernEffectCells(effect(row)), '\t')
}

/**
 * The lines a modern report starts with: [schema], the provenance, [results] (`##` lines of what the run found), and
 * the column names, each ending in `\n`.
 */
internal fun modernHeader(
    schema: String,
    provenance: AnalysisProvenance,
    columns: List<String>,
    results: List<String> = emptyList(),
): String = buildString {
    append(schema).append('\n')
    provenance.headerLines().forEach { append(it).append('\n') }
    results.forEach { append(it).append('\n') }
    appendLine(columns, '\t')
}

/** One row of [writeModernStatistics]. */
internal fun modernCells(r: AssociationRecord): List<String> = cellList { modernRow(r) }

/** [modernCells], cell by cell. */
internal fun Cells.modernRow(r: AssociationRecord) {
    text(r.trait)
    integer(r.markerIndex)
    text(r.marker)
    text(r.chromosome)
    integer(r.position)
    text(MODEL_NAMES[r.model.ordinal])
    text(TEST_NAMES[r.test.ordinal])
    text(r.encoding.name)
    text(r.effectAllele)
    text(r.comparisonAllele)
    count(r.observations)
    count(r.taxa)
    count(r.alleleCount)
    modernNumber(r.alleleFrequency)
    count(r.minorAlleleCount)
    count(r.minorObs)
    modernNumber(r.effect)
    modernNumber(r.standardError)
    modernNumber(r.ciLower)
    modernNumber(r.ciUpper)
    modernNumber(r.statistic)
    modernNumber(r.numeratorDf)
    modernNumber(r.denominatorDf)
    modernNumber(r.p)
    modernNumber(r.log10P)
    modernAdjustedCells(r.log10PAdjusted)
    modernNumber(r.rSquared)
    modernNumber(r.markerMeanSquare)
    modernNumber(r.errorMeanSquare)
    modernNumber(r.modelDf)
    modernNumber(r.modelMeanSquare)
    modernNumber(r.permutationP)
    modernNumber(r.geneticVariance)
    modernNumber(r.residualVariance)
    modernNumber(r.heritability)
    text(VARIANCE_ESTIMATION_NAMES[r.varianceEstimation.ordinal])
    modernNumber(r.logLikelihood)
    text(r.flags)
    text(STATUS_NAMES[r.status.ordinal])
    text(r.skipReason?.name ?: "")
    text(clean(r.message))
}

/** The `p_adjusted` and `log10_p_adjusted` cells of [modernRow] for an adjusted `log10 p` of [log10Adjusted]. */
internal fun Cells.modernAdjustedCells(log10Adjusted: Double) {
    modernNumber(10.0.pow(log10Adjusted))
    modernNumber(log10Adjusted)
}

// The lowercase names the modern report spells its enums with, by ordinal, spelled once rather than once per row.
private val MODEL_NAMES = AssociationModel.entries.map { it.name.lowercase() }
private val TEST_NAMES = AssociationTestKind.entries.map { it.name.lowercase() }
private val VARIANCE_ESTIMATION_NAMES = VarianceEstimation.entries.map { it.name.lowercase() }
private val STATUS_NAMES = AssociationStatus.entries.map { it.name.lowercase() }

/**
 * Where `p_adjusted` is in a row of [writeModernStatistics]; `log10_p_adjusted` follows it. A streamed report writes
 * both empty and fills them in at the end ([LateCells], tassel-6#207).
 */
internal val P_ADJUSTED_COLUMN = MODERN_COLUMNS.indexOf("p_adjusted")

/** One row of [writeModernEffects]. */
internal fun modernEffectCells(e: AssociationEffect): List<String> = cellList { modernEffectRow(e) }

/** [modernEffectCells], cell by cell. */
internal fun Cells.modernEffectRow(e: AssociationEffect) {
    text(e.trait)
    integer(e.markerIndex)
    text(e.marker)
    text(e.chromosome)
    integer(e.position)
    text(e.allele)
    count(e.observations)
    modernNumber(e.estimate)
    modernNumber(e.standardError)
}

private fun clean(text: String): String = text.replace('\t', ' ').replace('\n', ' ').replace('\r', ' ')

internal fun Appendable.appendLine(cells: List<String>, delimiter: Char) {
    cells.forEachIndexed { index, cell ->
        if (index != 0) append(delimiter)
        append(cell)
    }
    append('\n')
}
