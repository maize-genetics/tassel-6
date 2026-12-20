package net.maizegenetics.tassel.association

import net.maizegenetics.tassel.phenotype.AttributeType
import net.maizegenetics.tassel.phenotype.NumericAttribute
import net.maizegenetics.tassel.phenotype.PhenotypeTable
import net.maizegenetics.tassel.phenotype.TaxaAttribute
import net.maizegenetics.tassel.stats.mixed.tassel5MinusTwoLogLikelihood

internal val MLM_STATISTICS_HEADER = listOf(
    "Trait", "Marker", "Chr", "Pos", "df", "F", "p", "add_effect", "add_F", "add_p", "dom_effect", "dom_F", "dom_p",
    "errordf", "MarkerR2", "Genetic Var", "Residual Var", "-2LnLikelihood",
)

internal val MLM_EFFECTS_HEADER = listOf("Trait", "Marker", "Locus", "Site", "Allele", "Effect", "Obs")

internal val MLM_COMPRESSION_HEADER = listOf("Trait", "# groups", "Compression", "-2LnLk", "Var_genetic", "Var_error")

/**
 * Writes TASSEL 5's MLM statistics report: a header, then per trait a `None` row for the null model and one row per
 * marker in table order, with `\n` line endings. `df` and the `None` row's `errordf` are integers, as TASSEL 5 writes
 * them; a marker's `add_*` and `dom_*` columns come from its additive and dominance records and are `NaN` without them.
 *
 * `errordf` departs from TASSEL 5 (plan decision Q6, ADR-0029): TASSEL 5's P3D never sets the model df it subtracts, so
 * it prints a marker's observation count, and the `None` row prints `n - (q - 1)`. Here a marker row has the error df
 * its `p` is computed on (`n - p`, the kept observations less the ranks of the base and the marker), and the `None` row
 * the null model's `n - q`. A trait whose null model failed has no rows; its failed records are in the modern report.
 *
 * With variance components re-estimated at every marker (`EachMarker`), a marker row's `Genetic Var`, `Residual Var`, and
 * `-2LnLikelihood` are its own model's, as TASSEL 5 prints them; `-2LnLikelihood` takes TASSEL 5's constant on the
 * marker model's `n - q` error contrasts, which is the row's `errordf`.
 *
 * @see net.maizegenetics.analysis.association.CompressedMLMusingDoubleMatrix
 */
internal fun AssociationTable.writeMlmStatistics(out: Appendable, form: NumberForm = NumberForm.Tassel) {
    out.appendLine(MLM_STATISTICS_HEADER, '\t')
    val models = mixedModels.associateBy { it.trait }
    val pending = traits.iterator()
    var trait: String? = null
    fun next() {
        val name = pending.next()
        trait = name
        models[name]?.let { model -> mlmNullModelCells(model, form)?.let { out.appendLine(it, '\t') } }
    }
    for (tests in markerTests(recordOrder().asSequence().map { get(it) })) {
        val name = tests.main.trait
        while (trait != name) next()
        if (tests.main.reportedByTassel5()) out.appendLine(mlmMarkerCells(tests, models[name], form), '\t')
    }
    while (pending.hasNext()) next()
}

/** The `None` row [writeMlmStatistics] starts a trait with, or null for a trait whose null model failed. */
internal fun mlmNullModelCells(model: MixedModelSummary, form: NumberForm): List<String>? =
    if (model.failure != null) null else cellList { mlmNullModelRow(model, form) }

/** [mlmNullModelCells] of a trait whose null model was fit, cell by cell. */
internal fun Cells.mlmNullModelRow(model: MixedModelSummary, form: NumberForm) {
    require(model.failure == null) { "${model.trait}: the null model failed, so it has no row" }
    text(model.trait)
    text("None")
    text("")
    text("")
    text("0")
    repeat(8) { number(Double.NaN, form) }
    integer(model.residualDf)
    number(Double.NaN, form)
    number(model.geneticVariance, form)
    number(model.residualVariance, form)
    number(model.tassel5MinusTwoLogLikelihood, form)
}

/** A marker row of [writeMlmStatistics]; [model] is its trait's null model. */
internal fun mlmMarkerCells(tests: MarkerTests, model: MixedModelSummary?, form: NumberForm): List<String> =
    cellList { mlmMarkerRow(tests, model, form) }

/** [mlmMarkerCells], cell by cell. */
internal fun Cells.mlmMarkerRow(tests: MarkerTests, model: MixedModelSummary?, form: NumberForm) {
    val (main, additive, dominance) = tests
    text(main.trait)
    text(main.marker)
    text(main.chromosome)
    integer(main.position)
    integer(main.numeratorDf.toInt())
    number(main.statistic, form)
    number(main.p, form)
    number(additive?.effect ?: Double.NaN, form)
    number(additive?.statistic ?: Double.NaN, form)
    number(additive?.p ?: Double.NaN, form)
    number(dominance?.effect ?: Double.NaN, form)
    number(dominance?.statistic ?: Double.NaN, form)
    number(dominance?.p ?: Double.NaN, form)
    number(main.denominatorDf, form)
    number(main.rSquared, form)
    number(main.geneticVariance, form)
    number(main.residualVariance, form)
    number(
        if (main.varianceEstimation == VarianceEstimation.EachMarker) {
            tassel5MinusTwoLogLikelihood(main.logLikelihood, main.denominatorDf.toInt())
        } else {
            model?.tassel5MinusTwoLogLikelihood ?: Double.NaN
        },
        form,
    )
}

/**
 * Writes TASSEL 5's MLM effects report, one row per genotype class of each reported marker, trait by trait: `Trait,
 * Marker, Locus, Site, Allele, Effect, Obs`. The last class is the reference and has effect 0.
 *
 * @see net.maizegenetics.analysis.association.CompressedMLMusingDoubleMatrix
 */
internal fun AssociationTable.writeMlmEffects(out: Appendable, form: NumberForm = NumberForm.Tassel) {
    out.appendLine(MLM_EFFECTS_HEADER, '\t')
    for (row in effectOrder()) out.appendLine(mlmEffectCells(effect(row), form), '\t')
}

/** One row of [writeMlmEffects]. */
internal fun mlmEffectCells(e: AssociationEffect, form: NumberForm): List<String> = cellList { mlmEffectRow(e, form) }

/** [mlmEffectCells], cell by cell. */
internal fun Cells.mlmEffectRow(e: AssociationEffect, form: NumberForm) {
    text(e.trait)
    text(e.marker)
    text(e.chromosome)
    integer(e.position)
    text(e.allele)
    number(e.estimate, form)
    integer(e.observations)
}

/**
 * Writes TASSEL 5's MLM compression report: a header, then per trait every level [MlmCompression.Optimum] tried, in the
 * order tried: `Trait, # groups, Compression, -2LnLk, Var_genetic, Var_error`, with `# groups` the groups asked for
 * and `Compression` the taxa per group. A level whose null model could not be fit has no row, as in TASSEL 5; under
 * [MlmCompression.Custom] the report is the header alone, as TASSEL 5 writes it.
 *
 * @see net.maizegenetics.analysis.association.CompressedMLMusingDoubleMatrix.computeZKZ
 */
internal fun AssociationTable.writeMlmCompression(out: Appendable, form: NumberForm = NumberForm.Tassel) {
    out.appendLine(MLM_COMPRESSION_HEADER, '\t')
    for (model in mixedModels) mlmCompressionRows(model, form).forEach { out.appendLine(it, '\t') }
}

/** The rows of [writeMlmCompression] for one trait, one per level tried. */
internal fun mlmCompressionRows(model: MixedModelSummary, form: NumberForm): List<List<String>> =
    model.compressionLevels.map { level -> cellList { mlmCompressionRow(model, level, form) } }

/** The row of [mlmCompressionRows] for [level] of [model], cell by cell. */
internal fun Cells.mlmCompressionRow(model: MixedModelSummary, level: CompressionLevel, form: NumberForm) {
    text(model.trait)
    integer(level.groups)
    number(level.compression, form)
    number(level.tassel5MinusTwoLogLikelihood, form)
    number(level.geneticVariance, form)
    number(level.residualVariance, form)
}

/**
 * TASSEL 5's MLM residuals: one phenotype per trait whose null model was fit, with a `Taxa` column and the trait's
 * residuals `y - X b - Z u` as a `data` attribute, one row per observation (replicated taxa repeat), stored as `Float`
 * as TASSEL 5 stores them. Written with [PhenotypeTable.writeDelimited].
 *
 * @see net.maizegenetics.analysis.association.CompressedMLMusingDoubleMatrix.createResPhenotype
 */
internal fun AssociationTable.mlmResiduals(): List<PhenotypeTable> =
    mixedModels.filter { it.failure == null }.map { mlmResiduals(it) }

/** One trait's [mlmResiduals]; the trait's null model must have been fit. */
internal fun mlmResiduals(model: MixedModelSummary): PhenotypeTable {
    require(model.failure == null) { "${model.trait}: the null model failed, so there are no residuals" }
    return PhenotypeTable(
        listOf(
            TaxaAttribute("Taxa", model.residualTaxa),
            NumericAttribute(
                model.trait,
                AttributeType.data,
                FloatArray(model.residuals.size) { i -> model.residuals[i].toFloat() },
            ),
        ),
        "Residuals for ${model.trait}.",
    )
}
