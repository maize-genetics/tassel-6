package net.maizegenetics.tassel.association

import net.maizegenetics.tassel.phenotype.AttributeType
import net.maizegenetics.tassel.phenotype.NumericAttribute
import net.maizegenetics.tassel.phenotype.PhenotypeTable
import net.maizegenetics.tassel.phenotype.TaxaAttribute
import net.maizegenetics.tassel.stats.mixed.tassel5MinusTwoLogLikelihood

private val MLM_STATISTICS_HEADER = listOf(
    "Trait", "Marker", "Chr", "Pos", "df", "F", "p", "add_effect", "add_F", "add_p", "dom_effect", "dom_F", "dom_p",
    "errordf", "MarkerR2", "Genetic Var", "Residual Var", "-2LnLikelihood",
)

private val MLM_EFFECTS_HEADER = listOf("Trait", "Marker", "Locus", "Site", "Allele", "Effect", "Obs")

private val MLM_COMPRESSION_HEADER = listOf("Trait", "# groups", "Compression", "-2LnLk", "Var_genetic", "Var_error")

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
    val order = recordOrder()
    var i = 0
    for (trait in traits) {
        val model = models[trait]
        if (model != null && model.failure == null) {
            out.appendLine(
                buildList {
                    addAll(listOf(trait, "None", "", "", "0"))
                    repeat(8) { add(form.format(Double.NaN)) }
                    add(model.residualDf.toString())
                    add(form.format(Double.NaN))
                    add(form.format(model.geneticVariance))
                    add(form.format(model.residualVariance))
                    add(form.format(model.tassel5MinusTwoLogLikelihood))
                },
                '\t',
            )
        }
        while (i < order.size && get(order[i]).trait == trait) {
            val main = get(order[i])
            var additive: AssociationRecord? = null
            var dominance: AssociationRecord? = null
            var j = i + 1
            while (j < order.size) {
                val next = get(order[j])
                if (next.trait != main.trait || next.markerIndex != main.markerIndex) break
                when (next.test) {
                    AssociationTestKind.Additive -> additive = next
                    AssociationTestKind.Dominance -> dominance = next
                    else -> {}
                }
                j++
            }
            i = j
            if (!main.reportedByTassel5()) continue
            out.appendLine(
                listOf(
                    main.trait,
                    main.marker,
                    main.chromosome,
                    main.position.toString(),
                    main.numeratorDf.toInt().toString(),
                    form.format(main.statistic),
                    form.format(main.p),
                    form.format(additive?.effect ?: Double.NaN),
                    form.format(additive?.statistic ?: Double.NaN),
                    form.format(additive?.p ?: Double.NaN),
                    form.format(dominance?.effect ?: Double.NaN),
                    form.format(dominance?.statistic ?: Double.NaN),
                    form.format(dominance?.p ?: Double.NaN),
                    form.format(main.denominatorDf),
                    form.format(main.rSquared),
                    form.format(main.geneticVariance),
                    form.format(main.residualVariance),
                    form.format(
                        if (main.varianceEstimation == VarianceEstimation.EachMarker) {
                            tassel5MinusTwoLogLikelihood(main.logLikelihood, main.denominatorDf.toInt())
                        } else {
                            model?.tassel5MinusTwoLogLikelihood ?: Double.NaN
                        },
                    ),
                ),
                '\t',
            )
        }
    }
}

/**
 * Writes TASSEL 5's MLM effects report, one row per genotype class of each reported marker, trait by trait: `Trait,
 * Marker, Locus, Site, Allele, Effect, Obs`. The last class is the reference and has effect 0.
 *
 * @see net.maizegenetics.analysis.association.CompressedMLMusingDoubleMatrix
 */
internal fun AssociationTable.writeMlmEffects(out: Appendable, form: NumberForm = NumberForm.Tassel) {
    out.appendLine(MLM_EFFECTS_HEADER, '\t')
    for (row in effectOrder()) {
        val e = effect(row)
        out.appendLine(
            listOf(
                e.trait,
                e.marker,
                e.chromosome,
                e.position.toString(),
                e.allele,
                form.format(e.estimate),
                e.observations.toString(),
            ),
            '\t',
        )
    }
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
    for (model in mixedModels) {
        for (level in model.compressionLevels) {
            out.appendLine(
                listOf(
                    model.trait,
                    level.groups.toString(),
                    form.format(level.compression),
                    form.format(level.tassel5MinusTwoLogLikelihood),
                    form.format(level.geneticVariance),
                    form.format(level.residualVariance),
                ),
                '\t',
            )
        }
    }
}

/**
 * TASSEL 5's MLM residuals: one phenotype per trait whose null model was fit, with a `Taxa` column and the trait's
 * residuals `y - X b - Z u` as a `data` attribute, one row per observation (replicated taxa repeat), stored as `Float`
 * as TASSEL 5 stores them. Written with [PhenotypeTable.writeDelimited].
 *
 * @see net.maizegenetics.analysis.association.CompressedMLMusingDoubleMatrix.createResPhenotype
 */
internal fun AssociationTable.mlmResiduals(): List<PhenotypeTable> = mixedModels.filter { it.failure == null }.map {
    PhenotypeTable(
        listOf(
            TaxaAttribute("Taxa", it.residualTaxa),
            NumericAttribute(
                it.trait,
                AttributeType.data,
                FloatArray(it.residuals.size) { i ->
                    it.residuals[i].toFloat()
                },
            ),
        ),
        "Residuals for ${it.trait}.",
    )
}
