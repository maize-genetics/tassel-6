package net.maizegenetics.tassel.association

import net.maizegenetics.tassel.phenotype.PhenotypeTable

/**
 * One report of an association result as rows, for a front end that shows it as a table (tassel-6#201): the header and
 * each row's cells, spelled exactly as [AssociationReportPart.write] writes them. Nothing is written or held as text. A
 * row is rebuilt from the result's columns when asked for, so a view that draws only the rows on screen pays only for
 * those rows.
 *
 * Which rows a report has (TASSEL 5 drops filtered markers and adds a null-model row per MLM trait) is worked out in
 * one pass over the records the first time [rowCount] or [cells] is used, and kept as a few bytes per row.
 */
class ReportTable internal constructor(
    /** The report's header line, cell by cell. */
    val columnNames: List<String>,
    index: () -> ReportRows,
) {
    private val rows by lazy(index)

    /** Rows below the header. */
    val rowCount: Int get() = rows.count

    /** The cells of row [row], in [columnNames] order. */
    fun cells(row: Int): List<String> {
        require(row in 0 until rowCount) { "Row $row of $rowCount" }
        return rows.cells(row)
    }
}

/** How many rows a [ReportTable] has, and how to spell each one. */
internal class ReportRows(val count: Int, val cells: (Int) -> List<String>)

/** [writeGlmStatistics] as rows. */
internal fun AssociationTable.glmStatisticsTable(
    layout: GlmLayout,
    permutations: Boolean,
    appendAddDom: Boolean,
    form: NumberForm = NumberForm.Tassel,
) = ReportTable(glmStatisticsHeader(layout, permutations, appendAddDom)) {
    val runs = MarkerRuns(this, recordOrder())
    val kept = IntColumn()
    for (run in 0 until runs.size) if (runs.main(run).reportedByTassel5()) kept.add(run)
    ReportRows(kept.size) { row ->
        glmStatisticsCells(runs.tests(kept[row]), layout, form, permutations, appendAddDom)
    }
}

/** [writeGlmEffects] as rows. */
internal fun AssociationTable.glmEffectsTable(layout: GlmLayout, form: NumberForm = NumberForm.Tassel) =
    ReportTable(glmEffectsHeader(layout)) {
        val order = effectOrder()
        ReportRows(order.size) { row -> glmEffectCells(effect(order[row]), layout, form) }
    }

/**
 * [writeMlmStatistics] as rows: per trait, its null model's `None` row when the model was fit, then its reported
 * markers, in the order the writer visits them.
 */
internal fun AssociationTable.mlmStatisticsTable(form: NumberForm = NumberForm.Tassel) =
    ReportTable(MLM_STATISTICS_HEADER) {
        val runs = MarkerRuns(this, recordOrder())
        val modelOf = mixedModels.withIndex().associate { (index, model) -> model.trait to index }
        // A run's index, or -1 - i for the `None` row of mixedModels[i].
        val entries = IntColumn()
        val pending = traits.iterator()
        var trait: String? = null
        fun next() {
            val name = pending.next()
            trait = name
            modelOf[name]?.let { index -> if (mixedModels[index].failure == null) entries.add(-1 - index) }
        }
        for (run in 0 until runs.size) {
            val main = runs.main(run)
            while (trait != main.trait) next()
            if (main.reportedByTassel5()) entries.add(run)
        }
        while (pending.hasNext()) next()
        ReportRows(entries.size) { row ->
            val entry = entries[row]
            if (entry < 0) {
                checkNotNull(mlmNullModelCells(mixedModels[-1 - entry], form))
            } else {
                val tests = runs.tests(entry)
                mlmMarkerCells(tests, modelOf[tests.main.trait]?.let { mixedModels[it] }, form)
            }
        }
    }

/** [writeMlmEffects] as rows. */
internal fun AssociationTable.mlmEffectsTable(form: NumberForm = NumberForm.Tassel) = ReportTable(MLM_EFFECTS_HEADER) {
    val order = effectOrder()
    ReportRows(order.size) { row -> mlmEffectCells(effect(order[row]), form) }
}

/** [writeMlmCompression] as rows. There is one per level tried, a handful per trait, so they are built at once. */
internal fun AssociationTable.mlmCompressionTable(form: NumberForm = NumberForm.Tassel) =
    ReportTable(MLM_COMPRESSION_HEADER) {
        val rows = mixedModels.flatMap { mlmCompressionRows(it, form) }
        ReportRows(rows.size, rows::get)
    }

/** [writeModernStatistics] as rows, without the schema and provenance lines above the header. */
internal fun AssociationTable.modernStatisticsTable() =
    ReportTable(MODERN_COLUMNS) { ReportRows(size) { row -> modernCells(get(row)) } }

/** [writeModernEffects] as rows, without the schema and provenance lines above the header. */
internal fun AssociationTable.modernEffectsTable() =
    ReportTable(MODERN_EFFECT_COLUMNS) { ReportRows(effectCount) { row -> modernEffectCells(effect(row)) } }

/** [writePhenotypeAnova] as rows: one per trait, a handful at most, so they are built at once. */
internal fun List<PhenotypeAnovaRow>.phenotypeAnovaTable(form: NumberForm = NumberForm.Tassel) =
    ReportTable(PHENOTYPE_ANOVA_COLUMNS) {
        val rows = map { it.cells(form) }
        ReportRows(rows.size, rows::get)
    }

/** A phenotype that [PhenotypeTable.writeDelimited] writes, as rows: a column per attribute, a row per observation. */
internal fun phenotypeReportTable(table: PhenotypeTable) = ReportTable(table.attributes.map { it.name }) {
    ReportRows(table.numberOfObservations) { row -> table.attributes.map { it.format(row) } }
}

/**
 * Each (trait, marker)'s records in [order] as a run of adjacent positions, grouped as [markerTests] groups them: the
 * omnibus record first, then its additive and dominance records.
 */
private class MarkerRuns(private val table: AssociationTable, private val order: IntArray) {
    /** The first position of every run, then `order.size`. */
    private val starts = IntColumn()

    init {
        var trait = ""
        var marker = -1
        for (position in order.indices) {
            val record = table[order[position]]
            if (position == 0 || record.trait != trait || record.markerIndex != marker) {
                starts.add(position)
                trait = record.trait
                marker = record.markerIndex
            }
        }
        starts.add(order.size)
    }

    val size: Int get() = starts.size - 1

    /** The omnibus record of [run]. */
    fun main(run: Int): AssociationRecord = table[order[starts[run]]]

    /** The records of [run]. */
    fun tests(run: Int): MarkerTests =
        markerTests((starts[run] until starts[run + 1]).asSequence().map { table[order[it]] }).single()
}
