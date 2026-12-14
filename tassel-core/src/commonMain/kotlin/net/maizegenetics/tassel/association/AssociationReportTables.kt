package net.maizegenetics.tassel.association

import net.maizegenetics.tassel.phenotype.PhenotypeTable

/**
 * One report of an association result as rows, for a front end that shows it as a table (tassel-6#201): the header and
 * each row's cells, spelled exactly as [AssociationReportPart.write] writes them. Nothing is written or held as text. A
 * row is rebuilt from the result's columns when asked for, so a view that draws only the rows on screen pays only for
 * those rows.
 *
 * Which rows a report has (TASSEL 5 drops filtered markers and adds a null-model row per MLM trait) is its row index:
 * a few passes over a few cells of each record, kept as a few bytes per row. [prepare] builds it in slices; otherwise
 * the first use of [rowCount] or [cells] builds it in one piece.
 */
class ReportTable internal constructor(
    /** The report's header line, cell by cell. */
    val columnNames: List<String>,
    private val index: suspend (pause: suspend () -> Unit) -> ReportRows,
) {
    private var rows: ReportRows? = null

    /** Rows below the header. */
    val rowCount: Int get() = rows().count

    /** The cells of row [row], in [columnNames] order. */
    fun cells(row: Int): List<String> {
        require(row in 0 until rowCount) { "Row $row of $rowCount" }
        return rows().cells(row)
    }

    /**
     * Builds the row index now, if nothing has, calling [pause] between slices of rows, so a front end on the browser's
     * one thread can let the page draw while a million-record report is indexed (tassel-6#242). Afterwards [rowCount]
     * and [cells] do not wait.
     */
    suspend fun prepare(pause: suspend () -> Unit) {
        if (rows == null) {
            val built = index(pause)
            if (rows == null) rows = built
        }
    }

    private fun rows(): ReportRows = rows ?: runUnpaused { index {} }.also { rows = it }
}

/** How many rows a [ReportTable] has, and how to spell each one. */
internal class ReportRows(val count: Int, val cells: (Int) -> List<String>)

/** [writeGlmStatistics] as rows. */
internal fun AssociationTable.glmStatisticsTable(
    layout: GlmLayout,
    permutations: Boolean,
    appendAddDom: Boolean,
    form: NumberForm = NumberForm.Tassel,
) = ReportTable(glmStatisticsHeader(layout, permutations, appendAddDom)) { pause ->
    val runs = MarkerRuns.of(this, recordOrder(pause), pause)
    val kept = IntColumn()
    forEachSliced(runs.size, pause) { run -> if (runs.reportedByTassel5(run)) kept.add(run) }
    ReportRows(kept.size) { row ->
        glmStatisticsCells(runs.tests(kept[row]), layout, form, permutations, appendAddDom)
    }
}

/** [writeGlmEffects] as rows. */
internal fun AssociationTable.glmEffectsTable(layout: GlmLayout, form: NumberForm = NumberForm.Tassel) =
    ReportTable(glmEffectsHeader(layout)) { pause ->
        val order = effectOrder(pause)
        ReportRows(order.size) { row -> glmEffectCells(effect(order[row]), layout, form) }
    }

/**
 * [writeMlmStatistics] as rows: per trait, its null model's `None` row when the model was fit, then its reported
 * markers, in the order the writer visits them.
 */
internal fun AssociationTable.mlmStatisticsTable(form: NumberForm = NumberForm.Tassel) =
    ReportTable(MLM_STATISTICS_HEADER) { pause ->
        val runs = MarkerRuns.of(this, recordOrder(pause), pause)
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
        forEachSliced(runs.size, pause) { run ->
            val runTrait = runs.trait(run)
            while (trait != runTrait) next()
            if (runs.reportedByTassel5(run)) entries.add(run)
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
internal fun AssociationTable.mlmEffectsTable(form: NumberForm = NumberForm.Tassel) =
    ReportTable(MLM_EFFECTS_HEADER) { pause ->
        val order = effectOrder(pause)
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

/** A phenotype that [PhenotypeTable.writeDelimited] writes, as rows: a column per attribute, a row per observation. */
internal fun phenotypeReportTable(table: PhenotypeTable) = ReportTable(table.attributes.map { it.name }) {
    ReportRows(table.numberOfObservations) { row -> table.attributes.map { it.format(row) } }
}

/**
 * Each (trait, marker)'s records in [order] as a run of adjacent positions, grouped as [markerTests] groups them: the
 * omnibus record first, then its additive and dominance records. Found from the trait and marker cells alone, so
 * indexing a million records builds no record (tassel-6#242).
 *
 * @property starts The first position of every run, then `order.size`.
 */
private class MarkerRuns(
    private val table: AssociationTable,
    private val order: IntArray,
    private val starts: IntColumn,
) {
    val size: Int get() = starts.size - 1

    /** The trait of [run]. */
    fun trait(run: Int): String = table.stringDictionary[table.recordColumns.traitCode(order[starts[run]])]

    /** [reportedByTassel5] of the omnibus record of [run]. */
    fun reportedByTassel5(run: Int): Boolean =
        table.recordColumns.reportedByTassel5At(order[starts[run]], table.stringDictionary)

    /** The records of [run]. */
    fun tests(run: Int): MarkerTests =
        markerTests((starts[run] until starts[run + 1]).asSequence().map { table[order[it]] }).single()

    companion object {
        /** The runs of [order], calling [pause] between slices of rows. */
        suspend fun of(table: AssociationTable, order: IntArray, pause: suspend () -> Unit): MarkerRuns {
            val columns = table.recordColumns
            val starts = IntColumn()
            var trait = -1
            var marker = -1
            forEachSliced(order.size, pause) { position ->
                val row = order[position]
                val rowTrait = columns.traitCode(row)
                val rowMarker = columns.markerIndexAt(row)
                if (position == 0 || rowTrait != trait || rowMarker != marker) {
                    starts.add(position)
                    trait = rowTrait
                    marker = rowMarker
                }
            }
            starts.add(order.size)
            return MarkerRuns(table, order, starts)
        }
    }
}
