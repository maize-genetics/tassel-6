package net.maizegenetics.tassel.association

/**
 * TASSEL 5's FastAssociation columns, in its order: `FastMultithreadedAssociationPlugin.initializeOutput`, and
 * `EqtlAssociationPlugin.initializeOutput` for `encoding = additiveDominance`.
 */
internal val FAST_ASSOCIATION_HEADER = listOf("Trait", "Marker", "Chr", "Pos", "df", "r2", "p")

/** The report's part name, after TASSEL 5's `Fast Association_<data set>` data set. */
internal const val FAST_ASSOCIATION_REPORT = "fast_association"

/**
 * One row of [writeFastAssociation]: the trait, the marker's name, chromosome, and position, the marker's degrees of
 * freedom (an integer: `1`, or `2` for an additive + dominance test, where TASSEL 5's `EqtlAssociationPlugin` writes `1`
 * whatever df its p uses; tassel-6#248), the partial R^2, and the p-value.
 */
internal fun fastAssociationCells(record: AssociationRecord, form: NumberForm): List<String> =
    cellList { fastAssociationRow(record, form) }

/** [fastAssociationCells], cell by cell. */
internal fun Cells.fastAssociationRow(record: AssociationRecord, form: NumberForm) {
    text(record.trait)
    text(record.marker)
    text(record.chromosome)
    integer(record.position)
    integer(record.numeratorDf.toInt())
    number(record.rSquared, form)
    number(record.p, form)
}

/**
 * Writes TASSEL 5's FastAssociation report: a header, then one row per reported (trait, marker) pair, with `\n` line
 * endings including after the last row.
 *
 * Rows are in the order the scan reported them: marker by marker, and the traits in their order within a marker. That
 * is TASSEL 5's order when one thread tests the markers, as with `-maxThreads 2`; with more, TASSEL 5's order follows
 * its thread scheduling. A report streamed to a file ([FastAssociationReportStream]) has the same rows in the same
 * order. [NumberForm.Tassel] is TASSEL 5's `-export`, and [NumberForm.Full] its `writeToFile`.
 *
 * @see net.maizegenetics.analysis.association.FastMultithreadedAssociationPlugin
 */
internal fun AssociationTable.writeFastAssociation(out: Appendable, form: NumberForm = NumberForm.Tassel) {
    out.appendLine(FAST_ASSOCIATION_HEADER, '\t')
    for (row in 0 until size) out.appendLine(fastAssociationCells(get(row), form), '\t')
}

/** [writeFastAssociation] as rows. */
internal fun AssociationTable.fastAssociationReportTable(form: NumberForm = NumberForm.Tassel) =
    ReportTable(FAST_ASSOCIATION_HEADER) { ReportRows(size) { row -> fastAssociationCells(get(row), form) } }
