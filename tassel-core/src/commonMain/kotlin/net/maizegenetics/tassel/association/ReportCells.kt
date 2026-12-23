package net.maizegenetics.tassel.association

import net.maizegenetics.tassel.table.doubleToString

/**
 * Where the cells of one report row go, one at a time in column order (tassel-6#279): to a list for a front end's
 * table ([cellList]), or straight into a streamed report's text ([RowText]), which spells each cell into its file's
 * buffer without building the row's strings first. Each row is spelled by one function on [Cells], such as
 * [glmStatisticsRow], so both ways spell it the same.
 */
internal interface Cells {
    /** A cell spelled [text]. */
    fun text(text: String)

    /** A cell spelled as `value.toString()` spells it. */
    fun integer(value: Int)
}

/** A cell spelled [value] in [form]. */
internal fun Cells.number(value: Double, form: NumberForm) = text(form.format(value))

/** A modern report's count: empty when it does not apply (negative). */
internal fun Cells.count(value: Int) = if (value < 0) text("") else integer(value)

/** A modern report's number: empty when it does not apply (`NaN`), else every digit. */
internal fun Cells.modernNumber(value: Double) = text(if (value.isNaN()) "" else doubleToString(value))

/** The cells [row] spells, as a list. */
internal inline fun cellList(row: Cells.() -> Unit): List<String> = CellList().apply(row).cells

/** [Cells] kept as strings. */
internal class CellList : Cells {
    val cells = ArrayList<String>()

    override fun text(text: String) {
        cells += text
    }

    override fun integer(value: Int) {
        cells += value.toString()
    }
}
