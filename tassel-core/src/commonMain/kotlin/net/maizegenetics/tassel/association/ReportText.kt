package net.maizegenetics.tassel.association

import kotlinx.io.RawSource
import kotlinx.io.Sink
import kotlinx.io.Source
import kotlinx.io.writeString

/**
 * How much text a streamed report holds on its way to its files (tassel-6#279). Both bounds hold however many rows a
 * report has; a buffer outgrows its bound only by the one row being written ([textChars]) or the one line being replayed
 * ([replayBytes]).
 *
 * @property textChars The characters of row text a [RowText] holds before it encodes them into its file.
 * @property replayBytes The bytes of spilled rows that [replayRows] reads at a time, and that it collects before it
 *   writes them on.
 */
internal data class ReportBuffers(val textChars: Int = TEXT_CHARS, val replayBytes: Int = REPLAY_BYTES) {
    init {
        require(textChars > 0) { "textChars must be positive: $textChars" }
        require(replayBytes > 0) { "replayBytes must be positive: $replayBytes" }
    }

    private companion object {
        const val TEXT_CHARS = 8192
        const val REPLAY_BYTES = 1 shl 16
    }
}

/**
 * Report text on its way to a file (tassel-6#279). A row's cells are appended straight into one reusable buffer, a tab
 * before each cell but the row's first and a newline after its last ([Cells], [endRow]), so no row is built as a list of
 * strings and no chunk's rows as one string. Once the buffer holds [capacity] characters or more, it is UTF-8 encoded
 * into the file and emptied. Other text, such as a header, is appended whole ([Appendable]).
 *
 * The file is opened by [openFile] when the first text goes to it, so a [RowText] given no text opens no file. Encoding the
 * buffer is [stage] of [profile]; writing bytes, transferring, flushing, and closing are the caller's stage. Each row
 * ended is counted in the profile's rows.
 */
internal class RowText(
    private val openFile: () -> Sink,
    private val capacity: Int,
    private val profile: AssociationProfile?,
    private val stage: AssociationStage,
) : Cells,
    Appendable {
    private val text = StringBuilder()
    private var sink: Sink? = null
    private var cells = 0
    private var closed = false

    private fun sink(): Sink = sink ?: openFile().also { sink = it }

    /** Opens the file now rather than when the first text goes to it. */
    fun open() {
        sink()
    }

    override fun text(text: String) {
        separate()
        this.text.append(text)
    }

    override fun integer(value: Int) {
        separate()
        text.append(value)
    }

    private fun separate() {
        if (cells++ > 0) text.append('\t')
    }

    /** Ends the row whose cells were given since the last row ended. */
    fun endRow() {
        text.append('\n')
        cells = 0
        profile?.countRow()
        drainIfFull()
    }

    /** One row: the cells [cells] gives, then [endRow]. */
    inline fun row(cells: Cells.() -> Unit) {
        cells()
        endRow()
    }

    override fun append(value: Char): Appendable = apply {
        text.append(value)
        drainIfFull()
    }

    override fun append(value: CharSequence?): Appendable = apply {
        text.append(value)
        drainIfFull()
    }

    override fun append(value: CharSequence?, startIndex: Int, endIndex: Int): Appendable = apply {
        text.append(value, startIndex, endIndex)
        drainIfFull()
    }

    private fun drainIfFull() {
        if (text.length >= capacity) profile.stage(stage) { drain() }
    }

    private fun drain() {
        if (text.isEmpty()) return
        profile?.textChars(text.length)
        sink().writeString(text)
        text.clear()
    }

    /** Writes [endIndex] - [startIndex] bytes of [bytes] after the text so far. */
    fun write(bytes: ByteArray, startIndex: Int, endIndex: Int) {
        drain()
        sink().write(bytes, startIndex, endIndex)
    }

    /** Writes everything [source] holds after the text so far. */
    fun transferFrom(source: RawSource) {
        drain()
        sink().transferFrom(source)
    }

    /** Hands everything written so far to the file. */
    fun flush() {
        drain()
        sink?.flush()
    }

    /** Hands everything written so far to the file, if one is open or there is text to write, and closes it. */
    fun close() {
        if (closed) return
        closed = true
        try {
            drain()
        } finally {
            sink?.close()
        }
    }

    /** Closes the file, if one is open, without writing the text not yet written: after a failure. */
    fun abandon() {
        if (closed) return
        closed = true
        text.clear()
        sink?.close()
    }
}

/**
 * Cells of a report's spilled rows that are known only once every row is in, such as the adjusted p-values of a modern
 * statistics report (tassel-6#207), which [replayRows] fills in. Every spilled row leaves the cell at [column] and the
 * one after it empty; rows are counted from 0 over every row spilled, in the order they were written.
 */
internal interface LateCells {
    /** The first of each row's two empty cells, counted from 0. */
    val column: Int

    /** Whether row [row] gets cells; one that does not is replayed as it was written. */
    fun fills(row: Int): Boolean

    /** The two cells of row [row], which [fills]. */
    fun write(row: Int, out: Cells)
}

/**
 * Appends the rows of [source], a spill file, to [main], with each row's empty cells filled in by [late] (tassel-6#279).
 * Rows are handled as UTF-8 bytes, never as strings: tabs and newlines are single bytes in UTF-8 and never part of
 * another character, so a row's cells are found by counting tab bytes. [source] is read [ReportBuffers.replayBytes] at a
 * time, and rows go on to [main] in pieces of about that many bytes, so what this holds is bounded by that size and the
 * longest row. A last row without a newline gets one, as every row has.
 *
 * @throws IllegalArgumentException if a row that [late] fills lacks the two empty cells.
 */
internal fun replayRows(
    source: Source,
    main: RowText,
    late: LateCells,
    buffers: ReportBuffers,
    profile: AssociationProfile?,
) {
    var window = ByteArray(buffers.replayBytes)
    var filled = 0
    var start = 0
    var exhausted = false
    val out = ByteText(buffers.replayBytes)
    var row = 0
    while (true) {
        val newline = window.indexOf(NEWLINE, start, filled)
        if (newline < 0) {
            if (exhausted) break
            // Make room for more: drop the rows replayed, and grow only for a row longer than the window.
            if (start > 0) {
                window.copyInto(window, 0, start, filled)
                filled -= start
                start = 0
            }
            if (filled == window.size) window = window.copyOf(window.size * 2)
            profile?.replayBytes(window.size)
            val read = source.readAtMostTo(window, filled, window.size)
            if (read < 0) exhausted = true else filled += read
            continue
        }
        out.replay(window, start, newline, late, row++)
        start = newline + 1
        if (out.size >= buffers.replayBytes) {
            profile?.replayBytes(out.size)
            main.write(out.bytes, 0, out.size)
            out.size = 0
        }
    }
    if (start < filled) out.replay(window, start, filled, late, row)
    profile?.replayBytes(out.size)
    main.write(out.bytes, 0, out.size)
}

/** Appends the row [start] to [end] of [window], without its newline, filled in as [late] gives row [row], and a newline. */
private fun ByteText.replay(window: ByteArray, start: Int, end: Int, late: LateCells, row: Int) {
    if (!late.fills(row)) {
        append(window, start, end)
        append(NEWLINE)
        return
    }
    var at = start
    repeat(late.column) {
        val tab = window.indexOf(TAB, at, end)
        require(tab >= 0) { "Not a row with empty adjusted cells: ${window.decodeToString(start, end)}" }
        at = tab + 1
    }
    require(end - at >= 2 && window[at] == TAB && window[at + 1] == TAB) {
        "Not a row with empty adjusted cells: ${window.decodeToString(start, end)}"
    }
    append(window, start, at)
    late.write(row, this)
    endCells()
    append(window, at + 1, end)
    append(NEWLINE)
}

private fun ByteArray.indexOf(byte: Byte, startIndex: Int, endIndex: Int): Int {
    for (i in startIndex until endIndex) if (this[i] == byte) return i
    return -1
}

private const val NEWLINE = '\n'.code.toByte()
private const val TAB = '\t'.code.toByte()

/** UTF-8 bytes collected in a growing array, and [Cells] written into them, tab separated. */
private class ByteText(capacity: Int) : Cells {
    var bytes = ByteArray(capacity)
        private set
    var size = 0
    private var cells = 0

    private fun reserve(count: Int) {
        if (size + count > bytes.size) bytes = bytes.copyOf(maxOf(bytes.size * 2, size + count))
    }

    fun append(byte: Byte) {
        reserve(1)
        bytes[size++] = byte
    }

    fun append(from: ByteArray, startIndex: Int, endIndex: Int) {
        reserve(endIndex - startIndex)
        from.copyInto(bytes, size, startIndex, endIndex)
        size += endIndex - startIndex
    }

    /** Ends a run of cells in the middle of a line, so the next cell is a run's first again. */
    fun endCells() {
        cells = 0
    }

    override fun text(text: String) {
        if (cells++ > 0) append(TAB)
        if (text.all { it.code < ASCII }) {
            reserve(text.length)
            for (character in text) bytes[size++] = character.code.toByte()
        } else {
            val encoded = text.encodeToByteArray()
            append(encoded, 0, encoded.size)
        }
    }

    override fun integer(value: Int) = text(value.toString())

    private companion object {
        const val ASCII = 0x80
    }
}
