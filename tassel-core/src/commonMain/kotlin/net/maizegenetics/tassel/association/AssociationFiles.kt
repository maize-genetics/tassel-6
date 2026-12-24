package net.maizegenetics.tassel.association

import kotlinx.io.IOException
import kotlinx.io.Sink
import kotlinx.io.buffered
import kotlinx.io.files.Path
import kotlinx.io.files.SystemFileSystem
import net.maizegenetics.tassel.stats.PValueCorrection

/**
 * Where `glm`'s `saveToFile` writes as it runs (tassel-6#209): TASSEL 5's statistics report to [siteFile] and its
 * genotype-effects report to [alleleFile], either of which may be null. [report] chooses TASSEL 5's reports, the modern
 * ones, or both, as it does for a front end ([reportParts]).
 *
 * TASSEL 5's report goes to the file name with `.txt` added unless it already ends with `.txt` in any case, as TASSEL 5's
 * `Utils.addSuffixIfNeeded` names it. The modern report goes beside it: the file name less a `.txt` or `.tsv` in any
 * case, with `.tsv` added.
 *
 * @see net.maizegenetics.analysis.association.AbstractFixedEffectLM.initializeReportBuilders
 */
internal class GlmFiles(
    val siteFile: String? = null,
    val alleleFile: String? = null,
    val report: AssociationReport = AssociationReport.legacy,
) {
    init {
        require(siteFile != null || alleleFile != null) { "glm: saveToFile needs siteFile, alleleFile, or both" }
    }
}

/**
 * Where `mlm`'s `outputFile` (TASSEL 5's `-mlmOutputFile`) writes as it runs (tassel-6#209): every report [reportParts]
 * would give a front end, named as the command line names the parts of a result written under the base name [base]:
 * `base.mlm_statistics.txt`, `base.mlm_effects.txt`, `base.mlm_compression.txt` when the kinship is compressed,
 * `base.residuals_<trait>.txt`, `base.association.tsv`, and `base.association_effects.tsv`. A base ending with the
 * extension of a report written, as written, loses it, so `run.txt` gives `run.mlm_statistics.txt`.
 */
internal class MlmFiles(val base: String, val report: AssociationReport = AssociationReport.legacy)

/**
 * Where `fast-association`'s `writeToFile` writes as it runs (tassel-6#246): TASSEL 5's report to [outputFile], with
 * `.txt` added unless it already ends with `.txt` in any case, as TASSEL 5's `TableReportBuilder` names it.
 */
internal class FastAssociationFiles(val outputFile: String)

/**
 * A sink that writes an association scan's reports to files as the chunks arrive (ADR-0027, tassel-6#209), behind the
 * `maxP` filter, so a report holds what the in-memory table would have and the table need not hold it. Every file is
 * flushed after each chunk, which is a site block. With a profile, the text of the rows is [AssociationStage.Format]
 * and the files' stages are [ReportFile]'s (tassel-6#276).
 *
 * Each report is written to a hidden temporary file beside its path and moved over the path only once every report of
 * the stream has finished (tassel-6#308), so until [finish] returns, every report path holds what it held before the
 * run. TASSEL 5 writes its reports in place; the bytes of each report are the same.
 */
internal interface ReportStream : AssociationSink {
    /** The records go to files, so the table keeps none. */
    val streamsRecords: Boolean

    /** The effects go to files, so the table keeps none. */
    val streamsEffects: Boolean

    /** The report paths, in the order they were claimed: never the temporary files the reports are written to. */
    val files: List<String>

    /**
     * Writes what waits for the end of the scan, such as a header that needs [provenance] or [testing] (each trait's
     * lambda GC, and the adjusted p-values of the modern statistics, tassel-6#207), closes every file, and then moves
     * every report over its path ([OpenedFiles.finish]).
     */
    fun finish(provenance: AnalysisProvenance, testing: MultipleTesting?)

    /**
     * Closes every file and deletes the stream's temporary and spill files, after a failed or cancelled run, so no
     * partial report is left behind and every report path holds what it held before the run, unless [finish] had moved
     * its report there before it failed ([OpenedFiles.discard]). When one delete fails, it makes the rest and then
     * throws that failure.
     */
    fun discard()
}

/**
 * Throws [failure], a run's own error, after [discard] has cleaned up after it; whatever [discard] throws is added to
 * [failure] as suppressed, so it never hides the error that stopped the run (tassel-6#304).
 */
internal inline fun rethrowAfterDiscard(failure: Throwable, discard: () -> Unit): Nothing {
    try {
        discard()
    } catch (e: Throwable) {
        failure.addSuppressed(e)
    }
    throw failure
}

/** TASSEL 5's `Utils.addSuffixIfNeeded(name, ".txt")`: `.txt` unless the name ends with it in any case. */
internal fun withTxt(name: String): String =
    if (name.endsWith(LEGACY_EXTENSION, ignoreCase = true)) name else name + LEGACY_EXTENSION

/** The modern report beside TASSEL 5's file [name]: [name] less a `.txt` or `.tsv` in any case, with `.tsv`. */
internal fun besideTsv(name: String): String {
    val stem = listOf(LEGACY_EXTENSION, MODERN_EXTENSION).firstOrNull { name.endsWith(it, ignoreCase = true) }
        ?.let { name.dropLast(it.length) } ?: name
    return stem + MODERN_EXTENSION
}

/**
 * The file of one report [part] written under the base name [base], as the command line's `outputPath` names it: a base
 * that ends with [extension], or else with one of [siblings] (the extensions of the other reports), as written, loses it.
 */
internal fun partPath(base: String, part: String, extension: String, siblings: Set<String>): String {
    val ending = if (base.endsWith(extension)) extension else siblings.firstOrNull { base.endsWith(it) }
    return "${ending?.let { base.dropLast(it.length) } ?: base}.$part$extension"
}

/**
 * Opens the files of a stream that [create] makes, with [profile]'s stages. [create] claims every report's path, and
 * only then are the files created ([OpenedFiles.create]), so a stream refused because two reports would go to one file
 * (tassel-6#304), or because a report path is a directory (tassel-6#308), creates nothing and leaves every file as it
 * was. If creating a file fails, the files created before it are deleted.
 */
private fun <T : ReportStream> openStream(
    profile: AssociationProfile?,
    buffers: ReportBuffers,
    create: (OpenedFiles) -> T,
): T {
    val opened = OpenedFiles(profile, buffers = buffers)
    val stream = create(opened)
    try {
        opened.create()
    } catch (e: Throwable) {
        rethrowAfterDiscard(e) { opened.discard() }
    }
    return stream
}

/**
 * `glm`'s reports streamed to [GlmFiles], as [writeGlmStatistics], [writeGlmEffects], and the modern writers write them;
 * TASSEL 5's in full precision, as its `saveToFile` writes them ([NumberForm.Full]).
 */
internal class GlmReportStream private constructor(
    private val traits: List<String>,
    files: GlmFiles,
    private val layout: GlmLayout,
    private val permutations: Boolean,
    private val appendAddDom: Boolean,
    provenance: AnalysisProvenance,
    correction: PValueCorrection,
    private val opened: OpenedFiles,
) : ReportStream {
    private val traitIndex = traits.withIndex().associate { it.value to it.index }
    private val legacy = files.report != AssociationReport.modern
    private val modern = files.report != AssociationReport.legacy
    private val profile = opened.profile

    private val legacyStatistics = files.siteFile?.takeIf { legacy }?.let {
        opened.open(withTxt(it), line(glmStatisticsHeader(layout, permutations, appendAddDom)))
    }

    // Its header holds each trait's lambda GC and its rows the adjusted p-values, so both wait for the end (#207).
    private val modernStatistics = files.siteFile?.takeIf { modern }?.let { opened.open(besideTsv(it), header = null) }
    private val adjustments = modernStatistics?.let { StreamedAdjustments.of(correction) }
    private val legacyEffects = files.alleleFile?.takeIf { legacy }?.let {
        opened.open(withTxt(it), line(glmEffectsHeader(layout)))
    }
    private val modernEffects = files.alleleFile?.takeIf { modern }?.let {
        opened.open(besideTsv(it), modernHeader(ASSOCIATION_EFFECTS_SCHEMA, provenance, MODERN_EFFECT_COLUMNS))
    }

    override val streamsRecords = files.siteFile != null
    override val streamsEffects = files.alleleFile != null
    override val files: List<String> get() = opened.paths

    // Each trait's rows of the chunk at hand, for TASSEL 5's reports (tassel-6#279).
    private val statisticsRows = TraitRows(traits.size)
    private val effectRows = TraitRows(traits.size)

    /**
     * A chunk is a site block of every trait, marker by marker, and TASSEL 5's reports list trait by trait, so the first
     * trait's rows go straight to the file and each other trait's to a spill file that [finish] appends in trait order.
     * The chunk's rows are indexed by trait and written trait by trait, so one spill file is open at a time and no
     * trait's rows are kept as text (tassel-6#279).
     */
    override suspend fun accept(chunk: AssociationChunk) {
        val records = chunk.records
        legacyStatistics?.let { file ->
            profile.stage(AssociationStage.Format) {
                statisticsRows.clear()
                var start = 0
                while (start < records.size) {
                    statisticsRows.add(start, traitIndex.getValue(records[start].trait))
                    start = markerGroupEnd(records, start)
                }
                statisticsRows.sort()
                for (trait in traits.indices) {
                    if (statisticsRows.range(trait).isEmpty()) continue
                    file.rows(trait) { out ->
                        for (row in statisticsRows.range(trait)) {
                            val first = statisticsRows[row]
                            val tests = markerTestsAt(records, first, markerGroupEnd(records, first))
                            if (tests.main.reportedByTassel5()) {
                                out.row { glmStatisticsRow(tests, layout, NumberForm.Full, permutations, appendAddDom) }
                            }
                        }
                    }
                }
            }
        }
        modernStatistics?.let { file ->
            profile.stage(AssociationStage.Format) {
                file.rows(0) { out -> for (r in records) out.row { modernRow(r) } }
            }
            profile.stage(AssociationStage.Adjust) { adjustments?.add(records) }
        }
        legacyEffects?.let { file ->
            val effects = chunk.effects
            profile.stage(AssociationStage.Format) {
                effectRows.clear()
                for (i in effects.indices) effectRows.add(i, traitIndex.getValue(effects[i].trait))
                effectRows.sort()
                for (trait in traits.indices) {
                    if (effectRows.range(trait).isEmpty()) continue
                    file.rows(trait) { out ->
                        for (row in effectRows.range(trait)) {
                            out.row { glmEffectRow(effects[effectRows[row]], layout, NumberForm.Full) }
                        }
                    }
                }
            }
        }
        modernEffects?.let { file ->
            profile.stage(AssociationStage.Format) {
                file.rows(0) { out -> for (e in chunk.effects) out.row { modernEffectRow(e) } }
            }
        }
        opened.flush()
    }

    override fun finish(provenance: AnalysisProvenance, testing: MultipleTesting?) = opened.finish(
        header = { file ->
            if (file == modernStatistics) modernStatisticsHeader(provenance, testing?.inflation.orEmpty()) else null
        },
        late = { file -> if (file == modernStatistics) adjustments?.late(testing) else null },
    )

    override fun discard() = opened.discard()

    companion object {
        /**
         * Creates the files of [files] and writes their headers but the modern statistics', which [finish] writes;
         * [provenance] is the modern reports', [correction] the run's, [profile] gets the stages, and [buffers] bounds
         * the text held on its way to the files.
         */
        fun open(
            traits: List<String>,
            files: GlmFiles,
            layout: GlmLayout,
            permutations: Boolean,
            appendAddDom: Boolean,
            provenance: AnalysisProvenance,
            correction: PValueCorrection = PValueCorrection.none,
            profile: AssociationProfile? = null,
            buffers: ReportBuffers = ReportBuffers(),
        ): GlmReportStream = openStream(profile, buffers) {
            GlmReportStream(traits, files, layout, permutations, appendAddDom, provenance, correction, it)
        }
    }
}

/**
 * `mlm`'s reports streamed to [MlmFiles], as [writeMlmStatistics], [writeMlmEffects], [writeMlmCompression],
 * [mlmResiduals], and the modern writers write them. A trait's null model arrives in a chunk of its own before the
 * trait's markers ([AssociationChunk.mixedModel]), which gives its `None` row, its compression rows, and its residuals.
 * The modern reports' provenance (the kinship as each trait saw it) is known only at the end, so their rows go to a spill
 * file that [finish] appends after the header. TASSEL 5's reports are in full precision, as its `-mlmOutputFile` writes
 * them ([NumberForm.Full]).
 *
 * Every report's path but the residuals' is claimed when the stream opens. A trait's residuals are named as its null
 * model arrives, and their path cannot be another report's: [ResidualNames] keeps the residuals apart, and every other
 * part's name lacks their `residuals_` prefix (tassel-6#304).
 */
internal class MlmReportStream private constructor(
    files: MlmFiles,
    compression: Boolean,
    correction: PValueCorrection,
    private val opened: OpenedFiles,
) : ReportStream {
    private val legacy = files.report != AssociationReport.modern
    private val modern = files.report != AssociationReport.legacy
    private val siblings = buildSet {
        if (legacy) add(LEGACY_EXTENSION)
        if (modern) add(MODERN_EXTENSION)
    }
    private val base = files.base

    private val statistics = legacyFile("mlm_statistics", MLM_STATISTICS_HEADER)
    private val effects = legacyFile("mlm_effects", MLM_EFFECTS_HEADER)
    private val compressionReport = if (compression) legacyFile("mlm_compression", MLM_COMPRESSION_HEADER) else null
    private val modernStatistics =
        if (modern) opened.open(partPath(base, MODERN_STATISTICS, MODERN_EXTENSION, siblings), header = null) else null
    private val modernEffects =
        if (modern) opened.open(partPath(base, MODERN_EFFECTS, MODERN_EXTENSION, siblings), header = null) else null
    private val adjustments = modernStatistics?.let { StreamedAdjustments.of(correction) }
    private val profile = opened.profile
    private val residualNames = ResidualNames()
    private val models = HashMap<String, MixedModelSummary>()

    override val streamsRecords = true
    override val streamsEffects = true
    override val files: List<String> get() = opened.paths

    private fun legacyFile(part: String, header: List<String>): ReportFile? =
        if (legacy) opened.open(partPath(base, part, LEGACY_EXTENSION, siblings), line(header)) else null

    override suspend fun accept(chunk: AssociationChunk) {
        chunk.mixedModel?.let { model ->
            models[model.trait] = model
            if (model.failure == null) statistics?.rows { out -> out.row { mlmNullModelRow(model, NumberForm.Full) } }
            compressionReport?.rows { out ->
                for (level in model.compressionLevels) out.row { mlmCompressionRow(model, level, NumberForm.Full) }
            }
            if (legacy && model.failure == null) {
                val path = partPath(base, residualNames.next(model.trait), LEGACY_EXTENSION, siblings)
                opened.writeWhole(path) { mlmResiduals(model).writeDelimited(it) }
            }
        }
        val records = chunk.records
        statistics?.rows { out ->
            forEachMarkerTests(records) { tests ->
                if (tests.main.reportedByTassel5()) {
                    out.row { mlmMarkerRow(tests, models[tests.main.trait], NumberForm.Full) }
                }
            }
        }
        effects?.rows { out -> for (e in chunk.effects) out.row { mlmEffectRow(e, NumberForm.Full) } }
        modernStatistics?.rows { out -> for (r in records) out.row { modernRow(r) } }
        profile.stage(AssociationStage.Adjust) { adjustments?.add(records) }
        modernEffects?.rows { out -> for (e in chunk.effects) out.row { modernEffectRow(e) } }
        opened.flush()
    }

    /** Writes rows to the end of [ReportFile]'s first segment, as [AssociationStage.Format]. */
    private inline fun ReportFile.rows(crossinline write: (RowText) -> Unit) =
        profile.stage(AssociationStage.Format) { rows(0) { write(it) } }

    override fun finish(provenance: AnalysisProvenance, testing: MultipleTesting?) = opened.finish(
        header = { file ->
            when (file) {
                modernStatistics -> modernStatisticsHeader(provenance, testing?.inflation.orEmpty())
                modernEffects -> modernHeader(ASSOCIATION_EFFECTS_SCHEMA, provenance, MODERN_EFFECT_COLUMNS)
                else -> null
            }
        },
        late = { file -> if (file == modernStatistics) adjustments?.late(testing) else null },
    )

    override fun discard() = opened.discard()

    companion object {
        /**
         * Creates the files of [files]; [compression] adds TASSEL 5's compression report; [correction] is the run's,
         * [profile] gets the stages, and [buffers] bounds the text held on its way to the files.
         */
        fun open(
            files: MlmFiles,
            compression: Boolean,
            correction: PValueCorrection = PValueCorrection.none,
            profile: AssociationProfile? = null,
            buffers: ReportBuffers = ReportBuffers(),
        ): MlmReportStream = openStream(profile, buffers) { MlmReportStream(files, compression, correction, it) }
    }
}

/**
 * `fast-association`'s report streamed to [FastAssociationFiles], as [writeFastAssociation] writes it and in full
 * precision, as TASSEL 5's `writeToFile` writes it ([NumberForm.Full]). A chunk's rows go straight to the file, in the
 * order the scan reports them, and the file is flushed after each chunk, so a report holds no more than one chunk's
 * records ([FastAssociationOptions.chunkRecords]), or two with a report writer beside it ([ReportWriter], tassel-6#280),
 * and the stream no more than its buffer of row text ([ReportBuffers]), however many pairs are reported. TASSEL 5
 * queues every row in an unbounded queue for its writer thread instead.
 */
internal class FastAssociationReportStream private constructor(
    files: FastAssociationFiles,
    private val opened: OpenedFiles,
) : ReportStream {
    private val report = opened.open(withTxt(files.outputFile), line(FAST_ASSOCIATION_HEADER))

    override val streamsRecords = true
    override val streamsEffects = true
    override val files: List<String> get() = opened.paths

    override suspend fun accept(chunk: AssociationChunk) {
        opened.profile.stage(AssociationStage.Format) {
            report.rows(0) { out -> for (r in chunk.records) out.row { fastAssociationRow(r, NumberForm.Full) } }
        }
        opened.flush()
    }

    override fun finish(provenance: AnalysisProvenance, testing: MultipleTesting?) = opened.finish(header = { null })

    override fun discard() = opened.discard()

    companion object {
        /**
         * Creates the file of [files] and writes its header; [profile] gets the stages, and [buffers] bounds the text held
         * on its way to the file.
         */
        fun open(
            files: FastAssociationFiles,
            profile: AssociationProfile? = null,
            buffers: ReportBuffers = ReportBuffers(),
        ): FastAssociationReportStream = openStream(profile, buffers) { FastAssociationReportStream(files, it) }
    }
}

/**
 * The adjusted p-values of a streamed modern statistics report (tassel-6#207), which are known only once every record
 * is in: remembers each row's family and `log10 p` as the rows are written, 12 bytes a row, and at the end gives each
 * counted row's empty `p_adjusted` and `log10_p_adjusted` cells ([late], [modernAdjustedCells]).
 */
private class StreamedAdjustments {
    private val familyIndex = HashMap<TestFamily, Int>()
    private val families = ArrayList<TestFamily>()
    private val rowFamily = IntColumn()
    private val rowLog10P = DoubleColumn()

    fun add(records: List<AssociationRecord>) {
        for (record in records) {
            if (record.counted) {
                val family = TestFamily(record.trait, record.test)
                rowFamily.add(familyIndex.getOrPut(family) { families.add(family).let { families.size - 1 } })
                rowLog10P.add(record.log10P)
            } else {
                rowFamily.add(NOT_COUNTED)
                rowLog10P.add(Double.NaN)
            }
        }
    }

    /** The cells of the report's rows, in the order [add] saw them, from [testing]; nothing to do without it. */
    fun late(testing: MultipleTesting?): LateCells? {
        if (testing == null) return null
        val adjustments = families.map { testing.adjustment(it) }
        return object : LateCells {
            override val column = P_ADJUSTED_COLUMN

            override fun fills(row: Int) = rowFamily[row] != NOT_COUNTED

            override fun write(row: Int, out: Cells) =
                out.modernAdjustedCells(adjustments[rowFamily[row]]?.get(rowLog10P[row]) ?: Double.NaN)
        }
    }

    companion object {
        private const val NOT_COUNTED = -1

        /** Adjustments for [correction], or null when there is none to make. */
        fun of(correction: PValueCorrection): StreamedAdjustments? =
            if (correction == PValueCorrection.none) null else StreamedAdjustments()
    }
}

private fun line(cells: List<String>): String = buildString { appendLine(cells, '\t') }

/**
 * One chunk's rows by trait (tassel-6#279): each row's first index in the chunk, [add]ed in chunk order with its trait,
 * then [sort]ed stably by trait, so each trait's rows can go to its own segment of a [ReportFile] in turn. Its arrays
 * are kept for the next chunk, so they grow to the largest chunk's rows and no further.
 */
private class TraitRows(traits: Int) {
    private var firsts = IntArray(INITIAL)
    private var traitOf = IntArray(INITIAL)
    private var sorted = IntArray(INITIAL)
    private val bounds = IntArray(traits + 1)
    private val next = IntArray(traits)
    private var size = 0

    fun clear() {
        size = 0
    }

    fun add(first: Int, trait: Int) {
        if (size == firsts.size) {
            firsts = firsts.copyOf(size * 2)
            traitOf = traitOf.copyOf(size * 2)
        }
        firsts[size] = first
        traitOf[size++] = trait
    }

    fun sort() {
        bounds.fill(0)
        for (i in 0 until size) bounds[traitOf[i] + 1]++
        for (trait in 1 until bounds.size) bounds[trait] += bounds[trait - 1]
        bounds.copyInto(next, 0, 0, next.size)
        if (sorted.size < size) sorted = IntArray(firsts.size)
        for (i in 0 until size) sorted[next[traitOf[i]]++] = firsts[i]
    }

    /** Where [trait]'s rows are among the sorted rows. */
    fun range(trait: Int): IntRange = bounds[trait] until bounds[trait + 1]

    /** The first index in the chunk of sorted row [row]. */
    operator fun get(row: Int): Int = sorted[row]

    private companion object {
        const val INITIAL = 64
    }
}

/**
 * The files a stream writes (tassel-6#304, tassel-6#308). A stream claims each report's path as it is built ([open]),
 * which refuses a second use of a path and touches no file; [create] then refuses a report path that is a directory and
 * creates every report claimed, so a refused stream leaves every file as it was. A small report written whole during
 * the run ([writeWhole]) is claimed, checked, and written then.
 *
 * Every report is written to a hidden temporary file beside its path ([TemporaryFile]), and [finish] moves each over
 * its path only once every report has finished, so until then each report path holds what it held before the run, and
 * [discard] after a failed or cancelled run deletes the run's temporary and spill files and nothing else. TASSEL 5
 * writes its reports in place instead, which leaves a partial report at its path when a run stops, and has already
 * replaced the report that was there before.
 *
 * Creating a file and writing one whole are [AssociationStage.Write] of [profile], and moving the reports into place
 * [AssociationStage.Close]. [delete] removes a file the run created, and is [deleteFile] but in a test; [move] renames a
 * finished report over its path, and is [SystemFileSystem]'s `atomicMove` but in a test.
 */
internal class OpenedFiles(
    val profile: AssociationProfile? = null,
    private val delete: (Path) -> Unit = ::deleteFile,
    private val move: (from: Path, to: Path) -> Unit = { from, to -> SystemFileSystem.atomicMove(from, to) },
    private val buffers: ReportBuffers = ReportBuffers(),
) {
    private val reports = ArrayList<ReportFile>()
    private val whole = ArrayList<TemporaryFile>()
    val paths = ArrayList<String>()

    private fun claim(name: String): Path {
        require(name !in paths) { "Two reports would be written to $name" }
        paths += name
        return Path(name)
    }

    private fun createParent(path: Path) {
        path.parent?.let { if (!SystemFileSystem.exists(it)) SystemFileSystem.createDirectories(it) }
    }

    /** Claims [name] for a report that starts with [header] ([ReportFile]); [create] creates it. */
    fun open(name: String, header: String?): ReportFile =
        ReportFile(claim(name), header, profile, delete, buffers).also { reports += it }

    /**
     * Refuses the stream if a report claimed is a directory, which no report could replace, before it creates any file;
     * then creates every report claimed, in the order claimed, with its directory if that is missing, and writes each
     * header known now. A file already at a report's path stays there until [finish].
     *
     * @throws IOException if a report path is a directory.
     */
    fun create() = profile.stage(AssociationStage.Write) {
        for (report in reports) refuseDirectory(report.path)
        for (report in reports) {
            createParent(report.path)
            report.create()
        }
    }

    /**
     * Claims [name] and writes a small report for it whole, now, to a temporary file that [finish] moves over [name].
     *
     * @throws IOException if [name] is a directory.
     */
    fun writeWhole(name: String, write: (Appendable) -> Unit) = profile.stage(AssociationStage.Write) {
        val path = claim(name)
        refuseDirectory(path)
        createParent(path)
        val file = TemporaryFile.beside(path, "")
        val sink = profile.timed(SystemFileSystem.sink(file)).buffered()
        val text = RowText({ sink }, buffers.textChars, profile, AssociationStage.Write)
        whole += TemporaryFile(path, file)
        try {
            write(text)
        } finally {
            text.close()
        }
    }

    fun flush() = reports.forEach { it.flush() }

    /**
     * Finishes every report, with the [header] it gives one opened without a header, and the spilled rows' cells that
     * [late] gives for the report, if any. Only then does it move each report over its path, in the order of [paths],
     * after refusing them all if one is now a directory. If a move fails, its error names the report path, and the
     * reports moved before it stay in place: [discard] deletes only the temporary files left. On Windows, a move fails
     * when another program has the report open.
     *
     * @throws IOException if a report path is a directory, or a report cannot be moved over its path.
     */
    fun finish(header: (ReportFile) -> String?, late: (ReportFile) -> LateCells? = { null }) {
        reports.forEach { it.finish(header(it), late(it)) }
        profile.stage(AssociationStage.Close) {
            for (path in paths) refuseDirectory(Path(path))
            for (report in reports) report.moveIntoPlace(move)
            for (file in whole) file.moveIntoPlace(move)
        }
    }

    /**
     * Closes every report and deletes the files this run created and has not moved into place: each report's temporary
     * and spill files, and the temporary file of each report written whole. A report path is never deleted, so each
     * holds what it held before the run, or the run's report if [finish] moved it there before it failed. Anything
     * that is not a file by the time it is deleted is left as it was. When one delete fails, the rest are still made,
     * and then the first failure is thrown with any others suppressed in it.
     */
    fun discard() {
        val cleanup = Cleanup()
        for (report in reports) cleanup.attempt { report.discard() }
        for (file in whole) cleanup.attempt { file.discard(delete) }
        cleanup.rethrow()
    }
}

/** Throws if [path] is a directory, which a report cannot be moved over (tassel-6#308). */
private fun refuseDirectory(path: Path) {
    if (SystemFileSystem.metadataOrNull(path)?.isDirectory == true) {
        throw IOException("Cannot write a report to $path, which is a directory")
    }
}

/**
 * The hidden temporary [file] a report is written to, beside its [path] (tassel-6#308), until [moveIntoPlace] renames
 * it over [path]. A rename within one directory is atomic, so [path] holds either what it held before or the whole
 * report.
 */
private class TemporaryFile(val path: Path, val file: Path) {
    private var moved = false

    /**
     * Renames [file] over [path] with [move], replacing a file there.
     *
     * @throws IOException naming [path] if the rename fails.
     */
    fun moveIntoPlace(move: (from: Path, to: Path) -> Unit) {
        check(!moved) { "$path is already in place" }
        try {
            move(file, path)
        } catch (e: IOException) {
            throw IOException("Cannot move the finished report to $path: ${e.message}", e)
        }
        moved = true
    }

    /** Deletes [file] with [delete] unless [moveIntoPlace] has moved it. */
    fun discard(delete: (Path) -> Unit) {
        if (!moved) delete(file)
    }

    companion object {
        /**
         * A free name beside the report [path] for one of the run's hidden files: `.<name><infix>.part` after [path]'s
         * name, or `.<name><infix>-2.part`, `-3`, and so on when something already has that name, so the file never
         * replaces one the run did not create (tassel-6#304).
         */
        fun beside(path: Path, infix: String): Path {
            val stem = ".${path.name}$infix"
            return generateSequence(1) { it + 1 }
                .map { copy -> if (copy == 1) "$stem.part" else "$stem-$copy.part" }
                .map { name -> path.parent?.let { Path(it, name) } ?: Path(name) }
                .first { !SystemFileSystem.exists(it) }
        }
    }
}

/** Deletes the file at [path], if a file is there: never a directory. */
internal fun deleteFile(path: Path) {
    if (SystemFileSystem.metadataOrNull(path)?.isRegularFile == true) SystemFileSystem.delete(path, mustExist = false)
}

/** Steps of a cleanup that all run when one fails; [rethrow] then throws the first failure, the others suppressed. */
private class Cleanup {
    private var failure: Throwable? = null

    fun attempt(step: () -> Unit) {
        try {
            step()
        } catch (e: Throwable) {
            val first = failure
            if (first == null) failure = e else first.addSuppressed(e)
        }
    }

    fun rethrow() {
        failure?.let { throw it }
    }
}

/**
 * One streamed report, written in segments to a hidden temporary file beside [path] (tassel-6#308): segment 0 goes
 * straight to the temporary file after the header, and any other segment, or every segment when the header is only
 * known at the end (`header = null`), to a spill file beside [path] that [finish] appends in segment order and deletes.
 * Rows of one segment arrive in order. Nothing is written until [create] creates the temporary file, and [path] is
 * untouched until [moveIntoPlace] renames the finished file over it.
 *
 * The temporary file is named `.<name>.part` after [path]'s name and a spill file `.<name>.<segment>.part`, or
 * `.<name>-2.part` and `.<name>.<segment>-2.part`, `-3`, and so on when something already has that name, so neither
 * replaces a file the run did not create (tassel-6#304, [TemporaryFile.beside]).
 *
 * Rows reach the files as [RowText], whose buffers [buffers] bounds (tassel-6#279). A spill file is open only while
 * [rows] writes to it, so a report keeps its temporary file and at most one spill file open, however many segments it
 * has, and a segment given no rows has no spill file.
 *
 * With a [profile] (tassel-6#276), encoding rows into the temporary file and flushing it is [AssociationStage.Write],
 * opening and writing a spill file [AssociationStage.Spill], appending the spill files [AssociationStage.Replay], and
 * the rest of [finish] [AssociationStage.Close]; the operating system's writes are counted in the profile's `reportIo`
 * and `spillIo`, the files opened in its `files`, and the row lines written in its `rows`. [delete] removes the files
 * it created when it is discarded.
 */
internal class ReportFile(
    val path: Path,
    private val header: String?,
    private val profile: AssociationProfile? = null,
    private val delete: (Path) -> Unit = ::deleteFile,
    private val buffers: ReportBuffers = ReportBuffers(),
) {
    private val deferred = header == null
    private var temporary: TemporaryFile? = null
    private var created: RowText? = null
    private val main: RowText get() = checkNotNull(created) { "$path is not created" }

    /** The spill file of each segment written to one, each created by this report. */
    private val spills = HashMap<Int, Path>()
    private var finished = false

    /** Creates the temporary file beside [path], and writes the header if it is known now. */
    fun create() {
        check(created == null) { "$path is already created" }
        val file = TemporaryFile.beside(path, "")
        val sink = profile.timed(SystemFileSystem.sink(file)).buffered()
        temporary = TemporaryFile(path, file)
        val text = RowText({ sink }, buffers.textChars, profile, AssociationStage.Write)
        text.open()
        created = text
        header?.let { text.append(it) }
    }

    /** Adds [text], whole rows, to the end of [segment]. */
    fun write(segment: Int, text: CharSequence) {
        check(!finished) { "$path is finished" }
        if (text.isEmpty()) return
        profile?.countRows(text)
        rows(segment) { it.append(text) }
    }

    /**
     * Adds the rows [write] gives its [RowText] to the end of [segment]. Segment 0 of a report whose header is known
     * goes straight to the temporary file. Any other segment goes to its spill file, which is opened when the first
     * text goes to it, created then if this report has not written the segment before, and closed before this returns.
     */
    fun rows(segment: Int, write: (RowText) -> Unit) {
        check(!finished) { "$path is finished" }
        if (segment == 0 && !deferred) {
            write(main)
            return
        }
        val text = RowText({ openSpill(segment) }, buffers.textChars, profile, AssociationStage.Spill)
        try {
            write(text)
        } catch (e: Throwable) {
            try {
                text.abandon()
            } catch (closing: Throwable) {
                e.addSuppressed(closing)
            }
            throw e
        }
        profile.stage(AssociationStage.Spill) { text.close() }
    }

    private fun openSpill(segment: Int): Sink {
        val spill = spills[segment]
        val file = spill ?: TemporaryFile.beside(path, ".$segment")
        val sink = profile.timed(SystemFileSystem.sink(file, append = spill != null), spill = true).buffered()
        spills[segment] = file
        return sink
    }

    fun flush() {
        if (!finished) profile.stage(AssociationStage.Write) { main.flush() }
    }

    /**
     * Writes [header] if this report's was deferred, appends the spill files in segment order, with the cells [late]
     * gives filled into the spilled rows ([replayRows]) if it gives any, and closes the temporary file, which
     * [moveIntoPlace] then moves over [path]. Only spilled rows are filled in, so a report that fills in its rows is
     * opened without a header, which spills them all.
     */
    fun finish(header: String?, late: LateCells? = null) = profile.stage(AssociationStage.Close) {
        check(!finished) { "$path is finished" }
        check(late == null || deferred) { "$path writes rows straight to the file, so they cannot be rewritten" }
        if (deferred) main.append(requireNotNull(header) { "$path needs its header" })
        for (segment in spills.keys.sorted()) {
            val file = spills.getValue(segment)
            profile.stage(AssociationStage.Replay) {
                val source = SystemFileSystem.source(file)
                profile?.files?.opened()
                try {
                    if (late ==
                        null
                    ) {
                        main.transferFrom(source)
                    } else {
                        replayRows(source.buffered(), main, late, buffers, profile)
                    }
                } finally {
                    profile?.files?.closed()
                    source.close()
                }
            }
            SystemFileSystem.delete(file)
            spills.remove(segment)
        }
        finished = true
        main.close()
    }

    /**
     * Renames the finished temporary file over [path] with [move] ([TemporaryFile.moveIntoPlace]).
     *
     * @throws IOException naming [path] if the rename fails.
     */
    fun moveIntoPlace(move: (from: Path, to: Path) -> Unit) {
        check(finished) { "$path is not finished" }
        checkNotNull(temporary) { "$path is not created" }.moveIntoPlace(move)
    }

    /**
     * Closes the temporary file and deletes the files this report created: its spill files, and its temporary file
     * unless [moveIntoPlace] has moved it over [path]. [path] itself is never deleted. Every delete is made when one
     * fails, and then the first failure is thrown.
     */
    fun discard() {
        if (!finished) runCatching { created?.close() }
        finished = true
        val cleanup = Cleanup()
        for (file in spills.values) cleanup.attempt { delete(file) }
        temporary?.let { cleanup.attempt { it.discard(delete) } }
        cleanup.rethrow()
    }
}
