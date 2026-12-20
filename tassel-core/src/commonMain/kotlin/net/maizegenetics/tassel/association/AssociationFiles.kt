package net.maizegenetics.tassel.association

import kotlinx.io.RawSource
import kotlinx.io.Sink
import kotlinx.io.buffered
import kotlinx.io.files.Path
import kotlinx.io.files.SystemFileSystem
import kotlinx.io.readLine
import kotlinx.io.writeString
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
 */
internal interface ReportStream : AssociationSink {
    /** The records go to files, so the table keeps none. */
    val streamsRecords: Boolean

    /** The effects go to files, so the table keeps none. */
    val streamsEffects: Boolean

    /** The files written, in the order they were opened. */
    val files: List<String>

    /**
     * Writes what waits for the end of the scan, such as a header that needs [provenance] or [testing] (each trait's
     * lambda GC, and the adjusted p-values of the modern statistics, tassel-6#207), and closes every file.
     */
    fun finish(provenance: AnalysisProvenance, testing: MultipleTesting?)

    /**
     * Closes every file and deletes the ones the stream created, after a failed or cancelled run, so no partial report
     * is left behind ([OpenedFiles.discard]). When one delete fails, it makes the rest and then throws that failure.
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
 * creates nothing and leaves every file as it was (tassel-6#304). If creating a file fails, the files created before it
 * are deleted.
 */
private fun <T : ReportStream> openStream(profile: AssociationProfile?, create: (OpenedFiles) -> T): T {
    val opened = OpenedFiles(profile)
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
    traits: List<String>,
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

    /**
     * A chunk is a site block of every trait, marker by marker, and TASSEL 5's reports list trait by trait, so the first
     * trait's rows go straight to the file and each other trait's to a spill file that [finish] appends in trait order.
     */
    override suspend fun accept(chunk: AssociationChunk) {
        legacyStatistics?.let { file ->
            val text = profile.stage(AssociationStage.Format) {
                TraitText(traitIndex.size).also { text ->
                    for (tests in markerTests(chunk.records.asSequence())) {
                        if (!tests.main.reportedByTassel5()) continue
                        text[traitIndex.getValue(tests.main.trait)].appendLine(
                            glmStatisticsCells(tests, layout, NumberForm.Full, permutations, appendAddDom),
                            '\t',
                        )
                    }
                }
            }
            text.writeTo(file)
        }
        modernStatistics?.let { file ->
            file.write(0, format { for (r in chunk.records) appendLine(modernCells(r), '\t') })
            profile.stage(AssociationStage.Adjust) { adjustments?.add(chunk.records) }
        }
        legacyEffects?.let { file ->
            val text = profile.stage(AssociationStage.Format) {
                TraitText(traitIndex.size).also { text ->
                    for (e in chunk.effects) {
                        text[traitIndex.getValue(e.trait)].appendLine(glmEffectCells(e, layout, NumberForm.Full), '\t')
                    }
                }
            }
            text.writeTo(file)
        }
        modernEffects?.let { file ->
            file.write(0, format { for (e in chunk.effects) appendLine(modernEffectCells(e), '\t') })
        }
        opened.flush()
    }

    private inline fun format(rows: StringBuilder.() -> Unit): String =
        profile.stage(AssociationStage.Format) { buildString(rows) }

    override fun finish(provenance: AnalysisProvenance, testing: MultipleTesting?) = opened.finish(
        header = { file ->
            if (file == modernStatistics) modernStatisticsHeader(provenance, testing?.inflation.orEmpty()) else null
        },
        rewrite = { file -> if (file == modernStatistics) adjustments?.rewrite(testing) else null },
    )

    override fun discard() = opened.discard()

    companion object {
        /**
         * Creates the files of [files] and writes their headers but the modern statistics', which [finish] writes;
         * [provenance] is the modern reports', [correction] the run's, and [profile] gets the stages.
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
        ): GlmReportStream = openStream(profile) {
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
            statistics?.let { file ->
                file.write(0, format { mlmNullModelCells(model, NumberForm.Full)?.let { appendLine(it, '\t') } })
            }
            compressionReport?.write(
                0,
                format { mlmCompressionRows(model, NumberForm.Full).forEach { appendLine(it, '\t') } },
            )
            if (legacy && model.failure == null) {
                val path = partPath(base, residualNames.next(model.trait), LEGACY_EXTENSION, siblings)
                opened.writeWhole(path) { mlmResiduals(model).writeDelimited(it) }
            }
        }
        statistics?.let { file ->
            file.write(
                0,
                format {
                    for (tests in markerTests(chunk.records.asSequence())) {
                        if (!tests.main.reportedByTassel5()) continue
                        appendLine(mlmMarkerCells(tests, models[tests.main.trait], NumberForm.Full), '\t')
                    }
                },
            )
        }
        effects?.write(0, format { for (e in chunk.effects) appendLine(mlmEffectCells(e, NumberForm.Full), '\t') })
        modernStatistics?.write(0, format { for (r in chunk.records) appendLine(modernCells(r), '\t') })
        profile.stage(AssociationStage.Adjust) { adjustments?.add(chunk.records) }
        modernEffects?.write(0, format { for (e in chunk.effects) appendLine(modernEffectCells(e), '\t') })
        opened.flush()
    }

    private inline fun format(rows: StringBuilder.() -> Unit): String =
        profile.stage(AssociationStage.Format) { buildString(rows) }

    override fun finish(provenance: AnalysisProvenance, testing: MultipleTesting?) = opened.finish(
        header = { file ->
            when (file) {
                modernStatistics -> modernStatisticsHeader(provenance, testing?.inflation.orEmpty())
                modernEffects -> modernHeader(ASSOCIATION_EFFECTS_SCHEMA, provenance, MODERN_EFFECT_COLUMNS)
                else -> null
            }
        },
        rewrite = { file -> if (file == modernStatistics) adjustments?.rewrite(testing) else null },
    )

    override fun discard() = opened.discard()

    companion object {
        /**
         * Creates the files of [files]; [compression] adds TASSEL 5's compression report; [correction] is the run's, and
         * [profile] gets the stages.
         */
        fun open(
            files: MlmFiles,
            compression: Boolean,
            correction: PValueCorrection = PValueCorrection.none,
            profile: AssociationProfile? = null,
        ): MlmReportStream = openStream(profile) { MlmReportStream(files, compression, correction, it) }
    }
}

/**
 * `fast-association`'s report streamed to [FastAssociationFiles], as [writeFastAssociation] writes it and in full
 * precision, as TASSEL 5's `writeToFile` writes it ([NumberForm.Full]). A chunk's rows go straight to the file, in the
 * order the scan reports them, and the file is flushed after each chunk, so the stream holds no more than one chunk's
 * rows ([FastAssociationOptions.chunkRecords]) however many pairs are reported. TASSEL 5 queues every row in an
 * unbounded queue for its writer thread instead.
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
        val text = opened.profile.stage(AssociationStage.Format) {
            buildString { for (r in chunk.records) appendLine(fastAssociationCells(r, NumberForm.Full), '\t') }
        }
        report.write(0, text)
        opened.flush()
    }

    override fun finish(provenance: AnalysisProvenance, testing: MultipleTesting?) = opened.finish(header = { null })

    override fun discard() = opened.discard()

    companion object {
        /** Creates the file of [files] and writes its header; [profile] gets the stages. */
        fun open(files: FastAssociationFiles, profile: AssociationProfile? = null): FastAssociationReportStream =
            openStream(profile) { FastAssociationReportStream(files, it) }
    }
}

/**
 * The adjusted p-values of a streamed modern statistics report (tassel-6#207), which are known only once every record
 * is in: remembers each row's family and `log10 p` as the rows are written, 12 bytes a row, and at the end sets each
 * counted row's empty `p_adjusted` and `log10_p_adjusted` cells ([withAdjustedCells]).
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

    /** Rewrites the report's rows, in the order [add] saw them, with [testing]'s values; nothing to do without it. */
    fun rewrite(testing: MultipleTesting?): ((String) -> String)? {
        if (testing == null) return null
        var row = 0
        return { line ->
            val index = row++
            val family = rowFamily[index]
            if (family == NOT_COUNTED) {
                line
            } else {
                val (trait, test) = families[family]
                withAdjustedCells(line, testing.log10Adjusted(trait, test, rowLog10P[index]))
            }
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

/** One chunk's rows of each trait, kept apart so each trait's go to its own segment of a [ReportFile]. */
private class TraitText(traits: Int) {
    private val text = arrayOfNulls<StringBuilder>(traits)

    operator fun get(trait: Int): StringBuilder = text[trait] ?: StringBuilder().also { text[trait] = it }

    fun writeTo(file: ReportFile) = text.forEachIndexed { trait, rows -> if (rows != null) file.write(trait, rows) }
}

/**
 * The files a stream writes (tassel-6#304). A stream claims each report's path as it is built ([open]), which refuses a
 * second use of a path and touches no file; [create] then creates every report claimed, so a stream refused for a
 * duplicate path leaves every file as it was. A small report written whole during the run ([writeWhole]) is claimed and
 * created then. [finish] finishes the reports, and [discard] deletes what this run created and nothing else.
 *
 * Creating a file and writing one whole are [AssociationStage.Write] of [profile]. [delete] removes a file the run
 * created, and is [deleteFile] but in a test.
 */
internal class OpenedFiles(
    val profile: AssociationProfile? = null,
    private val delete: (Path) -> Unit = ::deleteFile,
) {
    private val reports = ArrayList<ReportFile>()
    private val whole = ArrayList<Path>()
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
        ReportFile(claim(name), header, profile, delete).also { reports += it }

    /**
     * Creates every report claimed, in the order claimed, with its directory if that is missing, and writes each header
     * known now. A file already at a report's path is replaced, as TASSEL 5 replaces it.
     */
    fun create() = profile.stage(AssociationStage.Write) {
        for (report in reports) {
            createParent(report.path)
            report.create()
        }
    }

    /** Claims [name] and writes a small report there whole, now. */
    fun writeWhole(name: String, write: (Appendable) -> Unit) = profile.stage(AssociationStage.Write) {
        val path = claim(name)
        createParent(path)
        val text = SinkText(profile.timed(SystemFileSystem.sink(path)).buffered())
        whole += path
        try {
            write(text)
        } finally {
            text.close()
        }
    }

    fun flush() = reports.forEach { it.flush() }

    /**
     * Finishes every report, with the [header] it gives one opened without a header, and each spilled row line
     * through what [rewrite] gives for the report, if anything.
     */
    fun finish(header: (ReportFile) -> String?, rewrite: (ReportFile) -> ((String) -> String)? = { null }) =
        reports.forEach { it.finish(header(it), rewrite(it)) }

    /**
     * Closes every report and deletes the files this run created: each report and spill file it created, and each file
     * it wrote whole. A path the run claimed but could not create, such as a directory, is left as it was, and so is
     * anything that is not a file by the time it is deleted. A file that was at a report's path before the run was
     * replaced when the run created its own, so it is deleted too. When one delete fails, the rest are still made, and
     * then the first failure is thrown with any others suppressed in it.
     */
    fun discard() {
        val cleanup = Cleanup()
        for (report in reports) cleanup.attempt { report.discard() }
        for (path in whole) cleanup.attempt { delete(path) }
        cleanup.rethrow()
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
 * One streamed report, written in segments: segment 0 goes straight to [path] after the header, and any other segment,
 * or every segment when the header is only known at the end (`header = null`), to a spill file beside [path] that
 * [finish] appends in segment order and deletes. Rows of one segment arrive in order. Nothing is written until
 * [create] creates [path].
 *
 * A spill file is named `.<name>.<segment>.part` after [path]'s name, or `.<name>.<segment>-2.part`, `-3`, and so on
 * when something already has that name, so a spill file never replaces a file the run did not create (tassel-6#304).
 *
 * With a [profile] (tassel-6#276), writing to [path] and flushing it is [AssociationStage.Write], writing to a spill file
 * [AssociationStage.Spill], appending the spill files [AssociationStage.Replay], and the rest of [finish]
 * [AssociationStage.Close]; the operating system's writes are counted in the profile's `reportIo` and `spillIo`, and
 * the row lines written in its `rows`. [delete] removes the files it created when it is discarded.
 */
internal class ReportFile(
    val path: Path,
    private val header: String?,
    private val profile: AssociationProfile? = null,
    private val delete: (Path) -> Unit = ::deleteFile,
) {
    private val deferred = header == null
    private var created: SinkText? = null
    private val main: SinkText get() = checkNotNull(created) { "$path is not created" }

    /** The spill file of each segment written to one, each created by this report. */
    private val spills = HashMap<Int, Path>()
    private var finished = false

    /** Creates [path], replacing a file already there, and writes the header if it is known now. */
    fun create() {
        check(created == null) { "$path is already created" }
        val text = SinkText(profile.timed(SystemFileSystem.sink(path)).buffered())
        created = text
        header?.let { text.append(it) }
    }

    private fun newSpill(segment: Int): Path {
        val stem = ".${path.name}.$segment"
        return generateSequence(1) { it + 1 }
            .map { copy -> if (copy == 1) "$stem.part" else "$stem-$copy.part" }
            .map { name -> path.parent?.let { Path(it, name) } ?: Path(name) }
            .first { !SystemFileSystem.exists(it) }
    }

    /** Adds [text], whole rows, to the end of [segment]. */
    fun write(segment: Int, text: CharSequence) {
        check(!finished) { "$path is finished" }
        if (text.isEmpty()) return
        profile?.countRows(text)
        if (segment == 0 && !deferred) {
            profile.stage(AssociationStage.Write) { main.append(text) }
            return
        }
        profile.stage(AssociationStage.Spill) {
            val spill = spills[segment]
            val file = spill ?: newSpill(segment)
            val sink = profile.timed(SystemFileSystem.sink(file, append = spill != null), spill = true).buffered()
            spills[segment] = file
            try {
                sink.writeString(text.toString())
            } finally {
                sink.close()
            }
        }
    }

    fun flush() {
        if (!finished) profile.stage(AssociationStage.Write) { main.flush() }
    }

    /**
     * Writes [header] if this report's was deferred, appends the spill files in segment order, each line through
     * [rewrite] if there is one, and closes [path]. Only spilled rows are rewritten, so a report that rewrites its rows
     * is opened without a header, which spills them all.
     */
    fun finish(header: String?, rewrite: ((String) -> String)? = null) = profile.stage(AssociationStage.Close) {
        check(!finished) { "$path is finished" }
        check(rewrite == null || deferred) { "$path writes rows straight to the file, so they cannot be rewritten" }
        if (deferred) main.append(requireNotNull(header) { "$path needs its header" })
        for (segment in spills.keys.sorted()) {
            val file = spills.getValue(segment)
            profile.stage(AssociationStage.Replay) {
                if (rewrite == null) {
                    val source = SystemFileSystem.source(file)
                    try {
                        main.transferFrom(source)
                    } finally {
                        source.close()
                    }
                } else {
                    val source = SystemFileSystem.source(file).buffered()
                    try {
                        while (true) main.append(rewrite(source.readLine() ?: break)).append('\n')
                    } finally {
                        source.close()
                    }
                }
            }
            SystemFileSystem.delete(file)
        }
        finished = true
        main.close()
    }

    /**
     * Closes [path] and deletes the files this report created: its spill files, and [path] once [create] has created
     * it. Every delete is made when one fails, and then the first failure is thrown.
     */
    fun discard() {
        if (!finished) runCatching { created?.close() }
        finished = true
        val cleanup = Cleanup()
        for (file in spills.values) cleanup.attempt { delete(file) }
        if (created != null) cleanup.attempt { delete(path) }
        cleanup.rethrow()
    }
}

/** Text written to a kotlinx-io [Sink] through a buffer of about [DRAIN_CHARS] characters. */
private class SinkText(private val sink: Sink) : Appendable {
    private val buffer = StringBuilder()

    override fun append(value: Char): Appendable = apply {
        buffer.append(value)
        drainIfFull()
    }

    override fun append(value: CharSequence?): Appendable = apply {
        buffer.append(value)
        drainIfFull()
    }

    override fun append(value: CharSequence?, startIndex: Int, endIndex: Int): Appendable = apply {
        buffer.append(value, startIndex, endIndex)
        drainIfFull()
    }

    private fun drainIfFull() {
        if (buffer.length >= DRAIN_CHARS) drain()
    }

    private fun drain() {
        if (buffer.isEmpty()) return
        sink.writeString(buffer.toString())
        buffer.clear()
    }

    /** Appends everything [source] holds, after the text so far. */
    fun transferFrom(source: RawSource) {
        drain()
        sink.transferFrom(source)
    }

    fun flush() {
        drain()
        sink.flush()
    }

    fun close() {
        try {
            drain()
        } finally {
            sink.close()
        }
    }

    private companion object {
        const val DRAIN_CHARS = 8192
    }
}
