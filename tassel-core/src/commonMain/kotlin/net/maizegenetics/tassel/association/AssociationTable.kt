package net.maizegenetics.tassel.association

import net.maizegenetics.tassel.stats.PValueCorrection
import net.maizegenetics.tassel.table.ResultTable

/**
 * Counts of what was tested, always kept in full even when a filter keeps only some rows (ADR-0027). Every record
 * counts once, so an additive or dominance test counts beside its omnibus test.
 */
internal data class AssociationSummary(
    val records: Long = 0,
    val tested: Long = 0,
    val skipped: Map<SkipReason, Long> = emptyMap(),
    val failed: Long = 0,
    /** Each trait's lambda GC over every tested marker (tassel-6#207); empty for `fast-association`. */
    val inflation: List<GenomicInflation> = emptyList(),
) {
    val skippedTotal: Long get() = skipped.values.sum()
}

/**
 * Results of an association scan in primitive columns: about 8 bytes per numeric cell and no object per row, so a
 * million markers cost a few hundred megabytes rather than gigabytes (ADR-0027). Strings are stored once per distinct
 * value.
 *
 * Read-only; make one with [AssociationTableBuilder]. Rows are in the order they were appended, which for a scan is
 * (trait, marker) order; reports write them trait by trait.
 *
 * The type is public because it is what `glm` and `mlm` return. A front end writes it through [reportParts] and shows
 * each report through its [AssociationReportPart.table] (tassel-6#201); the columns themselves stay internal.
 */
class AssociationTable internal constructor(
    private val columns: RecordColumns,
    private val effectColumns: EffectColumns,
    private val strings: StringDictionary,
    internal val provenance: AnalysisProvenance,
    internal val summary: AssociationSummary,
    private val reservedTraits: List<String> = emptyList(),
    /** For MLM, each trait's null model (or why it failed), in trait order; empty for GLM. */
    internal val mixedModels: List<MixedModelSummary> = emptyList(),
    /**
     * The files the run wrote its reports to as it ran (`glm`'s `saveToFile`, `mlm`'s `outputFile`, tassel-6#209;
     * `fast-association`'s `writeToFile`, tassel-6#246), in the order they were opened; the table holds none of their
     * rows, and [reportParts] leaves their reports out.
     */
    val files: List<String> = emptyList(),
) {
    /**
     * What a front end should tell the user about the run (tassel-6#200): each trait whose MLM null model failed, with
     * the reason, or else how many tests failed. TASSEL 5's reports have no row for a failed test; the modern report
     * lists each one with its reason. A `glm` `siteFile` or `alleleFile` without `saveToFile` is also a warning, because
     * TASSEL 5 ignores it and so does TASSEL 6 (tassel-6#209), as is a `fast-association` `outputFile` without
     * `writeToFile` (tassel-6#246). So are the traits `fast-association` does not test because they have no variation
     * outside the base model (tassel-6#246).
     */
    val warnings: List<String>
        get() = buildList {
            val operation = provenance.operation
            val failedModels = mixedModels.mapNotNull { model ->
                model.failure?.let { "$operation: ${model.trait}: $it" }
            }
            addAll(failedModels)
            if (failedModels.isEmpty() && summary.failed > 0) {
                add(
                    "$operation: ${summary.failed} tests failed; the modern report (report = modern or both) gives " +
                        "each reason",
                )
            }
            val parameters = provenance.parameters
            if (operation == "glm" && parameters["saveToFile"] != "true") {
                val ignored = listOf("siteFile", "alleleFile").filter { parameters[it] != null }
                if (ignored.isNotEmpty()) {
                    add(
                        "glm: ${ignored.joinToString(" and ")} ${if (ignored.size == 1) "is" else "are"} written " +
                            "only with saveToFile, as in TASSEL 5; nothing was written there",
                    )
                }
            }
            val correction = parameters["correction"]
            val legacyOnly = (parameters["report"] ?: AssociationReport.legacy.name) == AssociationReport.legacy.name
            if (correction != null && correction != PValueCorrection.none.name && legacyOnly) {
                add(
                    "$operation: correction = $correction is written only to the modern report (report = modern or " +
                        "both): TASSEL 5's reports have no column for adjusted p-values",
                )
            }
            provenance.excludedTraits[NO_VARIATION]?.let { traits ->
                add(
                    "$operation: ${if (traits.size == 1) "1 trait has" else "${traits.size} traits have"} no " +
                        "variation left once the mean, factors, and covariates are fitted, and " +
                        "${if (traits.size == 1) "was" else "were"} not tested: ${traitList(traits)}",
                )
            }
            val ignoredOutputFile = parameters["writeToFile"] != "true" && parameters["outputFile"] != null
            if (operation == FAST_ASSOCIATION && ignoredOutputFile) {
                add(
                    "$FAST_ASSOCIATION: outputFile is written only with writeToFile, as in TASSEL 5; nothing was " +
                        "written there",
                )
            }
        }

    /**
     * What a front end should tell the user about the run that is not a warning (tassel-6#207): each trait's lambda GC
     * over every marker the run tested, also when `maxP` kept only some of them or the reports went to files.
     */
    val notes: List<String>
        get() = inflationNotes(provenance.operation, summary.inflation)

    /** Number of records. */
    internal val size: Int get() = columns.size

    /** Number of effect rows. */
    internal val effectCount: Int get() = effectColumns.size

    /** Record [index], rebuilt from the columns. */
    internal operator fun get(index: Int): AssociationRecord {
        require(index in 0 until size) { "Record $index of $size" }
        return columns.record(index, strings)
    }

    /** Effect row [index], rebuilt from the columns. */
    internal fun effect(index: Int): AssociationEffect {
        require(index in 0 until effectCount) { "Effect $index of $effectCount" }
        return effectColumns.effect(index, strings)
    }

    internal val records: Sequence<AssociationRecord> get() = (0 until size).asSequence().map { get(it) }

    internal val effects: Sequence<AssociationEffect> get() = (0 until effectCount).asSequence().map { effect(it) }

    /**
     * Traits in the order reserved by the analysis, then in order of first appearance among the records, then among the
     * effects. The columns note each trait as rows are added, so this reads no rows.
     */
    internal val traits: List<String> by lazy {
        val seen = LinkedHashSet<Int>()
        for (trait in reservedTraits) seen.add(strings.code(trait))
        seen.addAll(columns.traitCodes)
        seen.addAll(effectColumns.traitCodes)
        seen.map { strings[it] }
    }

    /** Record rows trait by trait (TASSEL 5's report order), each trait in append order. */
    internal fun recordOrder(): IntArray = runUnpaused { recordOrder {} }

    /** [recordOrder], calling [pause] between slices of [ROW_SLICE] rows. */
    internal suspend fun recordOrder(pause: suspend () -> Unit): IntArray =
        traitMajor(size, pause) { columns.traitCode(it) }

    /** Effect rows trait by trait, each trait in append order. */
    internal fun effectOrder(): IntArray = runUnpaused { effectOrder {} }

    /** [effectOrder], calling [pause] between slices of [ROW_SLICE] rows. */
    internal suspend fun effectOrder(pause: suspend () -> Unit): IntArray =
        traitMajor(effectCount, pause) { effectColumns.traitCode(it) }

    /** The record columns and their strings, for a pass that reads a few cells of many rows ([plotPoints]). */
    internal val recordColumns: RecordColumns get() = columns

    internal val stringDictionary: StringDictionary get() = strings

    // Two passes over the rows, a counting sort by trait. A trait's rank is looked up in an array indexed by its string
    // code, so a row costs no boxing; codes also number the marker names, so that is one int per distinct string.
    private suspend inline fun traitMajor(
        count: Int,
        noinline pause: suspend () -> Unit,
        traitCode: (Int) -> Int,
    ): IntArray {
        val traitNames = traits
        val rank = IntArray(strings.size)
        traitNames.forEachIndexed { index, trait -> rank[strings.code(trait)] = index }
        val start = IntArray(traitNames.size + 1)
        forEachSliced(count, pause) { row -> start[rank[traitCode(row)] + 1]++ }
        for (i in 1 until start.size) start[i] += start[i - 1]
        val order = IntArray(count)
        forEachSliced(count, pause) { row -> order[start[rank[traitCode(row)]]++] = row }
        return order
    }

    /**
     * What the table holds in memory, from the sizes of its arrays: exact for the numeric columns, an estimate for the
     * strings (see [StringDictionary.estimatedBytes]).
     */
    internal val estimatedBytes: Long
        get() = columns.bytes + effectColumns.bytes + strings.estimatedBytes

    /** A small view for display: the main columns of the first [maxRows] records, as a [ResultTable]. */
    internal fun toResultTable(title: String = "Association", maxRows: Int = 1000): ResultTable {
        val names = listOf("Trait", "Marker", "Chr", "Pos", "Test", "Status", "Statistic", "df1", "df2", "p", "log10_p")
        val rows = (0 until minOf(size, maxRows)).map { row ->
            val r = get(row)
            listOf(
                r.trait, r.marker, r.chromosome, r.position, r.test.name, r.status.name,
                r.statistic, r.numeratorDf, r.denominatorDf, r.p, r.log10P,
            )
        }
        return ResultTable(title, names, rows)
    }

    internal companion object {
        /** Builds a table from [records] and [effects] in the order given. */
        fun of(
            records: List<AssociationRecord>,
            effects: List<AssociationEffect> = emptyList(),
            provenance: AnalysisProvenance,
            summary: AssociationSummary = AssociationSummary(),
            mixedModels: List<MixedModelSummary> = emptyList(),
        ): AssociationTable {
            val builder = AssociationTableBuilder()
            records.forEach(builder::append)
            effects.forEach(builder::append)
            return builder.build(provenance, summary, mixedModels)
        }
    }
}

/** Collects records and effects into an [AssociationTable]. Not thread safe: feed it from one coroutine at a time. */
internal class AssociationTableBuilder {
    private val strings = StringDictionary()
    private val columns = RecordColumns()
    private val effectColumns = EffectColumns()
    private var built = false
    private var reserved: List<String> = emptyList()

    val size: Int get() = columns.size

    /** Lists [traits] first, in this order, in [AssociationTable.traits], whether or not they get a row. */
    fun reserveTraits(traits: List<String>) {
        check(columns.size == 0) { "Traits must be reserved before the first record" }
        reserved = traits.distinct()
        reserved.forEach { strings.code(it) }
    }

    fun append(record: AssociationRecord) {
        check(!built) { "The table has been built" }
        columns.add(record, strings)
    }

    fun append(effect: AssociationEffect) {
        check(!built) { "The table has been built" }
        effectColumns.add(effect, strings)
    }

    /**
     * Seals the columns and returns the table. The builder cannot be used again. With [testing], every counted record's
     * `log10PAdjusted` is its value in [testing], which needs the whole run's records, so it is filled in here.
     */
    fun build(
        provenance: AnalysisProvenance,
        summary: AssociationSummary = AssociationSummary(),
        mixedModels: List<MixedModelSummary> = emptyList(),
        files: List<String> = emptyList(),
        testing: MultipleTesting? = null,
    ): AssociationTable {
        check(!built) { "The table has been built" }
        built = true
        if (testing != null && testing.correction != PValueCorrection.none) columns.adjust(testing, strings)
        columns.seal()
        effectColumns.seal()
        return AssociationTable(columns, effectColumns, strings, provenance, summary, reserved, mixedModels, files)
    }
}

internal class RecordColumns {
    private val trait = IntColumn()
    private val markerIndex = IntColumn()
    private val marker = IntColumn()
    private val chromosome = IntColumn()
    private val position = IntColumn()
    private val model = ByteColumn()
    private val test = ByteColumn()
    private val encoding = ByteColumn()
    private val effectAllele = IntColumn()
    private val comparisonAllele = IntColumn()
    private val observations = IntColumn()
    private val taxa = IntColumn()
    private val alleleCount = IntColumn()
    private val alleleFrequency = DoubleColumn()
    private val minorAlleleCount = IntColumn()
    private val minorObs = IntColumn()
    private val effect = DoubleColumn()
    private val standardError = DoubleColumn()
    private val ciLower = DoubleColumn()
    private val ciUpper = DoubleColumn()
    private val statistic = DoubleColumn()
    private val numeratorDf = DoubleColumn()
    private val denominatorDf = DoubleColumn()
    private val p = DoubleColumn()
    private val log10P = DoubleColumn()

    /** Made by the first adjusted value, so a run without a correction pays nothing for it (tassel-6#207). */
    private var log10PAdjusted: DoubleColumn? = null
    private val rSquared = DoubleColumn()
    private val markerMeanSquare = DoubleColumn()
    private val errorMeanSquare = DoubleColumn()
    private val modelDf = DoubleColumn()
    private val modelMeanSquare = DoubleColumn()
    private val permutationP = DoubleColumn()
    private val geneticVariance = DoubleColumn()
    private val residualVariance = DoubleColumn()
    private val heritability = DoubleColumn()
    private val logLikelihood = DoubleColumn()
    private val varianceEstimation = ByteColumn()
    private val flags = IntColumn()
    private val status = ByteColumn()
    private val skipReason = ByteColumn()
    private val message = IntColumn()

    private val doubles = listOf(
        alleleFrequency, effect, standardError, ciLower, ciUpper, statistic, numeratorDf, denominatorDf, p, log10P,
        rSquared, markerMeanSquare, errorMeanSquare, modelDf, modelMeanSquare, permutationP, geneticVariance,
        residualVariance, heritability, logLikelihood,
    )
    private val ints = listOf(
        trait, markerIndex, marker, chromosome, position, effectAllele, comparisonAllele, observations, taxa,
        alleleCount, minorAlleleCount, minorObs, flags, message,
    )
    private val byteColumns = listOf(model, test, encoding, varianceEstimation, status, skipReason)

    private val firstSeenTraits = FirstSeen()

    val size: Int get() = trait.size

    fun traitCode(row: Int): Int = trait[row]

    /** The distinct trait codes of the rows, in order of first appearance. */
    val traitCodes: List<Int> get() = firstSeenTraits.codes

    // Single cells for a pass over many rows that needs a few columns, such as the plots' (tassel-6#202) and a report's
    // row index (tassel-6#242), so that pass does not rebuild a whole record per row.
    fun markerIndexAt(row: Int): Int = markerIndex[row]

    /** [reportedByTassel5] of the record at [row]. */
    fun reportedByTassel5At(row: Int, strings: StringDictionary): Boolean = reportedByTassel5(
        model = AssociationModel.entries[model[row]],
        status = AssociationStatus.entries[status[row]],
        skipReason = skipReason[row].let { if (it == NO_REASON) null else SkipReason.entries[it] },
        message = strings[message[row]],
    )

    fun markerCodeAt(row: Int): Int = marker[row]

    fun chromosomeCodeAt(row: Int): Int = chromosome[row]

    fun positionAt(row: Int): Int = position[row]

    fun isOkAt(row: Int): Boolean = status[row] == AssociationStatus.Ok.ordinal

    fun log10PAt(row: Int): Double = log10P[row]

    /** [AssociationRecord.counted] for [row]'s record, without building it. */
    fun countedAt(row: Int): Boolean = isOkAt(row) && !log10P[row].isNaN()

    /** [log10PAdjusted], made with `NaN` for every row so far if it was not there. */
    private fun adjustedColumn(): DoubleColumn = log10PAdjusted ?: DoubleColumn().also { column ->
        repeat(size) { column.add(Double.NaN) }
        log10PAdjusted = column
    }

    fun add(r: AssociationRecord, strings: StringDictionary) {
        if (log10PAdjusted != null || !r.log10PAdjusted.isNaN()) adjustedColumn().add(r.log10PAdjusted)
        trait.add(strings.code(r.trait).also(firstSeenTraits::note))
        markerIndex.add(r.markerIndex)
        marker.add(strings.code(r.marker))
        chromosome.add(strings.code(r.chromosome))
        position.add(r.position)
        model.add(r.model.ordinal)
        test.add(r.test.ordinal)
        encoding.add(r.encoding.ordinal)
        effectAllele.add(strings.code(r.effectAllele))
        comparisonAllele.add(strings.code(r.comparisonAllele))
        observations.add(r.observations)
        taxa.add(r.taxa)
        alleleCount.add(r.alleleCount)
        alleleFrequency.add(r.alleleFrequency)
        minorAlleleCount.add(r.minorAlleleCount)
        minorObs.add(r.minorObs)
        effect.add(r.effect)
        standardError.add(r.standardError)
        ciLower.add(r.ciLower)
        ciUpper.add(r.ciUpper)
        statistic.add(r.statistic)
        numeratorDf.add(r.numeratorDf)
        denominatorDf.add(r.denominatorDf)
        p.add(r.p)
        log10P.add(r.log10P)
        rSquared.add(r.rSquared)
        markerMeanSquare.add(r.markerMeanSquare)
        errorMeanSquare.add(r.errorMeanSquare)
        modelDf.add(r.modelDf)
        modelMeanSquare.add(r.modelMeanSquare)
        permutationP.add(r.permutationP)
        geneticVariance.add(r.geneticVariance)
        residualVariance.add(r.residualVariance)
        heritability.add(r.heritability)
        logLikelihood.add(r.logLikelihood)
        varianceEstimation.add(r.varianceEstimation.ordinal)
        flags.add(strings.code(r.flags))
        status.add(r.status.ordinal)
        skipReason.add(r.skipReason?.ordinal ?: NO_REASON)
        message.add(strings.code(r.message))
    }

    fun record(row: Int, strings: StringDictionary) = AssociationRecord(
        trait = strings[trait[row]],
        markerIndex = markerIndex[row],
        marker = strings[marker[row]],
        chromosome = strings[chromosome[row]],
        position = position[row],
        model = AssociationModel.entries[model[row]],
        test = AssociationTestKind.entries[test[row]],
        encoding = MarkerEncoding.entries[encoding[row]],
        effectAllele = strings[effectAllele[row]],
        comparisonAllele = strings[comparisonAllele[row]],
        observations = observations[row],
        taxa = taxa[row],
        alleleCount = alleleCount[row],
        alleleFrequency = alleleFrequency[row],
        minorAlleleCount = minorAlleleCount[row],
        minorObs = minorObs[row],
        effect = effect[row],
        standardError = standardError[row],
        ciLower = ciLower[row],
        ciUpper = ciUpper[row],
        statistic = statistic[row],
        numeratorDf = numeratorDf[row],
        denominatorDf = denominatorDf[row],
        p = p[row],
        log10P = log10P[row],
        log10PAdjusted = log10PAdjusted?.get(row) ?: Double.NaN,
        rSquared = rSquared[row],
        markerMeanSquare = markerMeanSquare[row],
        errorMeanSquare = errorMeanSquare[row],
        modelDf = modelDf[row],
        modelMeanSquare = modelMeanSquare[row],
        permutationP = permutationP[row],
        geneticVariance = geneticVariance[row],
        residualVariance = residualVariance[row],
        heritability = heritability[row],
        varianceEstimation = VarianceEstimation.entries[varianceEstimation[row]],
        logLikelihood = logLikelihood[row],
        flags = strings[flags[row]],
        status = AssociationStatus.entries[status[row]],
        skipReason = skipReason[row].let { if (it == NO_REASON) null else SkipReason.entries[it] },
        message = strings[message[row]],
    )

    /** Sets every counted record's `log10PAdjusted` from [testing] ([countedAt]). */
    fun adjust(testing: MultipleTesting, strings: StringDictionary) {
        val column = adjustedColumn()
        for (row in 0 until size) {
            if (!countedAt(row)) continue
            column[row] =
                testing.log10Adjusted(strings[trait[row]], AssociationTestKind.entries[test[row]], log10P[row])
        }
    }

    fun seal() {
        log10PAdjusted?.seal()
        doubles.forEach { it.seal() }
        ints.forEach { it.seal() }
        byteColumns.forEach { it.seal() }
    }

    val bytes: Long
        get() = doubles.sumOf { it.bytes } + (log10PAdjusted?.bytes ?: 0L) + ints.sumOf { it.bytes } +
            byteColumns.sumOf { it.bytes }

    private companion object {
        const val NO_REASON = -1
    }
}

internal class EffectColumns {
    private val trait = IntColumn()
    private val markerIndex = IntColumn()
    private val marker = IntColumn()
    private val chromosome = IntColumn()
    private val position = IntColumn()
    private val allele = IntColumn()
    private val observations = IntColumn()
    private val estimate = DoubleColumn()
    private val standardError = DoubleColumn()

    private val firstSeenTraits = FirstSeen()

    val size: Int get() = trait.size

    fun traitCode(row: Int): Int = trait[row]

    /** The distinct trait codes of the rows, in order of first appearance. */
    val traitCodes: List<Int> get() = firstSeenTraits.codes

    fun add(e: AssociationEffect, strings: StringDictionary) {
        trait.add(strings.code(e.trait).also(firstSeenTraits::note))
        markerIndex.add(e.markerIndex)
        marker.add(strings.code(e.marker))
        chromosome.add(strings.code(e.chromosome))
        position.add(e.position)
        allele.add(strings.code(e.allele))
        observations.add(e.observations)
        estimate.add(e.estimate)
        standardError.add(e.standardError)
    }

    fun effect(row: Int, strings: StringDictionary) = AssociationEffect(
        trait = strings[trait[row]],
        markerIndex = markerIndex[row],
        marker = strings[marker[row]],
        chromosome = strings[chromosome[row]],
        position = position[row],
        allele = strings[allele[row]],
        observations = observations[row],
        estimate = estimate[row],
        standardError = standardError[row],
    )

    fun seal() {
        listOf(trait, markerIndex, marker, chromosome, position, allele, observations).forEach { it.seal() }
        estimate.seal()
        standardError.seal()
    }

    val bytes: Long
        get() = listOf(trait, markerIndex, marker, chromosome, position, allele, observations).sumOf { it.bytes } +
            estimate.bytes + standardError.bytes
}
