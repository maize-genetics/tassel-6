package net.maizegenetics.tassel.association

import net.maizegenetics.tassel.stats.ChiSquaredDistribution
import kotlin.math.pow

/**
 * One trait's marker tests as a Manhattan or QQ plot reads them (tassel-6#202): for each marker the trait was tested
 * at, its chromosome, its position, and the `log10 p` of its main test, read from the result's columns and never
 * recomputed (ADR-0027).
 *
 * The main test of a (trait, marker) is its first record: the omnibus genotype test, which is TASSEL 5's `p` column,
 * or the dosage test of a reference-probability GLM. Additive and dominance tests are not points. A main test that
 * was skipped or failed, or that has no `log10 p` (`NaN`), is not a point either; TASSEL 5 writes `NaN` for a
 * monomorphic marker's `p`, and its plots draw nothing there. A marker that fits the trait exactly is a point, with
 * `p = 0` and a `log10 p` of `-Infinity` (tassel-6#325): the points are the tests a `glm` or `mlm` summary counts.
 *
 * Points keep the table's order for the trait, which is marker order. Nothing is sorted, so markers that are not in
 * genome order stay as they are.
 *
 * @property trait The trait's name.
 * @property chromosomes The chromosome names, in order of first appearance among the points.
 * @property maxP The run's `maxP`. Below 1 the table kept only tests with `p <= maxP`, so the points are not every
 *   test of the trait; [genomicInflation] then comes from the result's summary, or is not defined.
 * @param runInflation The trait's lambda GC from the result's summary (tassel-6#207), or null when the result has
 *   none (`fast-association`).
 * @see net.maizegenetics.analysis.chart.TableReportManhattanDataset
 * @see net.maizegenetics.analysis.chart.TableReportQQDataset
 */
class AssociationPlotPoints internal constructor(
    val trait: String,
    val chromosomes: List<String>,
    private val chromosomeIndices: IntArray,
    private val positions: IntArray,
    private val log10Ps: DoubleArray,
    private val rows: IntArray,
    private val markerName: (row: Int) -> String,
    val maxP: Double,
    private val runInflation: GenomicInflation? = null,
) {
    /** Number of points. */
    val size: Int get() = positions.size

    /** True when every test of the trait is a point or was not testable: the run kept every `p` ([maxP] is 1). */
    val complete: Boolean get() = maxP >= 1.0

    /** Index in [chromosomes] of [point]'s chromosome. */
    fun chromosome(point: Int): Int = chromosomeIndices[point]

    /** Position of [point] on its chromosome, as the genotype table gives it. */
    fun position(point: Int): Int = positions[point]

    /**
     * `log10 p` of [point]'s main test, as the result holds it: at most 0, below `-308` and still finite where `p`
     * underflows, and `-Infinity` for a marker that fits the trait exactly, whose `p` is 0. Never NaN.
     */
    fun log10P(point: Int): Double = log10Ps[point]

    /** The name of [point]'s marker. */
    fun marker(point: Int): String = markerName(rows[point])

    /**
     * The genomic inflation factor `lambda_GC` of the trait over every marker the run tested: the median `p` turned
     * into a 1-df chi-squared statistic, over that statistic's median under the null,
     * `qchisq(1 - median p, 1) / qchisq(0.5, 1)`. That is how `qqman`, GenABEL's `estlambda` (median method), and
     * PLINK report it, whatever the test's own df. An even number of tests takes the mean of the two middle `p`, as
     * R's `median` does.
     *
     * A `glm` or `mlm` result holds it in its summary (tassel-6#207), counted over every tested marker before `maxP`
     * kept only some, so it is defined also when [complete] is false. A result without one (`fast-association`) has
     * the lambda of the points, [pointInflation].
     *
     * NaN when the trait has no tested marker, or when a result without a summary lambda kept only `p <= maxP`.
     * Infinite when the median `p` is 0, as when more than half of the tests are exact fits.
     */
    val genomicInflation: Double by lazy { runInflation?.lambda ?: pointInflation }

    /**
     * `lambda_GC` of the points themselves, as [genomicInflation] defines it: NaN when there are no points, or when the
     * run kept only `p <= maxP` ([complete] is false), since the median of the kept tests is not the median of the
     * tests. Over the same main tests as the summary's lambda, so the two agree when the run kept every `p`.
     */
    internal val pointInflation: Double
        get() = if (!complete || size == 0) Double.NaN else genomicInflation(medianP(log10Ps))
}

/**
 * Each trait's [AssociationPlotPoints], in the result's trait order. A trait with no testable marker is there with
 * no points, so a front end can say so rather than leave it out. Each carries the trait's lambda GC from the result's
 * summary when it has one (tassel-6#207), as [AssociationPlotPoints.genomicInflation].
 *
 * Two passes over the record columns, one to count each trait's points and one to fill them, reading only the cells
 * a point needs, so a million records cost a few arrays and no record objects. [pause] runs every
 * [PLOT_POINTS_SLICE] rows, so a caller on the browser's one thread can let the page draw in between.
 */
suspend fun AssociationTable.plotPoints(pause: suspend () -> Unit = {}): List<AssociationPlotPoints> {
    val columns = recordColumns
    val strings = stringDictionary
    val traitNames = traits
    // Trait codes are string codes, which also number every marker name, so this is one int per distinct string.
    val rank = IntArray(strings.size) { -1 }
    traitNames.forEachIndexed { index, trait -> rank[strings.code(trait)] = index }

    // A record is a main test when it starts a (trait, marker) run in append order; see AssociationRecord.
    fun isPoint(row: Int, previousTrait: Int, previousMarker: Int): Boolean {
        val starts = columns.traitCode(row) != previousTrait || columns.markerIndexAt(row) != previousMarker
        return starts && columns.countedAt(row)
    }

    val counts = IntArray(traitNames.size)
    forEachRun(columns, pause) { row, previousTrait, previousMarker ->
        if (isPoint(row, previousTrait, previousMarker)) counts[rank[columns.traitCode(row)]]++
    }

    val builders = List(traitNames.size) { PointsBuilder(counts[it]) }
    forEachRun(columns, pause) { row, previousTrait, previousMarker ->
        if (isPoint(row, previousTrait, previousMarker)) {
            builders[rank[columns.traitCode(row)]].add(
                row = row,
                chromosome = columns.chromosomeCodeAt(row),
                position = columns.positionAt(row),
                log10P = columns.log10PAt(row),
            )
        }
    }

    val maxP = provenance.parameters["maxP"]?.toDoubleOrNull() ?: 1.0
    val markerName = { row: Int -> strings[columns.markerCodeAt(row)] }
    val inflation = summary.inflation.associateBy { it.trait }
    return traitNames.mapIndexed { index, trait ->
        val builder = builders[index]
        AssociationPlotPoints(
            trait = trait,
            chromosomes = builder.chromosomeCodes.map { strings[it] },
            chromosomeIndices = builder.chromosomes,
            positions = builder.positions,
            log10Ps = builder.log10Ps,
            rows = builder.rows,
            markerName = markerName,
            maxP = maxP,
            runInflation = inflation[trait],
        )
    }
}

/**
 * Calls [visit] with each row in append order and the trait code and marker index of the row before it, calling
 * [pause] after every [PLOT_POINTS_SLICE] rows.
 */
private suspend inline fun forEachRun(
    columns: RecordColumns,
    pause: suspend () -> Unit,
    visit: (row: Int, previousTrait: Int, previousMarker: Int) -> Unit,
) {
    var previousTrait = -1
    var previousMarker = -1
    for (row in 0 until columns.size) {
        if (row > 0 && row % PLOT_POINTS_SLICE == 0) pause()
        visit(row, previousTrait, previousMarker)
        previousTrait = columns.traitCode(row)
        previousMarker = columns.markerIndexAt(row)
    }
}

/**
 * Rows read between pauses. A million rows took 200 ms in one piece in Chrome (two passes), which is a visible freeze;
 * a slice of this many is a few milliseconds.
 */
internal const val PLOT_POINTS_SLICE: Int = 65_536

/** Fills one trait's point arrays, numbering its chromosomes in order of first appearance. */
private class PointsBuilder(count: Int) {
    val chromosomes = IntArray(count)
    val positions = IntArray(count)
    val log10Ps = DoubleArray(count)
    val rows = IntArray(count)
    val chromosomeCodes = ArrayList<Int>()
    private val chromosomeIndex = HashMap<Int, Int>()
    private var size = 0

    // Points come a chromosome at a time in a sorted table, so the map is asked only when the chromosome changes.
    private var lastCode = -1
    private var lastIndex = -1

    fun add(row: Int, chromosome: Int, position: Int, log10P: Double) {
        if (chromosome != lastCode) {
            lastIndex = chromosomeIndex.getOrPut(chromosome) {
                chromosomeCodes.add(chromosome)
                chromosomeCodes.size - 1
            }
            lastCode = chromosome
        }
        chromosomes[size] = lastIndex
        positions[size] = position
        log10Ps[size] = log10P
        rows[size] = row
        size++
    }
}

/** The 1-df chi-squared distribution [genomicInflation] reads its quantiles from. */
private val ONE_DF = ChiSquaredDistribution(1.0)

/** `qchisq(1 - p, 1) / qchisq(0.5, 1)`, the inflation factor of a median `p` (see [AssociationPlotPoints]). */
internal fun genomicInflation(medianP: Double): Double = ONE_DF.inverseSf(medianP) / ONE_DF.inverseSf(0.5)

/**
 * The median `p` of [log10Ps], none of them NaN: the middle one, or the mean of the two middle ones. Found by
 * selection on a copy in linear expected time, so a million points do not wait on a sort.
 *
 * @throws IllegalArgumentException when [log10Ps] is empty.
 */
internal fun medianP(log10Ps: DoubleArray): Double {
    require(log10Ps.isNotEmpty()) { "no p-values" }
    val values = log10Ps.copyOf()
    val upper = values.size / 2
    select(values, upper)
    val upperP = 10.0.pow(values[upper])
    if (values.size % 2 == 1) return upperP
    // Everything left of `upper` is at most values[upper], so the lower middle value is the largest of them.
    var lower = values[0]
    for (index in 1 until upper) if (values[index] > lower) lower = values[index]
    return (10.0.pow(lower) + upperP) / 2.0
}

/**
 * Rearranges [values] so that `values[k]` is the k-th smallest, everything before it is no larger and everything
 * after it no smaller (Hoare's selection, middle-element pivot, deterministic).
 */
private fun select(values: DoubleArray, k: Int) {
    var low = 0
    var high = values.size - 1
    while (low < high) {
        val pivot = values[(low + high) ushr 1]
        var i = low
        var j = high
        while (i <= j) {
            while (values[i] < pivot) i++
            while (values[j] > pivot) j--
            if (i <= j) {
                val swap = values[i]
                values[i] = values[j]
                values[j] = swap
                i++
                j--
            }
        }
        when {
            k <= j -> high = j
            k >= i -> low = i
            else -> return
        }
    }
}
