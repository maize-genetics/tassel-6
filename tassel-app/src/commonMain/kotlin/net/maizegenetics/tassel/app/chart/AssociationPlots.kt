package net.maizegenetics.tassel.app.chart

import net.maizegenetics.tassel.association.AssociationPlotPoints
import kotlin.math.log10
import kotlin.math.max

/**
 * One trait's points as the plots draw them, read once from the core's [AssociationPlotPoints] into arrays.
 *
 * @property chromosomes chromosome names in order of first appearance.
 * @property chromosome each point's index in [chromosomes].
 * @property position each point's position on its chromosome.
 * @property minusLog10P each point's `-log10 p`, the negated `log10 p` the result holds (ADR-0027): infinite for a
 *   marker that fits the trait exactly ([isExactFit]), never NaN.
 * @property marker the marker name of a point, looked up only for the point under the pointer.
 * @property maxP the run's `maxP`; below 1 the points are only the tests the run kept.
 * @property genomicInflation lambda GC over every marker the run tested, from the core
 *   ([AssociationPlotPoints.genomicInflation]): a `glm` or `mlm` run's own (tassel-6#207), also when [maxP] kept only
 *   some tests, or else that of the points. NaN when it is not known, as for a `fast-association` run that kept only
 *   `p <= maxP`.
 */
class TraitPoints(
    val trait: String,
    val chromosomes: List<String>,
    val chromosome: IntArray,
    val position: IntArray,
    val minusLog10P: DoubleArray,
    val marker: (Int) -> String,
    val maxP: Double = 1.0,
    val genomicInflation: Double = Double.NaN,
) {
    init {
        require(chromosome.size == position.size && position.size == minusLog10P.size) {
            "${chromosome.size} chromosomes, ${position.size} positions, ${minusLog10P.size} values"
        }
    }

    val size: Int get() = position.size

    /** True when the points are every test of the trait, so a QQ plot and a Bonferroni line mean something. */
    val complete: Boolean get() = maxP >= 1.0

    companion object {
        fun of(points: AssociationPlotPoints): TraitPoints = TraitPoints(
            trait = points.trait,
            chromosomes = points.chromosomes,
            chromosome = IntArray(points.size) { points.chromosome(it) },
            position = IntArray(points.size) { points.position(it) },
            minusLog10P = DoubleArray(points.size) { -points.log10P(it) },
            marker = points::marker,
            maxP = points.maxP,
            genomicInflation = points.genomicInflation,
        )
    }
}

/**
 * `λGC = 1.023`: [points]' lambda GC to three decimals, as the QQ plot's caption and its SVG export write it, or null
 * when it is not known.
 */
fun lambdaLabel(points: TraitPoints): String? =
    if (points.genomicInflation.isNaN()) null else "λGC = ${decimals(points.genomicInflation, 3)}"

/**
 * What stands where the QQ plot would be for a run that kept only `p <= maxP` ([TraitPoints.complete] is false): the
 * kept points are not every test, so there is no QQ plot of them, but lambda GC over every tested marker is still
 * there when the core has it, as for any `glm` or `mlm` run (tassel-6#207).
 */
fun keptOnlyMessage(points: TraitPoints): String {
    val maxP = scientific(points.maxP)
    val lambda = lambdaLabel(points)
    val kept = when {
        points.size == 0 -> "No test of ${points.trait} had p ≤ $maxP."
        lambda == null ->
            "The run kept only p ≤ $maxP, so a QQ plot and lambda GC would describe the kept tests, not all of them."
        else -> "The run kept only p ≤ $maxP, so a QQ plot would describe the kept tests, not all of them."
    }
    return if (lambda == null) kept else "$kept Over every tested marker, $lambda."
}

/**
 * Where each chromosome and each point of a Manhattan plot sits along the x axis (tassel-6#202).
 *
 * Chromosomes are laid end to end in the order the points name them, each starting at its own first position and
 * followed by a gap of [GAP_FRACTION] of the total length. A point's x is its chromosome's start plus its distance
 * from that chromosome's first position, so it depends only on the point, and points need not be sorted.
 *
 * TASSEL 5 draws x as the running position in row order, each chromosome starting at position 0 right where the last
 * one ended, so a chromosome that starts late leaves a blank and an unsorted table runs backwards. The gaps and the
 * start at the first position are display departures.
 *
 * @see net.maizegenetics.analysis.chart.TableReportManhattanDataset
 */
class ManhattanLayout(points: TraitPoints) {
    /** Chromosome names, in the order they are drawn. */
    val chromosomes: List<String> = points.chromosomes

    private val first = IntArray(chromosomes.size) { Int.MAX_VALUE }
    private val last = IntArray(chromosomes.size) { Int.MIN_VALUE }
    private val starts = DoubleArray(chromosomes.size)

    /** Space between two chromosomes, in x units. */
    val gap: Double

    /** x of the far end of the last chromosome; x runs from 0 to here. */
    val length: Double

    /** Each point's x. */
    val x: DoubleArray

    init {
        for (point in 0 until points.size) {
            val chromosome = points.chromosome[point]
            val position = points.position[point]
            if (position < first[chromosome]) first[chromosome] = position
            if (position > last[chromosome]) last[chromosome] = position
        }
        var spans = 0.0
        for (chromosome in chromosomes.indices) spans += span(chromosome)
        // A layout of single points still needs room between them.
        gap = max(spans * GAP_FRACTION, 1.0)
        var start = 0.0
        for (chromosome in chromosomes.indices) {
            starts[chromosome] = start
            start += span(chromosome) + gap
        }
        length = if (chromosomes.isEmpty()) 0.0 else start - gap
        x = DoubleArray(points.size) { point ->
            val chromosome = points.chromosome[point]
            starts[chromosome] + (points.position[point].toLong() - first[chromosome])
        }
    }

    /** x of [chromosome]'s first position. */
    fun start(chromosome: Int): Double = starts[chromosome]

    /** x of [chromosome]'s last position. */
    fun end(chromosome: Int): Double = starts[chromosome] + span(chromosome)

    /** The middle of [chromosome], where its name goes. */
    fun center(chromosome: Int): Double = (start(chromosome) + end(chromosome)) / 2.0

    private fun span(chromosome: Int): Double = (last[chromosome].toLong() - first[chromosome]).toDouble()

    companion object {
        /** Gap between chromosomes as a fraction of their summed lengths. */
        const val GAP_FRACTION: Double = 0.01
    }
}

/**
 * One trait's QQ plot: observed `-log10 p`, most significant first, against the `-log10 p` a uniform distribution
 * would give at the same rank.
 *
 * TASSEL 5 maps `p = 0` to `Double.MIN_VALUE` and expects `p_i = i / n` (`TableReportQQDataset`); this plots the stored
 * `log10 p` (finite past underflow) and expects `(i - 0.5) / n` ([expectedMinusLog10P]), a display departure that
 * keeps the last point off `-log10 1 = 0`. Markers that fit the trait exactly ([isExactFit]) are tests too and take the
 * first ranks.
 *
 * @property observed `-log10 p` in descending order, the infinite ones of exact fits first.
 * @property expected `-log10` of the uniform quantile at each rank, also descending.
 * @see net.maizegenetics.analysis.chart.TableReportQQDataset
 */
class QqPoints(val observed: DoubleArray, val expected: DoubleArray) {
    init {
        require(observed.size == expected.size) { "${observed.size} observed and ${expected.size} expected" }
    }

    val size: Int get() = observed.size

    companion object {
        /** Sorts [minusLog10P] (in slices, see [sortSliced]) and pairs each value with its expected value. */
        suspend fun of(minusLog10P: DoubleArray, pause: suspend () -> Unit = {}): QqPoints {
            val n = minusLog10P.size
            // Ascending log10 p is descending -log10 p: the most significant point first.
            val sorted = DoubleArray(n) { -minusLog10P[it] }
            sortSliced(sorted, pause)
            for (index in sorted.indices) sorted[index] = -sorted[index]
            return QqPoints(sorted, DoubleArray(n) { expectedMinusLog10P(it + 1, n) })
        }
    }
}

/**
 * Whether a `-log10 p` is that of a marker that fits its trait exactly, `p = 0` (tassel-6#325). It has no place on an
 * axis, so the plots draw it as a triangle in a band above the axis ([PlotFrame.band]). A `p` that only underflows is
 * not one: its `-log10 p` is finite, past 308.
 */
fun isExactFit(minusLog10P: Double): Boolean = minusLog10P == Double.POSITIVE_INFINITY

/** The highest `-log10 p` of [values] that an axis can show, or 0 when every one is an exact fit or there are none. */
internal fun highestFinite(values: DoubleArray): Double {
    var highest = 0.0
    for (value in values) if (value > highest && !isExactFit(value)) highest = value
    return highest
}

/** `-log10((rank - 0.5) / n)`: where the [rank]-th smallest of [n] uniform p-values is expected (rank from 1). */
fun expectedMinusLog10P(rank: Int, n: Int): Double {
    require(rank in 1..n) { "rank $rank of $n" }
    return -log10((rank - 0.5) / n)
}

/** Significance level of the Bonferroni line. */
const val BONFERRONI_ALPHA: Double = 0.05

/** The Bonferroni line for [tests] tests, as `-log10(alpha / tests)`. */
fun bonferroniLine(tests: Int, alpha: Double = BONFERRONI_ALPHA): Double {
    require(tests > 0) { "no tests" }
    return -log10(alpha / tests)
}

/**
 * The `-log10 p` at and above which a plot draws every point, however crowded its pixels: [ALWAYS_DRAWN_MARGIN] below
 * the Bonferroni line for [tests] tests, so anything near significance can be hovered and is in an export. Under no
 * association about `alpha * 10^margin` points, five here, are that significant, so the cost is the real signal.
 */
fun alwaysDrawnAbove(tests: Int): Double = (bonferroniLine(tests) - ALWAYS_DRAWN_MARGIN).coerceAtLeast(0.0)

/** How far below the Bonferroni line points stop being thinned, in `-log10 p`. */
const val ALWAYS_DRAWN_MARGIN: Double = 2.0
