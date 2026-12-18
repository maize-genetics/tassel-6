package net.maizegenetics.tassel.stats.mixed

import kotlin.math.abs
import kotlin.math.log10
import kotlin.math.max
import kotlin.math.min
import kotlin.math.pow

/**
 * How REML searches for `delta = sigma_e^2 / sigma_g^2`. The defaults are TASSEL 5's EMMA settings, kept for parity
 * (ADR-0028); changing them is an option, never a new default without the ADR-0029 departure procedure.
 *
 * The search scans [gridPoints] values of `delta` evenly spaced in `log10` from [lowerDelta] to [upperDelta], takes
 * the best finite log-likelihood, and refines every bracket where the derivative changes sign from positive to not
 * positive by Newton–Raphson from the bracket's left end. A step is accepted until `|d1| <` [tolerance] or
 * [maxIterations] steps; a step that leaves the bracket rescans the bracket with the same grid, at most [maxRescans]
 * times in a row. The best of the grid maximum and the refined optima wins.
 *
 * One step is not TASSEL 5's: when the grid is flat (see [flatTolerance]) no bracket is refined and the grid maximum
 * wins. A flat likelihood's derivative is round-off, so its sign changes are noise, and where it is round-off at both
 * orders (a kinship whose column space lies inside the fixed effects', such as an all-zero kinship) Newton steps leave
 * their brackets and the rescans recurse through every nested bracket, for minutes. TASSEL 5 refines them; on a
 * likelihood that is not flat the search is TASSEL 5's step for step.
 *
 * @property flatTolerance the likelihood counts as flat when every finite grid value lies within
 *   `flatTolerance * max(1, |max|)` of the largest; then the data cannot separate `sigma_g^2` from `sigma_e^2`, and
 *   the search keeps the grid maximum without refining any bracket.
 * @see net.maizegenetics.stats.EMMA.EMMAforDoubleMatrix
 */
data class RemlSearch(
    val lowerDelta: Double = 1e-5,
    val upperDelta: Double = 1e5,
    val gridPoints: Int = 100,
    val tolerance: Double = 1e-10,
    val maxIterations: Int = 50,
    val maxRescans: Int = 3,
    val flatTolerance: Double = 1e-9,
) {
    init {
        require(lowerDelta > 0.0 && lowerDelta.isFinite()) { "lowerDelta must be positive and finite, not $lowerDelta" }
        require(upperDelta > lowerDelta && upperDelta.isFinite()) {
            "upperDelta ($upperDelta) must be finite and above lowerDelta ($lowerDelta)"
        }
        require(gridPoints >= 2) { "gridPoints must be at least 2, not $gridPoints" }
        require(tolerance > 0.0) { "tolerance must be positive, not $tolerance" }
        require(maxIterations >= 1) { "maxIterations must be at least 1, not $maxIterations" }
        require(maxRescans >= 0) { "maxRescans must not be negative, not $maxRescans" }
        require(flatTolerance >= 0.0) { "flatTolerance must not be negative, not $flatTolerance" }
    }
}

/** One value of `delta` the search scanned, with the REML log-likelihood there (`NaN` outside the domain). */
data class ProfilePoint(val delta: Double, val logLikelihood: Double)

/**
 * The Newton–Raphson refinement of one bracket of the top-level grid.
 *
 * @property lower left end of the bracket, where Newton starts
 * @property upper right end of the bracket
 * @property delta where it ended, or `NaN` when it gave up (more than [RemlSearch.maxRescans] nested rescans, or no
 *   finite derivative)
 * @property logLikelihood the REML log-likelihood at [delta]
 * @property iterations Newton steps taken in this bracket, not counting nested rescans
 * @property rescanned a step left the bracket, so the bracket was scanned again and its own best point taken
 */
data class RemlRefinement(
    val lower: Double,
    val upper: Double,
    val delta: Double,
    val logLikelihood: Double,
    val iterations: Int,
    val rescanned: Boolean,
)

/**
 * How the REML search went (ADR-0028).
 *
 * @property grid the top-level grid, in `delta` order
 * @property gridMaximum index in [grid] of the best finite log-likelihood, or -1 when none is finite
 * @property refinements the top-level brackets in grid order, each with its refinement; empty when [flat]
 * @property fromRefinement the chosen `delta` came from a refinement rather than the grid
 * @property evaluations likelihood evaluations, every nested scan and Newton step included
 * @property derivative the derivative of the log-likelihood at the chosen `delta`
 * @property converged `|2 * derivative| <` [RemlSearch.tolerance] at the chosen `delta`, TASSEL 5's stopping rule
 * @property flat the grid's finite log-likelihoods agree within [RemlSearch.flatTolerance], so no bracket was refined
 */
class RemlDiagnostics internal constructor(
    val grid: List<ProfilePoint>,
    val gridMaximum: Int,
    val refinements: List<RemlRefinement>,
    val fromRefinement: Boolean,
    val evaluations: Int,
    val derivative: Double,
    val converged: Boolean,
    val flat: Boolean,
)

/**
 * TASSEL 5's search over [likelihood] with [settings], step for step: `findDeltaInInterval`, `scanlnlk`,
 * `findSignChanges`, and `findMaximum`, including the rescan counter that nested searches share and reset. The one
 * exception is a flat top-level grid, whose brackets are not refined ([RemlSearch]).
 */
internal class RemlSearcher(private val likelihood: RestrictedLikelihood, private val settings: RemlSearch) {
    private var evaluations = 0
    private var subintervalCount = 0

    private class ScanPoint(val delta: Double, val logLikelihood: Double, val d1: Double)

    private class TopLevel {
        var grid: List<ScanPoint> = emptyList()
        var gridMaximum = -1
        var flat = false
        val refinements = ArrayList<RemlRefinement>()
        var fromRefinement = false
    }

    /** The chosen `delta` and the diagnostics of the search that found it. */
    fun run(): Pair<Double, RemlDiagnostics> {
        val top = TopLevel()
        val delta = findDeltaInInterval(settings.lowerDelta, settings.upperDelta, top)
        val end = likelihood.evaluate(delta)
        val d1 = likelihood.d1(end)
        val diagnostics = RemlDiagnostics(
            grid = top.grid.map { ProfilePoint(it.delta, it.logLikelihood) },
            gridMaximum = top.gridMaximum,
            refinements = top.refinements,
            fromRefinement = top.fromRefinement,
            evaluations = evaluations,
            derivative = d1 / 2.0,
            converged = abs(d1) < settings.tolerance,
            flat = top.flat,
        )
        return delta to diagnostics
    }

    /** Every finite log-likelihood of [grid], at least two, lies within [RemlSearch.flatTolerance] of the largest. */
    private fun isFlat(grid: List<ScanPoint>): Boolean {
        var finite = 0
        var largest = Double.NEGATIVE_INFINITY
        var smallest = Double.POSITIVE_INFINITY
        for (point in grid) {
            val value = point.logLikelihood
            if (!value.isFinite()) continue
            finite++
            largest = max(largest, value)
            smallest = min(smallest, value)
        }
        return finite >= 2 && largest - smallest <= settings.flatTolerance * max(1.0, abs(largest))
    }

    private fun logLikelihood(delta: Double): Double {
        evaluations++
        return likelihood.logLikelihood(likelihood.evaluate(delta))
    }

    private fun scan(lower: Double, upper: Double): List<ScanPoint> {
        val low = log10(lower)
        val high = log10(upper)
        val increment = (high - low) / (settings.gridPoints - 1)
        return List(settings.gridPoints) {
            val delta = 10.0.pow(low + it * increment)
            evaluations++
            val point = likelihood.evaluate(delta)
            ScanPoint(delta, likelihood.logLikelihood(point), likelihood.d1(point))
        }
    }

    /**
     * `findDeltaInInterval`: scan, keep the best grid point, refine each bracket, keep the best. At the top level a flat
     * grid ends the search at its best point ([RemlSearch]); nested scans are TASSEL 5's.
     */
    private fun findDeltaInInterval(lower: Double, upper: Double, top: TopLevel? = null): Double {
        val grid = scan(lower, upper)
        var best = grid[0]
        var bestIndex = 0
        for (i in 1 until grid.size) {
            val candidate = grid[i]
            if (best.logLikelihood.isNaN() ||
                (!candidate.logLikelihood.isNaN() && candidate.logLikelihood > best.logLikelihood)
            ) {
                best = candidate
                bestIndex = i
            }
        }
        var bestDelta = best.delta
        var bestLogLikelihood = best.logLikelihood
        if (top != null) {
            top.grid = grid
            top.gridMaximum = if (best.logLikelihood.isNaN()) -1 else bestIndex
            top.flat = isFlat(grid)
            if (top.flat) return bestDelta
        }
        for (i in 0 until grid.size - 1) {
            if (grid[i].d1 > 0.0 && grid[i + 1].d1 <= 0.0 && !grid[i].logLikelihood.isNaN()) {
                val refined = findMaximum(grid[i].delta, grid[i + 1].delta)
                var refinedLogLikelihood = Double.NaN
                if (!refined.delta.isNaN()) {
                    refinedLogLikelihood = logLikelihood(refined.delta)
                    if (!refinedLogLikelihood.isNaN() && refinedLogLikelihood > bestLogLikelihood) {
                        bestDelta = refined.delta
                        bestLogLikelihood = refinedLogLikelihood
                        top?.fromRefinement = true
                    }
                }
                top?.refinements?.add(
                    RemlRefinement(
                        grid[i].delta,
                        grid[i + 1].delta,
                        refined.delta,
                        refinedLogLikelihood,
                        refined.iterations,
                        refined.rescanned,
                    ),
                )
            }
        }
        return bestDelta
    }

    private class Refined(val delta: Double, val iterations: Int, val rescanned: Boolean)

    /**
     * `findMaximum`: Newton–Raphson from [lower]. A step outside the bracket rescans it (TASSEL 5's recursion), and the
     * shared counter gives up with `NaN` after [RemlSearch.maxRescans] nested rescans.
     */
    private fun findMaximum(lower: Double, upper: Double): Refined {
        var delta = lower
        var end = false
        var iterations = 0
        var rescanned = false
        while (!end && iterations < settings.maxIterations) {
            evaluations++
            val point = likelihood.evaluate(delta)
            val d1 = likelihood.d1(point)
            if (abs(d1) < settings.tolerance) {
                end = true
            } else {
                delta -= d1 / likelihood.d2(point)
            }
            if (delta < lower || delta > upper) {
                subintervalCount++
                if (subintervalCount > settings.maxRescans) {
                    subintervalCount = 0
                    return Refined(Double.NaN, iterations, true)
                }
                rescanned = true
                delta = findDeltaInInterval(lower, upper)
                end = true
            }
            iterations++
        }
        subintervalCount = 0
        return Refined(delta, iterations, rescanned)
    }
}
