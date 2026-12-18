package net.maizegenetics.tassel.stats.mixed

import kotlin.math.ln

/**
 * The REML estimate for one design in an eigenbasis (ADR-0028): TASSEL 5's search ([RemlSearch]) over a
 * [RestrictedLikelihood], the variance components at the `delta` it chose, and the flags the fit carries.
 *
 * [NullMixedModel] is one use. Per-marker re-estimation (TASSEL 5's `EachMarker`, tassel-6#198) is another: the marker's
 * columns, and an indicator column for each observation the marker drops, join `X` in the null model's eigenbasis, so the
 * REML function of the marker's kept rows is evaluated without a decomposition of its own (ADR-0028's identity).
 *
 * @property delta `sigma_e^2 / sigma_g^2`
 * @property residualDf `m = n - q`, the error contrasts
 * @property geneticVariance `sigma_g^2 = y' P y / m`
 * @property logLikelihood the REML log-likelihood at [delta] with every constant; not finite when the search found no
 *   finite value
 * @property tassel5MinusTwoLogLikelihood TASSEL 5's `-2LnLikelihood` ([tassel5MinusTwoLogLikelihood])
 * @property coefficients GLS estimates of the columns of the design at [delta]
 * @property flags boundary, convergence, flatness, and kinship conditions ([MixedModelFlag])
 * @property search how the search went
 */
internal class RemlEstimate private constructor(
    val delta: Double,
    val residualDf: Int,
    val geneticVariance: Double,
    val logLikelihood: Double,
    val tassel5MinusTwoLogLikelihood: Double,
    val coefficients: DoubleArray,
    val flags: Set<MixedModelFlag>,
    val search: RemlDiagnostics,
) {
    /** `sigma_e^2 = delta sigma_g^2`. */
    val residualVariance: Double get() = delta * geneticVariance

    /** `h^2 = 1 / (1 + delta)`, relative to the kinship as given. */
    val heritability: Double get() = 1.0 / (1.0 + delta)

    companion object {
        /**
         * Searches [likelihood] with [search] and evaluates it at the chosen `delta`. [indefiniteKinship] adds
         * [MixedModelFlag.IndefiniteKinship]. Callers check [logLikelihood] for a failed search.
         */
        fun of(likelihood: RestrictedLikelihood, search: RemlSearch, indefiniteKinship: Boolean): RemlEstimate {
            val (delta, diagnostics) = RemlSearcher(likelihood, search).run()
            val point = likelihood.evaluate(delta, coefficients = true)
            val grid = diagnostics.grid
            val flags = LinkedHashSet<MixedModelFlag>()
            val atLow = delta == grid.first().delta
            val atHigh = delta == grid.last().delta
            if (atLow) flags += MixedModelFlag.BoundaryLow
            if (atHigh) flags += MixedModelFlag.BoundaryHigh
            if (!atLow && !atHigh && !diagnostics.converged) flags += MixedModelFlag.NotConverged
            if (diagnostics.flat) flags += MixedModelFlag.FlatLikelihood
            if (indefiniteKinship) flags += MixedModelFlag.IndefiniteKinship
            return RemlEstimate(
                delta = delta,
                residualDf = likelihood.residualDf,
                geneticVariance = point.a / likelihood.residualDf,
                logLikelihood = likelihood.logLikelihood(point),
                tassel5MinusTwoLogLikelihood = -2.0 * likelihood.tassel5LogLikelihood(point),
                coefficients = point.coefficients ?: DoubleArray(likelihood.rank) { Double.NaN },
                flags = flags,
                search = diagnostics,
            )
        }
    }
}

/**
 * TASSEL 5's `-2LnLikelihood` for a REML log-likelihood [logLikelihood] that has every constant, on [residualDf]
 * `= m` error contrasts. EMMA's constant is `m log((m / 2) / pi) - m` with `m / 2` an integer division, so the two differ
 * by `m log((m / 2) / floor(m / 2))`, which is 0 for even `m` ([RestrictedLikelihood.tassel5LogLikelihood]).
 */
internal fun tassel5MinusTwoLogLikelihood(logLikelihood: Double, residualDf: Int): Double =
    -2.0 * logLikelihood + residualDf * ln((residualDf / 2.0) / (residualDf / 2))
