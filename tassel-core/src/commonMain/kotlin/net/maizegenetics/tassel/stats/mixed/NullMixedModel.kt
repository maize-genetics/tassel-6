package net.maizegenetics.tassel.stats.mixed

import net.maizegenetics.tassel.distance.KinshipProblem
import net.maizegenetics.tassel.distance.KinshipReport
import net.maizegenetics.tassel.distance.KinshipValidation
import net.maizegenetics.tassel.math.DenseMatrix
import net.maizegenetics.tassel.math.SymmetricEigenDecomposition
import net.maizegenetics.tassel.ops.ProgressReporter
import net.maizegenetics.tassel.ops.report
import net.maizegenetics.tassel.stats.model.AliasAwareQr
import net.maizegenetics.tassel.stats.model.DesignMatrix
import net.maizegenetics.tassel.table.doubleToString
import kotlin.math.max
import kotlin.math.sqrt

/**
 * Settings for [NullMixedModel.fit].
 *
 * @property search the REML search; TASSEL 5's settings by default
 * @property kinshipTolerance the tolerance of the kinship validation (ADR-0026, [KinshipValidation]): the smallest
 *   eigenvalue of `K` may be as low as `-kinshipTolerance * max(eigenvalue)`. The default rejects any kinship that is
 *   indefinite beyond round-off. A looser value is the explicit opt-in that reproduces TASSEL 5 on a kinship it accepts
 *   (TASSEL 5's tutorial `mdp_kinship.txt` needs about `1e-2`); the fit then searches only `delta > -min(lambda)`, where
 *   the covariance is positive definite, and carries [MixedModelFlag.IndefiniteKinship].
 * @property rankTolerance relative tolerance for aliased fixed-effect columns, or null for the default of
 *   [net.maizegenetics.tassel.math.HouseholderQr]
 */
data class NullModelOptions(
    val search: RemlSearch = RemlSearch(),
    val kinshipTolerance: Double = KinshipValidation.DEFAULT_TOLERANCE,
    val rankTolerance: Double? = null,
) {
    init {
        require(kinshipTolerance >= 0.0 && kinshipTolerance.isFinite()) {
            "kinshipTolerance must be finite and not negative, not $kinshipTolerance"
        }
    }
}

/** A condition a fitted mixed model carries; [label] is how reports name it (ADR-0028). */
enum class MixedModelFlag(val label: String) {
    /** `delta` is the lowest grid value: `h^2` sits at its upper end and the optimum may lie below the search. */
    BoundaryLow("boundary-low"),

    /** `delta` is the highest grid value: `h^2` sits at its lower end and the optimum may lie above the search. */
    BoundaryHigh("boundary-high"),

    /** `delta` is not at a grid end and the derivative there is not below the tolerance. */
    NotConverged("not-converged"),

    /** The likelihood does not change with `delta`, so `sigma_g^2` and `sigma_e^2` cannot be told apart. */
    FlatLikelihood("flat-likelihood"),

    /** The kinship was accepted only because [NullModelOptions.kinshipTolerance] was loosened past the default. */
    IndefiniteKinship("indefinite-kinship"),
}

/**
 * The kinship a mixed model was fit with: its validation, scale, and spectrum (ADR-0026, ADR-0028).
 *
 * @property report the validation of `K` over the random effect's levels: the observed taxa, or their groups when the
 *   kinship is compressed
 * @property minEigenvalue the smallest eigenvalue of `Z K Z'`
 * @property maxEigenvalue the largest eigenvalue of `Z K Z'`
 * @property meanDiagonal `trace(K) / levels`; `sigma_g^2` and `h^2` are relative to the kinship's scale, never rescaled
 * @property observationMeanDiagonal `trace(Z K Z') / observations`
 * @property tassel5Bend what TASSEL 5's EMMA adds to the diagonal when [minEigenvalue] is below 0.01
 *   (`0.5 - minEigenvalue`, else 0). EMMA adds it before decomposing `S (Z K Z' + bend I) S` and subtracts it from every
 *   eigenvalue afterwards, so it only separates the `n - q` eigenvalues it keeps from the `q` zeros it drops and never
 *   changes the likelihood. The rotated form has nothing to separate, so it is recorded, not applied.
 * @property lowerDeltaBound the covariance is positive definite only for `delta` above this, `max(0, -minEigenvalue)`
 * @property indefinite `K` would have failed the default validation tolerance (see [MixedModelFlag.IndefiniteKinship])
 */
class KinshipDiagnostics internal constructor(
    val report: KinshipReport,
    val minEigenvalue: Double,
    val maxEigenvalue: Double,
    val meanDiagonal: Double,
    val observationMeanDiagonal: Double,
    val tassel5Bend: Double,
    val lowerDeltaBound: Double,
    val indefinite: Boolean,
)

/** Why a null mixed model could not be fit (ADR-0028). A failure is a value: the trait gets failed records, never a GLM. */
sealed interface NullModelFailure {
    /** A readable explanation. */
    val message: String

    /** The response or a fixed-effect column holds [value] at [observation]. */
    data class NonFiniteData(val what: String, val observation: Int, val value: Double) : NullModelFailure {
        override val message: String get() = "$what has the non-finite value $value at observation $observation"
    }

    /** The kinship over the observed taxa failed validation (ADR-0026). */
    data class InvalidKinship(val report: KinshipReport) : NullModelFailure {
        override val message: String
            get() = "the kinship matrix is not usable: " + report.problems.joinToString("; ") { it.message } +
                if (report.problems.any { it is KinshipProblem.NotPositiveSemidefinite }) {
                    " (a looser kinshipTolerance accepts an indefinite kinship, as TASSEL 5 does)"
                } else {
                    ""
                }
    }

    /** The fixed effects use every degree of freedom: [observations] observations, [rank] estimable columns. */
    data class NoResidualDegreesOfFreedom(val observations: Int, val rank: Int) : NullModelFailure {
        override val message: String
            get() = "no residual degrees of freedom: $observations observations and $rank estimable fixed effects"
    }

    /** The fixed effects reproduce the response exactly, so there is no variance to partition. */
    data class ZeroResidualVariance(val residualNorm: Double, val responseNorm: Double) : NullModelFailure {
        override val message: String
            get() = "the fixed effects fit the response exactly (residual norm ${doubleToString(residualNorm)} " +
                "against ${doubleToString(responseNorm)})"
    }

    /** No `delta` in the search interval gives a finite likelihood; [delta] is where the search ended. */
    data class NonFiniteLikelihood(val delta: Double) : NullModelFailure {
        override val message: String
            get() = "the REML likelihood is not finite anywhere in the search interval " +
                "(search ended at delta = ${doubleToString(delta)})"
    }
}

/** The outcome of [NullMixedModel.fit]. */
sealed interface NullModelFit {
    /** The fit succeeded; [model] still carries any [MixedModelFlag]. */
    class Success(val model: NullMixedModel) : NullModelFit

    /** The fit failed for [reason], with [observations] observations of [taxa] taxa. */
    class Failure(val reason: NullModelFailure, val observations: Int, val taxa: Int) : NullModelFit
}

/**
 * The null mixed model `y = X b + Z u + e`, `u ~ N(0, sigma_g^2 K)`, `e ~ N(0, sigma_e^2 I)` of one trait, fit by REML
 * (ADR-0028): the variance components, heritability, likelihood, fixed effects, and the eigenbasis that P3D marker tests
 * and per-marker re-estimation reuse.
 *
 * `delta = sigma_e^2 / sigma_g^2` maximizes the restricted log-likelihood with `sigma_g^2` profiled out; then
 * `sigma_g^2 = r' H^-1 r / (n - q)` for the GLS residual `r` and `H = Z K Z' + delta I`, `sigma_e^2 = delta sigma_g^2`,
 * and `h^2 = sigma_g^2 / (sigma_g^2 + sigma_e^2)`. These are TASSEL 5's EMMA estimates: the search is TASSEL 5's (grid,
 * brackets, Newton, rescans; [RemlSearch]) on the same function, evaluated in the eigenbasis of `Z K Z'` instead of
 * EMMA's second decomposition of the projected `S Z K Z' S`.
 *
 * @property observations `n`, the observations of the trait
 * @property taxa the distinct taxa among them
 * @property rank `q`, the estimable fixed-effect columns
 * @property aliasedColumns fixed-effect columns that are combinations of earlier ones and were left out (TASSEL 5 refuses
 *   such a design; ADR-0025 reports it instead)
 * @property delta `sigma_e^2 / sigma_g^2`
 * @property geneticVariance `sigma_g^2`, relative to the kinship's scale ([KinshipDiagnostics.meanDiagonal])
 * @property residualVariance `sigma_e^2`
 * @property logLikelihood the REML log-likelihood at [delta] with every constant: the density of `n - q` orthonormal
 *   error contrasts
 * @property tassel5MinusTwoLogLikelihood TASSEL 5's `-2LnLikelihood` column: `-2` times the same function with the
 *   constant `(n - q) log(((n - q) / 2) / pi) - (n - q)` computed with integer division, as EMMA does
 * @property fixedEffects GLS estimates of the fixed effects at [delta], one per design column; `NaN` where aliased
 * @property flags conditions the fit carries, empty for an interior optimum on a positive-semidefinite kinship
 * @property search how the REML search went
 * @property kinship the kinship's validation, scale, and spectrum
 * @see net.maizegenetics.stats.EMMA.EMMAforDoubleMatrix
 * @see net.maizegenetics.analysis.association.CompressedMLMusingDoubleMatrix
 */
class NullMixedModel internal constructor(
    val observations: Int,
    val taxa: Int,
    val rank: Int,
    val aliasedColumns: IntArray,
    val delta: Double,
    val geneticVariance: Double,
    val residualVariance: Double,
    val logLikelihood: Double,
    val tassel5MinusTwoLogLikelihood: Double,
    val fixedEffects: DoubleArray,
    val flags: Set<MixedModelFlag>,
    val search: RemlDiagnostics,
    val kinship: KinshipDiagnostics,
    private val dense: MixedModelRotation?,
    private val grouped: GroupedSpectrum?,
    private val likelihood: RestrictedLikelihood,
) {
    /**
     * The eigenbasis of `Z K Z'`. A compressed kinship's is formed from its groups on first use ([GroupedSpectrum]),
     * so a model that is only compared (one `Optimum` level of many) never forms its `n x n` basis.
     */
    val rotation: MixedModelRotation get() = dense ?: grouped!!.rotation

    /** `n - q`. */
    val residualDegreesOfFreedom: Int get() = observations - rank

    /** `h^2 = sigma_g^2 / (sigma_g^2 + sigma_e^2) = 1 / (1 + delta)`, relative to the kinship as given. */
    val heritability: Double get() = 1.0 / (1.0 + delta)

    /**
     * The REML log-likelihood, with the constants of [logLikelihood], at any [delta]; `NaN` where the covariance is not
     * positive definite. It is the function the search maximized, so it scores other estimates on equal terms
     * (ADR-0029: a `delta` from TASSEL 5 can be compared with this model's).
     */
    fun logLikelihoodAt(delta: Double): Double = likelihood.logLikelihood(likelihood.evaluate(delta))

    /**
     * Forms [rotation] now if it is not formed yet, reporting the decomposition to [progress] (the first use of
     * [rotation] would form it without progress or a chance to cancel). Nothing to do for an uncompressed kinship.
     */
    internal suspend fun prepareRotation(progress: ProgressReporter) {
        grouped?.prepare { fraction ->
            progress.report((fraction * PROGRESS_UNITS).toLong(), PROGRESS_UNITS, DECOMPOSING)
        }
    }

    companion object {
        private const val PROGRESS_UNITS = 1000L
        private const val DECOMPOSING = "Decomposing kinship matrix"

        /** Below this TASSEL 5's EMMA adds a bend to `Z K Z'`; see [KinshipDiagnostics.tassel5Bend]. */
        private const val TASSEL5_BEND_THRESHOLD = 0.01
        private const val TASSEL5_BEND_OFFSET = 0.5

        /**
         * A residual norm below this fraction of the response's norm counts as zero: far below the precision phenotypes
         * are stored to (single precision, ADR-0023).
         */
        private const val ZERO_RESIDUAL = 1e-10

        /** [fit] for a [design]: its response and fixed effects, and its rank tolerance unless [options] sets one. */
        suspend fun fit(
            design: DesignMatrix,
            kinship: KinshipIncidence,
            options: NullModelOptions = NullModelOptions(),
            progress: ProgressReporter = ProgressReporter.None,
        ): NullModelFit = fit(
            design.response,
            design.matrix,
            kinship,
            if (options.rankTolerance == null) options.copy(rankTolerance = design.rankTolerance) else options,
            progress,
        )

        /**
         * Fits the null model of [response] with fixed effects [fixedEffects] (`n x p`, one row per observation) and the
         * random effect [kinship], whose observations are the same rows in the same order.
         *
         * The kinship over the random effect's levels (the taxa, or the groups of a compressed [kinship]) is validated
         * first (ADR-0026) and `Z K Z'` is decomposed once, which is the `O(n^3)` step and reports [progress]; a
         * [ProgressReporter] that throws a cancellation exception stops it. When `Z` is the identity `Z K Z'` is `K`, so
         * the validation reuses that decomposition. A compressed kinship's `g` groups give the spectrum of `Z K Z'` in
         * `O(g^3 + n p)` instead ([GroupedSpectrum]), and its `n x n` eigenbasis is formed only when [rotation] is
         * used. Everything after it is `O(n p^2)` per likelihood evaluation.
         *
         * Failures (non-finite data, an invalid kinship, no residual degrees of freedom, no residual variance, no finite
         * likelihood) come back as [NullModelFit.Failure], never as an exception.
         *
         * @throws IllegalArgumentException when the sizes of [response], [fixedEffects], and [kinship] disagree
         */
        suspend fun fit(
            response: DoubleArray,
            fixedEffects: DenseMatrix,
            kinship: KinshipIncidence,
            options: NullModelOptions = NullModelOptions(),
            progress: ProgressReporter = ProgressReporter.None,
        ): NullModelFit {
            val n = response.size
            require(fixedEffects.rows == n && kinship.observations == n) {
                "response has $n values, fixedEffects ${fixedEffects.rows} rows, kinship ${kinship.observations} observations"
            }
            fun failure(reason: NullModelFailure) = NullModelFit.Failure(reason, n, kinship.taxa)

            response.indexOfFirst { !it.isFinite() }.takeIf { it >= 0 }?.let {
                return failure(NullModelFailure.NonFiniteData("the response", it, response[it]))
            }
            for (column in 0 until fixedEffects.columns) {
                for (row in 0 until n) {
                    val value = fixedEffects[row, column]
                    if (!value.isFinite()) {
                        return failure(NullModelFailure.NonFiniteData("fixed-effect column $column", row, value))
                    }
                }
            }
            val alias = AliasAwareQr.of(fixedEffects, options.rankTolerance)
            if (n - alias.rank < 1) return failure(NullModelFailure.NoResidualDegreesOfFreedom(n, alias.rank))

            // Validate K over the levels (taxa, or groups when compressed), decomposing Z K Z' only once when Z = I.
            val size = kinship.levels
            val element = { row: Int, column: Int -> kinship.level(row, column) }
            val entries = KinshipValidation.checkEntries(size, options.kinshipTolerance, element)
            progress.report(0, 1, "Checking kinship matrix")
            if (entries.problems.isNotEmpty()) {
                return failure(
                    NullModelFailure.InvalidKinship(
                        KinshipValidation.report(size, options.kinshipTolerance, entries, null),
                    ),
                )
            }
            var report: KinshipReport? = null
            if (!kinship.isIdentity) {
                report = KinshipValidation.check(size, options.kinshipTolerance, progress, element)
                if (!report.isValid) return failure(NullModelFailure.InvalidKinship(report))
            }
            val decomposing: suspend (Double) -> Unit = { fraction ->
                progress.report((fraction * PROGRESS_UNITS).toLong(), PROGRESS_UNITS, DECOMPOSING)
            }
            val basic = DenseMatrix(n, alias.rank)
            alias.kept.forEachIndexed { target, source ->
                fixedEffects.data.copyInto(basic.data, target * n, source * n, source * n + n)
            }
            val lambda: DoubleArray
            var dense: MixedModelRotation? = null
            var grouped: GroupedSpectrum? = null
            val likelihood: RestrictedLikelihood
            if (kinship.isCompressed) {
                val spectrum = GroupedSpectrum.of(kinship, response, basic, decomposing)
                progress.report(0, 1, "Estimating variance components")
                lambda = spectrum.eigenvalues
                grouped = spectrum
                likelihood = RestrictedLikelihood(lambda, spectrum.response, spectrum.design)
            } else {
                val eigen = SymmetricEigenDecomposition.of(n, decomposing) { row, column ->
                    kinship.covariance(row, column)
                }
                lambda = eigen.eigenvalues()
                if (report == null) {
                    report = KinshipValidation.report(size, options.kinshipTolerance, entries, lambda)
                    if (!report.isValid) return failure(NullModelFailure.InvalidKinship(report))
                }
                progress.report(0, 1, "Estimating variance components")
                val rotation = MixedModelRotation(eigen)
                dense = rotation
                likelihood = RestrictedLikelihood(lambda, rotation.rotate(response), rotation.rotate(basic))
            }
            val responseNorm = sqrt(response.sumOf { it * it })
            if (likelihood.olsResidualNorm <= ZERO_RESIDUAL * responseNorm) {
                return failure(NullModelFailure.ZeroResidualVariance(likelihood.olsResidualNorm, responseNorm))
            }

            val validated = checkNotNull(report) { "the kinship was not validated" }
            val indefinite = validated.minEigenvalue!! <
                -KinshipValidation.DEFAULT_TOLERANCE * max(validated.maxEigenvalue!!, 0.0)
            val estimate = RemlEstimate.of(likelihood, options.search, indefinite)
            val delta = estimate.delta
            if (!estimate.logLikelihood.isFinite()) return failure(NullModelFailure.NonFiniteLikelihood(delta))
            progress.report(1, 1, "Estimating variance components")

            val fixed = DoubleArray(fixedEffects.columns) { Double.NaN }
            alias.kept.forEachIndexed { k, column -> fixed[column] = estimate.coefficients[k] }

            val minEigenvalue = lambda.min()
            val kinshipDiagnostics = KinshipDiagnostics(
                report = validated,
                minEigenvalue = minEigenvalue,
                maxEigenvalue = lambda.max(),
                meanDiagonal = kinship.meanDiagonal,
                observationMeanDiagonal = kinship.observationMeanDiagonal,
                tassel5Bend = if (minEigenvalue < TASSEL5_BEND_THRESHOLD) TASSEL5_BEND_OFFSET - minEigenvalue else 0.0,
                lowerDeltaBound = max(0.0, -minEigenvalue),
                indefinite = indefinite,
            )

            return NullModelFit.Success(
                NullMixedModel(
                    observations = n,
                    taxa = kinship.taxa,
                    rank = alias.rank,
                    aliasedColumns = alias.aliased,
                    delta = delta,
                    geneticVariance = estimate.geneticVariance,
                    residualVariance = estimate.residualVariance,
                    logLikelihood = estimate.logLikelihood,
                    tassel5MinusTwoLogLikelihood = estimate.tassel5MinusTwoLogLikelihood,
                    fixedEffects = fixed,
                    flags = estimate.flags,
                    search = estimate.search,
                    kinship = kinshipDiagnostics,
                    dense = dense,
                    grouped = grouped,
                    likelihood = likelihood,
                ),
            )
        }
    }
}
