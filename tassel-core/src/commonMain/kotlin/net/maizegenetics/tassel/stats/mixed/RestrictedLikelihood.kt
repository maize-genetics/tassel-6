package net.maizegenetics.tassel.stats.mixed

import net.maizegenetics.tassel.math.DenseMatrix
import net.maizegenetics.tassel.math.HouseholderQr
import kotlin.math.PI
import kotlin.math.abs
import kotlin.math.ln
import kotlin.math.sqrt

/**
 * The restricted (REML) log-likelihood of `y = X b + Z u + e` as a function of `delta = sigma_e^2 / sigma_g^2`, with
 * `sigma_g^2` profiled out, evaluated in the eigenbasis of `Z K Z'` (ADR-0028).
 *
 * In that basis `H = Z K Z' + delta I` is `diag(lambda + delta)`, so with `w = 1 / (lambda + delta)` and
 * `P = H^-1 - H^-1 X (X' H^-1 X)^-1 X' H^-1` every quantity TASSEL 5's EMMA uses is a sum over observations, found from
 * one QR of the weighted design `W^(1/2) X` (`n x q`, `O(n q^2)`):
 *
 * - `a = y' P y`, `b = y' P^2 y`, `c = y' P^3 y`, `d = tr(P)`, `e = tr(P^2)`;
 * - `L = log|H| + log|X' H^-1 X| - log|X' X|`, which equals EMMA's `sum(log(lambda_s + delta))` over the eigenvalues
 *   `lambda_s` of the projected `S Z K Z' S` (a determinant identity), so no second decomposition is needed.
 *
 * The log-likelihood is `(m log(m / (2 pi)) - m - m log(a) - L) / 2` with `m = n - q`: the density of `m`
 * orthonormal error contrasts at the profiled `sigma_g^2 = a / m`. TASSEL 5's value differs only in its constant,
 * computed with integer division (`m / 2`, [tassel5LogLikelihood]). EMMA's first and second derivatives of twice the
 * log-likelihood are `d1 = m b / a - d` and `d2 = e + m (b^2 - 2 a c) / a^2` ([d1], [d2]).
 *
 * Outside the domain where `H` is positive definite (`delta <= -min(lambda)`, which only an indefinite kinship
 * reaches) every value is `NaN`, the counterpart of EMMA's `NaN` where a projected eigenvalue plus `delta` is negative.
 *
 * @param lambda the eigenvalues of `Z K Z'`
 * @param y the rotated response `U' y`
 * @param x the rotated design `U' X`, of full column rank
 * @see net.maizegenetics.stats.EMMA.EMMAforDoubleMatrix
 */
internal class RestrictedLikelihood(
    private val lambda: DoubleArray,
    private val y: DoubleArray,
    private val x: DenseMatrix,
) {
    val observations: Int = lambda.size
    val rank: Int = x.columns

    /** `m = n - q`. */
    val residualDf: Int = observations - rank

    /** `log|X' X|`, the same for every `delta`. */
    val logDetXtX: Double

    /** `sqrt(y' (I - X (X'X)^-1 X') y)`: the ordinary least-squares residual norm, before any weighting. */
    val olsResidualNorm: Double

    init {
        require(y.size == observations && x.rows == observations) {
            "lambda has $observations values, y ${y.size}, x ${x.rows} rows"
        }
        require(rank >= 0 && residualDf > 0) { "need fewer columns ($rank) than observations ($observations)" }
        val qr = HouseholderQr.of(x, pivot = false, relativeTolerance = 0.0)
        logDetXtX = logDetFromR(qr)
        val z = y.copyOf().also { qr.applyQt(it) }
        var sum = 0.0
        for (k in rank until observations) sum += z[k] * z[k]
        olsResidualNorm = sqrt(sum)
    }

    /** One evaluation at [delta]; every value is `NaN` when [delta] is outside the domain. */
    class Point internal constructor(
        val delta: Double,
        val a: Double,
        val b: Double,
        val c: Double,
        val d: Double,
        val e: Double,
        /** `log|H| + log|X' H^-1 X| - log|X' X|`. */
        val logDetTerm: Double,
        /** GLS coefficients of the columns of `x`, when asked for. */
        val coefficients: DoubleArray?,
    ) {
        val isValid: Boolean get() = !a.isNaN()
    }

    /** Everything at [delta]; [coefficients] also solves for the GLS fixed effects. */
    fun evaluate(delta: Double, coefficients: Boolean = false): Point {
        val n = observations
        val q = rank
        val w = DoubleArray(n)
        var logDetH = 0.0
        for (i in 0 until n) {
            val value = lambda[i] + delta
            if (!(value > 0.0) || !value.isFinite()) return invalid(delta)
            w[i] = 1.0 / value
            logDetH += ln(value)
        }
        val xw = DenseMatrix(n, q)
        val yw = DoubleArray(n)
        for (i in 0 until n) {
            val root = sqrt(w[i])
            yw[i] = root * y[i]
            for (k in 0 until q) xw.data[k * n + i] = root * x.data[k * n + i]
        }
        val qr = HouseholderQr.of(xw, pivot = false, relativeTolerance = 0.0)
        if (qr.rank < q) return invalid(delta)
        val logDetXtHinvX = logDetFromR(qr)

        // a = |M yw|^2 with M = I - Q Q', read off the tail of Q_full' yw; e = M yw by rotating the tail back.
        val z = yw.copyOf().also { qr.applyQt(it) }
        var a = 0.0
        for (k in q until n) a += z[k] * z[k]
        val beta = if (coefficients) solve(qr, z) else null
        val residual = z.copyOf()
        for (k in 0 until q) residual[k] = 0.0
        qr.applyQ(residual)

        // b = e' W e; c = |M W e|^2.
        var b = 0.0
        val weighted = DoubleArray(n)
        for (i in 0 until n) {
            weighted[i] = w[i] * residual[i]
            b += weighted[i] * residual[i]
        }
        qr.applyQt(weighted)
        var c = 0.0
        for (k in q until n) c += weighted[k] * weighted[k]

        // d = tr(M W) = sum w_i (1 - h_i); e = tr(M W M W) = sum w_i^2 (1 - 2 h_i) + |Q' W Q|_F^2, with Q explicit.
        val basis = DenseMatrix(n, q)
        for (k in 0 until q) basis.data[k * n + k] = 1.0
        qr.applyQ(basis)
        var d = 0.0
        var e = 0.0
        for (i in 0 until n) {
            var leverage = 0.0
            for (k in 0 until q) {
                val v = basis.data[k * n + i]
                leverage += v * v
            }
            d += w[i] * (1.0 - leverage)
            e += w[i] * w[i] * (1.0 - 2.0 * leverage)
        }
        for (k in 0 until q) {
            for (l in 0 until q) {
                var g = 0.0
                for (i in 0 until n) g += basis.data[k * n + i] * w[i] * basis.data[l * n + i]
                e += g * g
            }
        }
        return Point(delta, a, b, c, d, e, logDetH + logDetXtHinvX - logDetXtX, beta)
    }

    /** The REML log-likelihood at [point], every constant included. */
    fun logLikelihood(point: Point): Double = 0.5 * (fullConstant - residualDf * ln(point.a) - point.logDetTerm)

    /** TASSEL 5's `lnlk`: [logLikelihood] with the constant `m log((m / 2) / pi) - m`, `m / 2` an integer division. */
    fun tassel5LogLikelihood(point: Point): Double =
        0.5 * (tassel5Constant - residualDf * ln(point.a) - point.logDetTerm)

    /** EMMA's `d1`, twice the derivative of the log-likelihood in `delta`. */
    fun d1(point: Point): Double = residualDf * point.b / point.a - point.d

    /** EMMA's `d2`, twice the second derivative of the log-likelihood in `delta`. */
    fun d2(point: Point): Double =
        point.e + residualDf * (point.b * point.b - 2.0 * point.a * point.c) / point.a / point.a

    private val fullConstant: Double = residualDf * ln(residualDf / (2.0 * PI)) - residualDf

    private val tassel5Constant: Double = residualDf * ln((residualDf / 2) / PI) - residualDf

    private fun invalid(delta: Double): Point {
        val nan = Double.NaN
        return Point(delta, nan, nan, nan, nan, nan, nan, null)
    }

    private fun logDetFromR(qr: HouseholderQr): Double {
        var sum = 0.0
        for (value in qr.rDiagonal) sum += 2.0 * ln(abs(value))
        return sum
    }

    /** `R^-1 (Q' yw)[0 until q]`, the coefficients in column order (the QR is unpivoted). */
    private fun solve(qr: HouseholderQr, rotated: DoubleArray): DoubleArray {
        val r = qr.r()
        val q = rank
        val beta = rotated.copyOf(q)
        for (k in q - 1 downTo 0) {
            var sum = beta[k]
            for (j in k + 1 until q) sum -= r[k, j] * beta[j]
            beta[k] = sum / r[k, k]
        }
        return beta
    }
}
