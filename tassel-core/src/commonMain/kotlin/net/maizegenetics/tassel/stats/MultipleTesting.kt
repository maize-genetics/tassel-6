package net.maizegenetics.tassel.stats

import kotlin.math.log10
import kotlin.math.min

/**
 * How a family of p-values is adjusted for multiple testing (tassel-6#207): not at all, by Bonferroni (R's
 * `p.adjust(p, "bonferroni")`), or by Benjamini and Hochberg's false discovery rate (R's `p.adjust(p, "BH")`).
 */
@Suppress("ktlint:standard:enum-entry-name-case")
internal enum class PValueCorrection { none, bonferroni, bh }

/**
 * One family's adjusted p-values, computed as R's `p.adjust` computes them but from `log10 p` instead of `p`
 * (tassel-6#207), so p-values that underflow to 0 keep the order their `log10 p` gives them and stay finite once
 * adjusted. A `p` that is exactly 0, `log10 p = -Infinity` (a marker that fits a trait exactly), is a test of the
 * family as in R, and its adjusted `p` is 0 (tassel-6#324). With `m` tests in the family:
 *
 * - [PValueCorrection.bonferroni]: `min(0, log10 p + log10 m)`, R's `pmin(1, m * p)`.
 * - [PValueCorrection.bh]: with the family's values sorted ascending, `q(1) <= ... <= q(m)`, the value at rank `i` is
 *   `min(0, min over j >= i of q(j) + log10(m / j))`, R's `pmin(1, cummin(m / i * p[o]))` over `p` sorted decreasing.
 *   Equal values get one adjusted value, as in R.
 *
 * An adjusted value depends on the test's own `log10 p` and on the family, never on the test's position in it, so it
 * is looked up by value ([get]). That lets a result that keeps only some tests (a `maxP` filter) read each kept test's
 * value from the whole family.
 *
 * @property size The family's size `m`.
 */
internal class Log10PAdjustment private constructor(
    val correction: PValueCorrection,
    val size: Int,
    private val sorted: DoubleArray,
    private val adjusted: DoubleArray,
) {
    private val log10Size = log10(size.toDouble())

    /**
     * The adjusted `log10 p` of the family's test whose `log10 p` is [log10P]: `-Infinity` for `-Infinity`, and NaN for
     * [PValueCorrection.none] or a value that is no `log10 p` (NaN, or above 0), which is not a test of the family.
     *
     * @throws IllegalArgumentException under [PValueCorrection.bh] when no test of the family has this value.
     */
    operator fun get(log10P: Double): Double {
        if (log10P.isNaN() || log10P > 0.0) return Double.NaN
        return when (correction) {
            PValueCorrection.none -> Double.NaN
            PValueCorrection.bonferroni -> min(0.0, log10P + log10Size)
            PValueCorrection.bh -> adjusted[indexOf(log10P)]
        }
    }

    /** The adjusted value of each of [log10Ps], in their order. */
    fun adjust(log10Ps: DoubleArray): DoubleArray = DoubleArray(log10Ps.size) { this[log10Ps[it]] }

    /** The index in [sorted] of a value equal to [log10P]; equal values share one adjusted value, so any one does. */
    private fun indexOf(log10P: Double): Int {
        var low = 0
        var high = sorted.size - 1
        while (low <= high) {
            val middle = (low + high) ushr 1
            val value = sorted[middle]
            when {
                value < log10P -> low = middle + 1
                value > log10P -> high = middle - 1
                else -> return middle
            }
        }
        throw IllegalArgumentException("log10 p = $log10P is not a test of this family of $size")
    }

    companion object {
        /**
         * The adjustment of the family [log10Ps], every one at most 0 and none NaN, by [correction]. Bonferroni needs
         * only the family's size, so [bonferroni] makes one without the values.
         */
        fun of(log10Ps: DoubleArray, correction: PValueCorrection): Log10PAdjustment {
            require(log10Ps.all { it <= 0.0 }) { "log10 p must be at most 0, and not NaN" }
            if (correction != PValueCorrection.bh) return Log10PAdjustment(correction, log10Ps.size, EMPTY, EMPTY)
            val sorted = log10Ps.copyOf().also { it.sort() }
            val size = sorted.size
            val adjusted = DoubleArray(size)
            // Starting the running minimum at 0 is R's pmin(1, ...) applied before the cummin, which is the same.
            var running = 0.0
            for (index in size - 1 downTo 0) {
                running = min(running, sorted[index] + log10(size.toDouble() / (index + 1)))
                adjusted[index] = running
            }
            return Log10PAdjustment(correction, size, sorted, adjusted)
        }

        /** A Bonferroni adjustment of a family of [size] tests. */
        fun bonferroni(size: Int): Log10PAdjustment {
            require(size >= 0) { "A family cannot have $size tests" }
            return Log10PAdjustment(PValueCorrection.bonferroni, size, EMPTY, EMPTY)
        }

        private val EMPTY = DoubleArray(0)
    }
}
