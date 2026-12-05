package net.maizegenetics.tassel.stats.mixed

import net.maizegenetics.tassel.math.DenseMatrix
import net.maizegenetics.tassel.math.SymmetricEigenDecomposition
import kotlin.math.sqrt

/**
 * The eigenbasis of `Z K Z'` for a compressed random effect ([KinshipIncidence.compress], TASSEL 5's compressed MLM),
 * found from its `g` groups instead of its `n` observations: what [NullMixedModel.fit] needs, in `O(g^3 + n q)` for
 * `q` fixed-effect columns where a decomposition of `Z K Z'` costs `O(n^3)` (tassel-6#199's follow-up).
 *
 * With `D = Z' Z` the diagonal of observations per group, `Z D^(-1/2)` has orthonormal columns and
 * `Z K Z' = (Z D^(-1/2)) M (Z D^(-1/2))'` for the `g x g` matrix `M = D^(1/2) K D^(1/2)`. So each eigenpair
 * `(mu, v)` of `M` gives the eigenpair `(mu, Z D^(-1/2) v)` of `Z K Z'`, and the other `n - g` eigenvalues are exactly
 * zero, on the orthogonal complement of the group indicators. Replicated taxa need nothing more: `Z` maps each
 * observation to the group of its taxon.
 *
 * Any orthonormal basis of the complement completes an eigenbasis, and the REML function and every P3D or per-marker
 * statistic are the same in all of them (ADR-0028 rotates by any eigenbasis). Here it is the Helmert contrasts within
 * each group: for a group whose observations are `i_1 < ... < i_c`, contrast `k = 1 .. c - 1` is
 * `(e_(i_1) + ... + e_(i_k) - k e_(i_(k+1))) / sqrt(k (k + 1))`, so rotating a vector onto them is a running sum.
 *
 * The eigenvalues are largest first, as a decomposition of `Z K Z'` orders them: the positive `mu`, then the `n - g`
 * zeros (the contrasts, group by group), then the other `mu`. [of] finds them and rotates the response and the
 * design without forming `V` ([SymmetricEigenDecomposition.project]), which is all a REML search needs. The `n x n`
 * basis itself ([rotation]) decomposes `M` again with its eigenvectors, so a caller that tries many groupings
 * (`Optimum`) forms it only for the one it keeps.
 *
 * @property eigenvalues the `n` eigenvalues of `Z K Z'`, largest first
 * @property response `U' y`, up to the sign of each row that belongs to an eigenvector of `M` ([rotation] signs those
 *   vectors by [SymmetricEigenDecomposition]'s convention, which needs `V`); a row and its sign enter every statistic
 *   together with the same row of [design], so none depends on it
 * @property design `U' X`, with [response]'s signs
 */
internal class GroupedSpectrum private constructor(
    private val layout: GroupLayout,
    val eigenvalues: DoubleArray,
    val response: DoubleArray,
    val design: DenseMatrix,
) {
    private var prepared: MixedModelRotation? = null
    private val formed =
        lazy { prepared ?: layout.basis(SymmetricEigenDecomposition.of(layout.groups, layout::element)) }

    /**
     * `U`, with these [eigenvalues]: the columns of `Z D^(-1/2) V` and the Helmert contrasts in the order above. Formed
     * on first use, by a decomposition that reports no progress, unless [prepare] formed it first.
     */
    val rotation: MixedModelRotation get() = formed.value

    /** Forms [rotation] now, reporting the decomposition of `M` to [progress] as [SymmetricEigenDecomposition] does. */
    suspend fun prepare(progress: suspend (fraction: Double) -> Unit) {
        if (formed.isInitialized() || prepared != null) return
        prepared = layout.basis(SymmetricEigenDecomposition.of(layout.groups, progress, layout::element))
    }

    companion object {
        /**
         * The spectrum of [kinship]'s `Z K Z'` and the rotation of [response] and [design] (`n x q`, one row per
         * observation, in [kinship]'s order) onto it, reporting the decomposition of `M` to [progress].
         */
        suspend fun of(
            kinship: KinshipIncidence,
            response: DoubleArray,
            design: DenseMatrix,
            progress: suspend (fraction: Double) -> Unit,
        ): GroupedSpectrum {
            require(kinship.isCompressed) { "a grouped spectrum needs a compressed kinship" }
            val n = kinship.observations
            require(response.size == n && design.rows == n) {
                "response has ${response.size} values, design ${design.rows} rows, kinship $n observations"
            }
            val layout = GroupLayout(kinship)
            val g = layout.groups
            val q = design.columns

            // B = D^(-1/2) Z' [y X], so V' B = (Z D^(-1/2) V)' [y X].
            val sums = DenseMatrix(g, q + 1)
            layout.groupSums(response, 0, sums.data, 0)
            for (k in 0 until q) layout.groupSums(design.data, k * n, sums.data, (k + 1) * g)
            val projection = SymmetricEigenDecomposition.project(g, sums, progress, layout::element)
            val mu = projection.values
            val positive = layout.positive(mu)
            val zeros = n - g

            val eigenvalues = DoubleArray(n)
            for (j in 0 until g) eigenvalues[layout.position(j, positive)] = mu[j]
            val rotatedResponse = DoubleArray(n)
            val rotatedDesign = DenseMatrix(n, q)
            val projected = projection.projected.data
            for (j in 0 until g) {
                val target = layout.position(j, positive)
                rotatedResponse[target] = projected[j]
                for (k in 0 until q) rotatedDesign.data[k * n + target] = projected[(k + 1) * g + j]
            }
            if (zeros > 0) {
                layout.contrasts(response, 0, rotatedResponse, positive)
                for (k in 0 until q) layout.contrasts(design.data, k * n, rotatedDesign.data, k * n + positive)
            }
            return GroupedSpectrum(layout, eigenvalues, rotatedResponse, rotatedDesign)
        }
    }
}

/**
 * How a compressed [kinship]'s observations fall into its groups: `D`, the observations of each group in observation
 * order, and the matrix `M = D^(1/2) K D^(1/2)` whose spectrum gives `Z K Z'`'s ([GroupedSpectrum]).
 */
private class GroupLayout(private val kinship: KinshipIncidence) {
    val observations: Int = kinship.observations
    val groups: Int = kinship.groups

    /** The group of each observation. */
    private val level = IntArray(observations) { kinship.levelOf(it) }

    /** The observations of group `j` are `order[start[j] until start[j + 1]]`, in observation order. */
    private val start = IntArray(groups + 1)
    private val order = IntArray(observations)

    /** `sqrt(D)`: the square root of each group's observations. */
    private val scale: DoubleArray

    init {
        for (group in level) start[group + 1]++
        for (j in 0 until groups) start[j + 1] += start[j]
        val next = start.copyOf(groups)
        for (i in 0 until observations) order[next[level[i]]++] = i
        scale = DoubleArray(groups) { sqrt((start[it + 1] - start[it]).toDouble()) }
    }

    /** Element ([row], [column]) of `M = D^(1/2) K D^(1/2)`: the same value every time it is asked for. */
    fun element(row: Int, column: Int): Double = scale[row] * kinship.level(row, column) * scale[column]

    /** How many of [mu], largest first, are positive: their eigenvectors come before the zeros. */
    fun positive(mu: DoubleArray): Int {
        var count = 0
        while (count < mu.size && mu[count] > 0.0) count++
        return count
    }

    /** Where eigenvalue [j] of `M` goes among the `n` of `Z K Z'`, after the zeros when it is not positive. */
    fun position(j: Int, positive: Int): Int = if (j < positive) j else j + observations - groups

    /** `D^(-1/2) Z' x` for the `n` values of [source] from [offset], into [target] from [into]. */
    fun groupSums(source: DoubleArray, offset: Int, target: DoubleArray, into: Int) {
        for (j in 0 until groups) {
            var sum = 0.0
            for (t in start[j] until start[j + 1]) sum += source[offset + order[t]]
            target[into + j] = sum / scale[j]
        }
    }

    /** The `n - g` Helmert contrasts of the `n` values of [source] from [offset], into [target] from [into]. */
    fun contrasts(source: DoubleArray, offset: Int, target: DoubleArray, into: Int) {
        var p = into
        for (j in 0 until groups) {
            var running = source[offset + order[start[j]]]
            for (t in start[j] + 1 until start[j + 1]) {
                val k = t - start[j]
                val value = source[offset + order[t]]
                target[p++] = (running - k * value) / sqrt(k * (k + 1.0))
                running += value
            }
        }
    }

    /** The `n x n` basis of [GroupedSpectrum.rotation] from [eigen], the decomposition of `M` with its vectors. */
    fun basis(eigen: SymmetricEigenDecomposition): MixedModelRotation {
        val n = observations
        val mu = eigen.eigenvalues()
        val positive = positive(mu)
        val values = DoubleArray(n)
        val u = DenseMatrix(n, n)
        val data = u.data
        for (j in 0 until groups) {
            val target = position(j, positive)
            values[target] = mu[j]
            val column = target * n
            for (i in 0 until n) data[column + i] = eigen[level[i], j] / scale[level[i]]
        }
        var p = positive
        for (j in 0 until groups) {
            for (t in start[j] + 1 until start[j + 1]) {
                val k = t - start[j]
                val norm = sqrt(k * (k + 1.0))
                val column = p * n
                for (s in start[j] until t) data[column + order[s]] = 1.0 / norm
                data[column + order[t]] = -k / norm
                p++
            }
        }
        return MixedModelRotation(values, u)
    }
}
