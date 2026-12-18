package net.maizegenetics.tassel.stats.mixed

import net.maizegenetics.tassel.math.DenseMatrix
import net.maizegenetics.tassel.math.SymmetricEigenDecomposition
import net.maizegenetics.tassel.math.denseKernels
import net.maizegenetics.tassel.stats.model.Whitener
import kotlin.math.sqrt

/**
 * The eigenbasis of `Z K Z' = U diag(lambda) U'` and the rotation by `U'` that diagonalizes the covariance of a mixed
 * model (ADR-0028, the FaST-LMM/GEMMA form). With `V = sigma_g^2 (Z K Z' + delta I)`, rotating the response and the
 * design by `U'` leaves observations whose covariance is `sigma_g^2 diag(lambda + delta)`, so generalized least
 * squares at a fixed `delta` is ordinary least squares on rows weighted by `1 / sqrt(lambda_i + delta)`
 * ([whitener]). One decomposition serves the null model, every P3D marker test, and per-marker re-estimation.
 *
 * Eigenvalues are largest first and may include round-off below zero (or, for a kinship accepted with a loosened
 * tolerance, genuinely negative values); the covariance is positive definite only for `delta > -min(lambda)`. A
 * compressed kinship's basis comes from its groups ([GroupedSpectrum]), with the zero eigenvalues exact.
 */
class MixedModelRotation internal constructor(
    private val values: DoubleArray,
    /** `U`, the eigenvectors as columns (no copy): row `i` of `U` is `U' e_i`, the rotated indicator of observation `i`. */
    internal val vectors: DenseMatrix,
) {
    init {
        require(vectors.rows == values.size && vectors.columns == values.size) {
            "${values.size} eigenvalues for ${vectors.rows} x ${vectors.columns} eigenvectors"
        }
    }

    /** The eigenbasis [eigen] found, sharing its storage. */
    internal constructor(eigen: SymmetricEigenDecomposition) : this(eigen.eigenvalues(), eigen.vectorMatrix())

    /** Number of observations. */
    val size: Int get() = values.size

    /** Eigenvalue [index] of `Z K Z'`, counting from the largest. */
    fun eigenvalue(index: Int): Double {
        require(index in values.indices) { "index $index is outside 0 until $size" }
        return values[index]
    }

    /** A copy of the eigenvalues of `Z K Z'`, largest first. */
    fun eigenvalues(): DoubleArray = values.copyOf()

    /** `U' vector`, as a new array. [vector] holds one value per observation. */
    fun rotate(vector: DoubleArray): DoubleArray {
        require(vector.size == size) { "vector has ${vector.size} values, expected $size" }
        val result = DoubleArray(size)
        denseKernels.gemv(true, vectors, 1.0, vector, 0.0, result)
        return result
    }

    /** `U vector`, as a new array: the inverse of [rotate]. */
    fun unrotate(vector: DoubleArray): DoubleArray {
        require(vector.size == size) { "vector has ${vector.size} values, expected $size" }
        val result = DoubleArray(size)
        denseKernels.gemv(false, vectors, 1.0, vector, 0.0, result)
        return result
    }

    /** `U' matrix`, as a new matrix. [matrix] has one row per observation; its columns are rotated together. */
    suspend fun rotate(matrix: DenseMatrix): DenseMatrix {
        require(matrix.rows == size) { "matrix has ${matrix.rows} rows, expected $size" }
        val result = DenseMatrix(size, matrix.columns)
        denseKernels.gemm(true, false, 1.0, vectors, matrix, 0.0, result)
        return result
    }

    /**
     * The whitening operator `W = diag(1 / sqrt(lambda + delta)) U'`, with `W' W = (Z K Z' + delta I)^-1`, for
     * [net.maizegenetics.tassel.stats.model.GeneralizedLeastSquares] at a fixed [delta] (P3D, ADR-0028).
     *
     * @throws IllegalArgumentException when `Z K Z' + delta I` is not positive definite.
     */
    fun whitener(delta: Double): Whitener {
        require(delta.isFinite()) { "delta must be finite, not $delta" }
        val scale = DoubleArray(size) {
            val value = eigenvalue(it) + delta
            require(value > 0.0) {
                "Z K Z' + delta I is not positive definite at delta = $delta (eigenvalue ${eigenvalue(it)})"
            }
            1.0 / sqrt(value)
        }
        return object : Whitener {
            override val size: Int get() = this@MixedModelRotation.size

            override fun whiten(vector: DoubleArray) {
                val rotated = rotate(vector)
                for (i in rotated.indices) vector[i] = rotated[i] * scale[i]
            }
        }
    }
}
