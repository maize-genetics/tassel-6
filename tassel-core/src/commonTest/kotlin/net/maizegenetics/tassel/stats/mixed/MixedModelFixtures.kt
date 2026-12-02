package net.maizegenetics.tassel.stats.mixed

import net.maizegenetics.tassel.distance.DistanceMatrix
import net.maizegenetics.tassel.math.DenseMatrix
import net.maizegenetics.tassel.taxa.TaxaList
import kotlin.math.PI
import kotlin.math.abs
import kotlin.math.cos
import kotlin.math.ln
import kotlin.math.pow
import kotlin.math.sqrt
import kotlin.random.Random

/** Small synthetic kinships, responses, and designs for the mixed-model tests. */
internal object MixedModelFixtures {
    fun names(n: Int): List<String> = List(n) { "T$it" }

    /** A kinship holding [values] (only the lower triangle is read), stored as `Float` like every kinship file. */
    fun kinship(values: Array<DoubleArray>, taxa: List<String> = names(values.size)): DistanceMatrix {
        val n = values.size
        val lower = FloatArray(DistanceMatrix.triangleSize(n))
        var next = 0
        for (row in 0 until n) for (column in 0..row) lower[next++] = values[row][column].toFloat()
        return DistanceMatrix(TaxaList.of(taxa), lower)
    }

    /** The kinship as the `Double` values a fit reads. */
    fun values(kinship: DistanceMatrix): Array<DoubleArray> = Array(kinship.numberOfTaxa) { r ->
        DoubleArray(kinship.numberOfTaxa) { c -> kinship.distance(r, c).toDouble() }
    }

    /** `G G' / m` for `m` random centered markers: positive semidefinite, singular when `m < n`. */
    fun markerKinship(n: Int, markers: Int, seed: Int): Array<DoubleArray> {
        val random = Random(seed)
        val g = Array(n) { DoubleArray(markers) }
        for (j in 0 until markers) {
            val p = random.nextDouble(0.1, 0.9)
            val column = DoubleArray(n) { allele(random, p) + allele(random, p) }
            val mean = column.average()
            for (i in 0 until n) g[i][j] = column[i] - mean
        }
        return Array(n) { r -> DoubleArray(n) { c -> (0 until markers).sumOf { g[r][it] * g[c][it] } / markers } }
    }

    private fun allele(random: Random, p: Double): Double = if (random.nextDouble() < p) 1.0 else 0.0

    /** `K[i][j] = rho^|i - j|`, positive definite for `|rho| < 1`, cheap to build at any size. */
    fun ar1Kinship(n: Int, rho: Double): DistanceMatrix {
        val lower = FloatArray(DistanceMatrix.triangleSize(n))
        var next = 0
        for (row in 0 until n) for (column in 0..row) lower[next++] = rho.pow(abs(row - column)).toFloat()
        return DistanceMatrix(TaxaList.of(names(n)), lower)
    }

    /** A design with an intercept and the given covariates as columns. */
    fun design(n: Int, vararg covariates: DoubleArray): DenseMatrix {
        val matrix = DenseMatrix(n, 1 + covariates.size)
        for (i in 0 until n) matrix[i, 0] = 1.0
        covariates.forEachIndexed { k, values -> for (i in 0 until n) matrix[i, k + 1] = values[i] }
        return matrix
    }

    /**
     * `y = 10 + weight * g / sd(g) + e` with `g = K z` and `z`, `e` standard normal: a genetic signal along the kinship's
     * leading directions plus unit noise, so [weight] moves `h^2` between its ends.
     */
    fun response(kinship: Array<DoubleArray>, weight: Double, seed: Int): DoubleArray {
        val random = Random(seed)
        val n = kinship.size
        val z = DoubleArray(n) { random.nextGaussian() }
        val g = DoubleArray(n) { i -> (0 until n).sumOf { kinship[i][it] * z[it] } }
        val sd = sqrt(g.sumOf { it * it } / n)
        return DoubleArray(n) { 10.0 + weight * g[it] / sd + random.nextGaussian() }
    }

    /** Standard normal draws; [Random] with a seed is the same sequence on every target, so the data are too. */
    fun gaussians(n: Int, seed: Int): DoubleArray {
        val random = Random(seed)
        return DoubleArray(n) { random.nextGaussian() }
    }

    private fun Random.nextGaussian(): Double {
        // Box-Muller.
        var u = nextDouble()
        while (u == 0.0) u = nextDouble()
        return sqrt(-2.0 * ln(u)) * cos(2.0 * PI * nextDouble())
    }
}
