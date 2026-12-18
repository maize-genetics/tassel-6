package net.maizegenetics.tassel.stats.mixed

import kotlinx.coroutines.test.runTest
import net.maizegenetics.tassel.math.DenseMatrix
import net.maizegenetics.tassel.math.HouseholderQr
import net.maizegenetics.tassel.math.SymmetricEigenDecomposition
import kotlin.math.abs
import kotlin.math.ln
import kotlin.math.max
import kotlin.test.Test
import kotlin.test.assertEquals
import kotlin.test.assertTrue

/**
 * TASSEL 5's own EMMA formulation, kept as a test-only reference (ADR-0028): it decomposes the projected
 * `S (Z K Z' + bend I) S` and works with its `n - q` largest eigenvalues, where this port rotates once by the
 * eigenvectors of `Z K Z'`. The two give the same sums at every `delta`, so the same search finds the same optimum; and
 * the bend only lets EMMA tell the `n - q` eigenvalues it keeps from the `q` zeros of `S`.
 */
class EmmaReferenceTest {
    /**
     * `EMMAforDoubleMatrix.init` and `solve`, literally: bend, projection, decomposition, sorting by absolute value
     * (stable, as Java's object sort is), and `eta = U' y`.
     */
    private class EmmaReference(y: DoubleArray, x: DenseMatrix, a: Array<DoubleArray>) {
        val bend: Double
        val lambda: DoubleArray
        val eta2: DoubleArray

        init {
            val n = y.size
            val q = x.columns
            val minimum = SymmetricEigenDecomposition.of(a).eigenvalues().min()
            bend = if (minimum < 0.01) -minimum + 0.5 else 0.0
            val s = projection(x)
            val bent = Array(n) { r -> DoubleArray(n) { c -> a[r][c] + if (r == c) bend else 0.0 } }
            val sas = multiply(s, multiply(bent, s))
            val eigen = SymmetricEigenDecomposition.of(sas)
            val order = (0 until n).sortedByDescending { abs(eigen.eigenvalue(it)) }
            lambda = DoubleArray(n - q) { eigen.eigenvalue(order[it]) - bend }
            eta2 = DoubleArray(n - q) { k ->
                val u = eigen.eigenvector(order[k])
                val eta = (0 until n).sumOf { u[it] * y[it] }
                eta * eta
            }
        }

        /** EMMA's sums `A, B, C, D, E` and `sum(log(lambda + delta))` at [delta]. */
        fun sums(delta: Double): DoubleArray {
            val result = DoubleArray(6)
            for (i in lambda.indices) {
                val v = lambda[i] + delta
                result[0] += eta2[i] / v
                result[1] += eta2[i] / (v * v)
                result[2] += eta2[i] / (v * v * v)
                result[3] += 1.0 / v
                result[4] += 1.0 / (v * v)
                result[5] += ln(v)
            }
            return result
        }

        companion object {
            /** `S = I - X (X'X)^-1 X'`. */
            fun projection(x: DenseMatrix): Array<DoubleArray> {
                val n = x.rows
                val qr = HouseholderQr.of(x, pivot = false)
                val basis = DenseMatrix(n, x.columns)
                for (k in 0 until x.columns) basis[k, k] = 1.0
                qr.applyQ(basis)
                return Array(n) { r ->
                    DoubleArray(n) { c ->
                        (if (r == c) 1.0 else 0.0) - (0 until x.columns).sumOf { basis[r, it] * basis[c, it] }
                    }
                }
            }

            fun multiply(a: Array<DoubleArray>, b: Array<DoubleArray>): Array<DoubleArray> {
                val n = a.size
                return Array(n) { r -> DoubleArray(n) { c -> (0 until n).sumOf { a[r][it] * b[it][c] } } }
            }
        }
    }

    private class Case(val name: String, val a: Array<DoubleArray>, val y: DoubleArray, val x: DenseMatrix)

    private val fixtures = MixedModelFixtures

    private fun cases(): List<Case> {
        val n = 30
        val covariate = fixtures.gaussians(n, seed = 40)
        val positive = fixtures.values(fixtures.ar1Kinship(n, 0.4))
        val singular = fixtures.values(fixtures.kinship(fixtures.markerKinship(n, 8, seed = 41)))
        return listOf(
            Case("positive definite", positive, fixtures.response(positive, 1.0, 42), fixtures.design(n, covariate)),
            Case("singular", singular, fixtures.response(singular, 1.0, 43), fixtures.design(n, covariate)),
            Case("intercept only", singular, fixtures.response(singular, 0.5, 44), fixtures.design(n)),
        )
    }

    private suspend fun likelihood(case: Case): RestrictedLikelihood {
        val n = case.y.size
        val eigen = SymmetricEigenDecomposition.of(case.a)
        val rotation = MixedModelRotation(eigen)
        return RestrictedLikelihood(eigen.eigenvalues(), rotation.rotate(case.y), rotation.rotate(case.x))
            .also { assertEquals(n - case.x.columns, it.residualDf) }
    }

    private fun assertClose(expected: Double, actual: Double, relative: Double, what: String) {
        assertTrue(
            abs(actual - expected) <= relative * max(abs(expected), 1e-12),
            "$what: expected $expected, got $actual",
        )
    }

    @Test
    fun theRotatedSumsAreEmmasAtEveryDelta() = runTest {
        for (case in cases()) {
            val emma = EmmaReference(case.y, case.x, case.a)
            val likelihood = likelihood(case)
            for (delta in listOf(1e-5, 1e-3, 0.1, 1.0, 10.0, 1e3, 1e5)) {
                val point = likelihood.evaluate(delta)
                val expected = emma.sums(delta)
                val label = "${case.name} at delta $delta"
                assertClose(expected[0], point.a, 1e-9, "$label A")
                assertClose(expected[1], point.b, 1e-9, "$label B")
                assertClose(expected[2], point.c, 1e-8, "$label C")
                assertClose(expected[3], point.d, 1e-9, "$label D")
                assertClose(expected[4], point.e, 1e-8, "$label E")
                assertTrue(abs(expected[5] - point.logDetTerm) <= 1e-9 * max(1.0, abs(expected[5])), "$label log term")
                // d1 is twice the derivative: check it against a central difference where that is well conditioned.
                if (delta in 0.1..1e3) {
                    val h = delta * 1e-4
                    val numeric = (
                        likelihood.logLikelihood(likelihood.evaluate(delta + h)) -
                            likelihood.logLikelihood(likelihood.evaluate(delta - h))
                        ) / (2 * h)
                    assertTrue(
                        abs(likelihood.d1(point) / 2 - numeric) <= 1e-6 * max(1.0, abs(numeric)),
                        "$label: d1 / 2 = ${likelihood.d1(point) / 2}, numeric $numeric",
                    )
                }
            }
        }
    }

    @Test
    fun tassel5sBendOnlySeparatesTheEigenvaluesEmmaKeeps() = runTest {
        // EMMA's eigenvalues, bend added and subtracted, equal those of the projection of Z K Z' onto the n - q error
        // contrasts (Q2' A Q2 for an orthonormal basis Q2 of null(X')), which involve no bend at all.
        for (case in cases()) {
            val emma = EmmaReference(case.y, case.x, case.a)
            val n = case.y.size
            val q = case.x.columns
            val qr = HouseholderQr.of(case.x, pivot = false)
            val complement = DenseMatrix(n, n - q)
            for (k in 0 until n - q) complement[q + k, k] = 1.0
            qr.applyQ(complement)
            val compressed = Array(n - q) { r ->
                DoubleArray(n - q) { c ->
                    var sum = 0.0
                    for (i in 0 until n) for (j in 0 until n) sum += complement[i, r] * case.a[i][j] * complement[j, c]
                    sum
                }
            }
            val expected = SymmetricEigenDecomposition.of(compressed).eigenvalues()
            val actual = emma.lambda.sortedArrayDescending()
            for (i in expected.indices) {
                assertTrue(
                    abs(expected[i] - actual[i]) <= 1e-10 * max(1.0, abs(expected[0])),
                    "${case.name} eigenvalue $i",
                )
            }
            if (case.name == "positive definite") {
                assertEquals(0.0, emma.bend)
            } else {
                assertTrue(emma.bend > 0.49, "${case.name}: TASSEL 5 bends a singular kinship (bend ${emma.bend})")
            }
        }
    }
}
