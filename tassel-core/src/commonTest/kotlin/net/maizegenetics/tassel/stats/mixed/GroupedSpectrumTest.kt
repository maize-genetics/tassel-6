package net.maizegenetics.tassel.stats.mixed

import kotlinx.coroutines.test.runTest
import net.maizegenetics.tassel.math.DenseMatrix
import net.maizegenetics.tassel.math.SymmetricEigenDecomposition
import kotlin.math.abs
import kotlin.math.max
import kotlin.random.Random
import kotlin.test.Test
import kotlin.test.assertContentEquals
import kotlin.test.assertEquals
import kotlin.test.assertFailsWith
import kotlin.test.assertTrue

/**
 * [GroupedSpectrum]: the eigenbasis of a compressed kinship's `Z K Z'` from its groups, against a dense decomposition
 * of `Z K Z'` and the REML function in a dense basis.
 */
class GroupedSpectrumTest {
    private val fixtures = MixedModelFixtures

    /** Replicated taxa in interleaved groups, so `Z` is neither sorted nor one observation per taxon. */
    private fun replicated(): KinshipIncidence {
        val taxa = 16
        val kinship = fixtures.kinship(fixtures.markerKinship(taxa, 40, seed = 206))
        val random = Random(206)
        val observed = List(30) { if (it < taxa) "T$it" else "T${random.nextInt(taxa)}" }.shuffled(random)
        return KinshipIncidence.of(kinship, observed).compress(IntArray(taxa) { it % 5 })
    }

    /**
     * Groups whose kinship has the eigenvalues 3, 1, and -1 (an indefinite kinship accepted with a loose tolerance):
     * the negative eigenvalue comes after the `n - g` zeros.
     */
    private fun indefinite(): KinshipIncidence {
        val groups = arrayOf(doubleArrayOf(1.0, 0.0, 2.0), doubleArrayOf(0.0, 1.0, 0.0), doubleArrayOf(2.0, 0.0, 1.0))
        val values = Array(6) { r -> DoubleArray(6) { c -> groups[r / 2][c / 2] } }
        val observed = listOf("T0", "T1", "T2", "T3", "T4", "T5", "T0", "T3", "T5", "T5")
        return KinshipIncidence.of(fixtures.kinship(values), observed).compress(IntArray(6) { it / 2 })
    }

    /** One group: `Z K Z'` is a constant matrix, with one eigenvalue that is not zero. */
    private fun oneGroup(): KinshipIncidence =
        KinshipIncidence.of(fixtures.ar1Kinship(7, 0.5), fixtures.names(7)).compress(IntArray(7))

    private suspend fun spectrum(incidence: KinshipIncidence): Triple<GroupedSpectrum, DoubleArray, DenseMatrix> {
        val n = incidence.observations
        val y = fixtures.gaussians(n, seed = 1).map { 10.0 + it }.toDoubleArray()
        val x = fixtures.design(n, fixtures.gaussians(n, seed = 2))
        return Triple(GroupedSpectrum.of(incidence, y, x) {}, y, x)
    }

    /**
     * The basis is orthonormal and reconstructs `Z K Z'`, its eigenvalues are a dense decomposition's with the `n - g`
     * zeros exact, and the rotated response and design are `U' y` and `U' X` up to the sign of each row.
     */
    @Test
    fun theGroupsGiveAnOrthonormalEigenbasisOfZkz() = runTest {
        val cases = listOf("replicated" to replicated(), "indefinite" to indefinite(), "one group" to oneGroup())
        for ((name, incidence) in cases) {
            val n = incidence.observations
            val g = incidence.groups
            val (spectrum, y, x) = spectrum(incidence)
            val lambda = spectrum.eigenvalues
            val dense = SymmetricEigenDecomposition.of(n) { r, c -> incidence.covariance(r, c) }
            for (i in 0 until n) assertEquals(dense.eigenvalue(i), lambda[i], 1e-12, "$name: eigenvalue $i")
            for (i in 1 until n) assertTrue(lambda[i - 1] >= lambda[i], "$name: eigenvalues out of order at $i")
            assertTrue(lambda.count { it == 0.0 } >= n - g, "$name: ${n - g} exact zeros")

            val rotation = spectrum.rotation
            assertContentEquals(lambda, rotation.eigenvalues(), name)
            val u = rotation.vectors
            for (a in 0 until n) {
                for (b in a until n) {
                    var dot = 0.0
                    for (i in 0 until n) dot += u[i, a] * u[i, b]
                    assertEquals(if (a == b) 1.0 else 0.0, dot, 1e-13, "$name: U'U at ($a, $b)")
                }
                for (b in 0 until n) {
                    var value = 0.0
                    for (k in 0 until n) value += u[a, k] * lambda[k] * u[b, k]
                    assertEquals(incidence.covariance(a, b), value, 1e-12, "$name: U L U' at ($a, $b)")
                }
            }

            val expected = DenseMatrix(n, 1 + x.columns)
            rotation.rotate(y).copyInto(expected.data)
            val rotatedX = rotation.rotate(x)
            rotatedX.data.copyInto(expected.data, n)
            for (k in 0 until n) {
                val actual = DoubleArray(expected.columns) {
                    if (it == 0) spectrum.response[k] else spectrum.design[k, it - 1]
                }
                var dot = 0.0
                for (c in actual.indices) dot += actual[c] * expected[k, c]
                val sign = if (dot < 0.0) -1.0 else 1.0
                for (c in actual.indices) {
                    val scale = max(1.0, abs(expected[k, c]))
                    assertEquals(expected[k, c], sign * actual[c], 1e-12 * scale, "$name: row $k, column $c")
                }
            }
        }
    }

    /**
     * The REML function of the grouped spectrum is the one in the dense basis of [GroupedSpectrum.rotation], and both
     * equal a dense Cholesky REML of `Z K Z' + delta I` wherever that is positive definite.
     */
    @Test
    fun theRemlFunctionIsTheDenseOne() = runTest {
        for (incidence in listOf(replicated(), indefinite())) {
            val (spectrum, y, x) = spectrum(incidence)
            val grouped = RestrictedLikelihood(spectrum.eigenvalues, spectrum.response, spectrum.design)
            val rotation = spectrum.rotation
            val basis = RestrictedLikelihood(rotation.eigenvalues(), rotation.rotate(y), rotation.rotate(x))
            val n = incidence.observations
            val a = Array(n) { r -> DoubleArray(n) { c -> incidence.covariance(r, c) } }
            val lowest = -spectrum.eigenvalues.min()
            for (delta in listOf(1.5, 3.0, 10.0, 1e3).map { it + max(0.0, lowest) }) {
                val value = grouped.logLikelihood(grouped.evaluate(delta))
                val dense = NullMixedModelTest.denseLogLikelihood(a, y, x, delta)
                assertEquals(basis.logLikelihood(basis.evaluate(delta)), value, 1e-10 * abs(value), "delta $delta")
                assertEquals(dense, value, 1e-9 * abs(value), "delta $delta")
            }
        }
    }

    /** Forming the basis ahead with progress gives the basis formed on first use, bit for bit, and reports. */
    @Test
    fun aPreparedBasisIsTheLazyOne() = runTest {
        val incidence = replicated()
        val (lazy, _, _) = spectrum(incidence)
        val (prepared, _, _) = spectrum(incidence)
        val fractions = ArrayList<Double>()
        prepared.prepare { fractions += it }
        assertEquals(1.0, fractions.last())
        assertTrue(fractions.zipWithNext().all { (a, b) -> a <= b })
        assertContentEquals(lazy.rotation.vectors.data, prepared.rotation.vectors.data)
        assertContentEquals(lazy.rotation.eigenvalues(), prepared.rotation.eigenvalues())
        val again = ArrayList<Double>()
        prepared.prepare { again += it }
        assertTrue(again.isEmpty(), "a formed basis is not formed again")
    }

    /** A fit with a compressed kinship carries the grouped spectrum's basis and its own likelihood. */
    @Test
    fun aCompressedFitUsesTheGroups() = runTest {
        val incidence = replicated()
        val n = incidence.observations
        val y = fixtures.gaussians(n, seed = 3).map { 5.0 + it }.toDoubleArray()
        val x = fixtures.design(n)
        val model = (NullMixedModel.fit(y, x, incidence) as NullModelFit.Success).model
        val a = Array(n) { r -> DoubleArray(n) { c -> incidence.covariance(r, c) } }
        val dense = NullMixedModelTest.denseLogLikelihood(a, y, x, model.delta)
        assertEquals(dense, model.logLikelihood, 1e-9 * abs(dense))
        assertEquals(model.logLikelihood, model.logLikelihoodAt(model.delta))
        assertTrue(model.kinship.minEigenvalue <= 0.0, "the zeros are among the eigenvalues")
        assertEquals(n, model.rotation.size)
        assertTrue(model.rotation.eigenvalues().count { it == 0.0 } >= n - incidence.groups)
    }

    @Test
    fun anUncompressedKinshipIsRefused() = runTest {
        val incidence = KinshipIncidence.of(fixtures.ar1Kinship(4, 0.5), fixtures.names(4))
        assertFailsWith<IllegalArgumentException> {
            GroupedSpectrum.of(incidence, DoubleArray(4), fixtures.design(4)) {}
        }
    }
}
