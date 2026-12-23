package net.maizegenetics.tassel.stats.mixed

import kotlinx.coroutines.test.runTest
import net.maizegenetics.tassel.distance.DistanceMatrix
import net.maizegenetics.tassel.distance.KinshipProblem
import net.maizegenetics.tassel.distance.KinshipReport
import net.maizegenetics.tassel.math.Cholesky
import net.maizegenetics.tassel.math.CholeskyResult
import net.maizegenetics.tassel.math.DenseMatrix
import net.maizegenetics.tassel.math.HouseholderQr
import net.maizegenetics.tassel.math.SymmetricEigenDecomposition
import net.maizegenetics.tassel.stats.model.DesignColumn
import net.maizegenetics.tassel.stats.model.DesignMatrix
import net.maizegenetics.tassel.stats.model.GeneralizedLeastSquares
import net.maizegenetics.tassel.stats.model.LinearModelFit
import net.maizegenetics.tassel.stats.model.ModelSpec
import net.maizegenetics.tassel.stats.model.ModelTerm
import net.maizegenetics.tassel.stats.model.Whitener
import kotlin.math.PI
import kotlin.math.abs
import kotlin.math.ln
import kotlin.math.max
import kotlin.test.Test
import kotlin.test.assertContains
import kotlin.test.assertContentEquals
import kotlin.test.assertEquals
import kotlin.test.assertFailsWith
import kotlin.test.assertFalse
import kotlin.test.assertIs
import kotlin.test.assertTrue
import kotlin.test.fail

/** [NullMixedModel] on small synthetic problems: flags, failures, kinship handling, and identities. */
class NullMixedModelTest {
    private val fixtures = MixedModelFixtures

    private suspend fun fit(
        y: DoubleArray,
        x: DenseMatrix,
        kinship: DistanceMatrix,
        taxa: List<String> = fixtures.names(y.size),
        options: NullModelOptions = NullModelOptions(),
    ): NullModelFit = NullMixedModel.fit(y, x, KinshipIncidence.of(kinship, taxa), options)

    private suspend fun model(
        y: DoubleArray,
        x: DenseMatrix,
        kinship: DistanceMatrix,
        taxa: List<String> = fixtures.names(y.size),
        options: NullModelOptions = NullModelOptions(),
    ): NullMixedModel = when (val fit = fit(y, x, kinship, taxa, options)) {
        is NullModelFit.Success -> fit.model
        is NullModelFit.Failure -> fail("fit failed: ${fit.reason.message}")
    }

    private fun assertClose(expected: Double, actual: Double, relative: Double, what: String = "") {
        assertTrue(
            abs(actual - expected) <= relative * max(abs(expected), 1e-300),
            "$what: expected $expected, got $actual",
        )
    }

    @Test
    fun theDefaultSearchIsTassel5s() {
        val search = RemlSearch()
        assertEquals(1e-5, search.lowerDelta)
        assertEquals(1e5, search.upperDelta)
        assertEquals(100, search.gridPoints)
        assertEquals(1e-10, search.tolerance)
        assertEquals(50, search.maxIterations)
        assertEquals(3, search.maxRescans)
        assertFailsWith<IllegalArgumentException> { RemlSearch(lowerDelta = 0.0) }
        assertFailsWith<IllegalArgumentException> { RemlSearch(upperDelta = 1e-6) }
        assertFailsWith<IllegalArgumentException> { RemlSearch(gridPoints = 1) }
        assertFailsWith<IllegalArgumentException> { NullModelOptions(kinshipTolerance = -1.0) }
    }

    @Test
    fun anInteriorOptimumCarriesNoFlagsAndItsComponentsAreConsistent() = runTest {
        val k = fixtures.markerKinship(60, 200, seed = 1)
        val y = fixtures.response(k, weight = 1.5, seed = 2)
        val x = fixtures.design(60, fixtures.gaussians(60, seed = 3))
        val model = model(y, x, fixtures.kinship(k))
        assertEquals(emptySet(), model.flags)
        assertTrue(model.delta > 1e-5 && model.delta < 1e5, "delta ${model.delta}")
        assertTrue(model.search.converged && model.search.fromRefinement)
        assertEquals(60, model.observations)
        assertEquals(2, model.rank)
        assertEquals(58, model.residualDegreesOfFreedom)
        assertClose(model.delta * model.geneticVariance, model.residualVariance, 1e-15)
        assertClose(model.geneticVariance / (model.geneticVariance + model.residualVariance), model.heritability, 1e-14)
        assertEquals(100, model.search.grid.size)
        assertClose(1e-5, model.search.grid.first().delta, 1e-15)
        assertClose(1e5, model.search.grid.last().delta, 1e-15)
        // The optimum beats every grid point, and nudging delta either way lowers the likelihood.
        for (point in model.search.grid) assertTrue(model.logLikelihood >= point.logLikelihood)
        assertTrue(model.logLikelihood > model.logLikelihoodAt(model.delta * 1.01))
        assertTrue(model.logLikelihood > model.logLikelihoodAt(model.delta / 1.01))
        // TASSEL 5's -2LnLikelihood differs from -2 l only by its constant: m log(m / 2) vs m log(floor(m / 2)), m = 58.
        assertClose(-2.0 * model.logLikelihood, model.tassel5MinusTwoLogLikelihood, 1e-12)
        val odd =
            model(
                y.copyOf(59),
                fixtures.design(59, fixtures.gaussians(59, seed = 3)),
                fixtures.kinship(k).subset(fixtures.names(59)).matrix,
            )
        val m = 57.0
        assertClose(m * ln(m / 2 / 28), odd.tassel5MinusTwoLogLikelihood + 2.0 * odd.logLikelihood, 1e-9)
    }

    @Test
    fun aGeneticResponseOnTheLeadingProjectedDirectionPinsDeltaAtTheLowerEnd() = runTest {
        // With y on the top eigenvector of S K S, the profile likelihood falls as delta grows: h^2 is at its upper end.
        val k = fixtures.kinship(fixtures.markerKinship(30, 100, seed = 4))
        val direction = projectedEigenvector(fixtures.values(k), largest = true)
        val y = DoubleArray(30) { 5.0 + 3.0 * direction[it] }
        val model = model(y, fixtures.design(30), k)
        assertEquals(setOf(MixedModelFlag.BoundaryLow), model.flags)
        assertEquals(model.search.grid.first().delta, model.delta)
        assertFalse(model.search.fromRefinement)
    }

    @Test
    fun aResponseOnTheTrailingProjectedDirectionPinsDeltaAtTheUpperEnd() = runTest {
        val k = fixtures.kinship(fixtures.markerKinship(30, 100, seed = 4))
        val direction = projectedEigenvector(fixtures.values(k), largest = false)
        val y = DoubleArray(30) { 5.0 + 3.0 * direction[it] }
        val model = model(y, fixtures.design(30), k)
        assertEquals(setOf(MixedModelFlag.BoundaryHigh), model.flags)
        assertEquals(model.search.grid.last().delta, model.delta)
        assertTrue(model.heritability < 1e-4)
    }

    @Test
    fun anIdentityKinshipGivesAFlatLikelihoodAndOnlyTheTotalVarianceIsDetermined() = runTest {
        val n = 40
        val identity = fixtures.kinship(Array(n) { r -> DoubleArray(n) { c -> if (r == c) 1.0 else 0.0 } })
        val covariate = fixtures.gaussians(n, seed = 5)
        val y = DoubleArray(n) { 3.0 + 2.0 * covariate[it] }.also { y ->
            val noise = fixtures.gaussians(n, seed = 6)
            for (i in y.indices) y[i] += noise[i]
        }
        val model = model(y, fixtures.design(n, covariate), identity)
        assertContains(model.flags, MixedModelFlag.FlatLikelihood)
        // sigma_g^2 + sigma_e^2 is the ordinary least-squares residual variance whatever delta the search returned.
        val ols = LinearModelFit.of(rawDesign(fixtures.design(n, covariate), y))
        assertClose(ols.residualVariance, model.geneticVariance + model.residualVariance, 1e-10)
    }

    @Test
    fun aKinshipInsideTheFixedEffectsGivesAFlatLikelihoodWhoseRoundOffIsNotSearched() = runTest {
        // An all-zero kinship and a constant one both lie in the intercept's column space, so P Z K Z' P = 0: the
        // likelihood does not depend on delta and its derivatives are round-off. TASSEL 5's search refines every sign
        // change of that round-off; with the zero kinship (H = delta I exactly, so d1 and d2 are both round-off) its
        // Newton steps leave every bracket and the nested rescans ran for minutes before the flat grid ended the search.
        val n = 40
        val covariate = fixtures.gaussians(n, seed = 5)
        val noise = fixtures.gaussians(n, seed = 6)
        val y = DoubleArray(n) { 3.0 + 2.0 * covariate[it] + noise[it] }
        val x = fixtures.design(n, covariate)
        val ols = LinearModelFit.of(rawDesign(x, y))
        for (value in listOf(0.0, 0.5)) {
            val what = "kinship of $value"
            val model = model(y, x, fixtures.kinship(Array(n) { DoubleArray(n) { value } }))
            assertContains(model.flags, MixedModelFlag.FlatLikelihood, what)
            assertTrue(model.search.flat, what)
            // The grid alone decides: no bracket is refined, and the grid's best point is the answer.
            assertEquals(emptyList(), model.search.refinements, what)
            assertFalse(model.search.fromRefinement, what)
            assertEquals(RemlSearch().gridPoints, model.search.evaluations, what)
            assertEquals(model.search.grid[model.search.gridMaximum].delta, model.delta, what)
            // P = M / sigma_e^2 for the OLS residual projection M: sigma_e^2 is determined, sigma_g^2 is not.
            assertClose(ols.residualVariance, model.residualVariance, 1e-8, what)
        }
    }

    @Test
    fun aSingularSemidefiniteKinshipFitsAndRecordsTassel5sBend() = runTest {
        // Rank 8 of 30: TASSEL 5 bends it (its smallest eigenvalue is zero), the default validation accepts it.
        val values = fixtures.markerKinship(30, 8, seed = 7)
        val k = fixtures.kinship(values)
        val y = fixtures.response(values, weight = 1.0, seed = 8)
        val model = model(y, fixtures.design(30), k)
        assertFalse(MixedModelFlag.IndefiniteKinship in model.flags)
        assertTrue(abs(model.kinship.minEigenvalue) < 1e-5, "min eigenvalue ${model.kinship.minEigenvalue}")
        assertClose(0.5 - model.kinship.minEigenvalue, model.kinship.tassel5Bend, 1e-15)
        assertTrue(model.kinship.lowerDeltaBound < 1e-5)
        assertTrue(model.logLikelihood.isFinite())
    }

    @Test
    fun aPositiveDefiniteKinshipAboveTassel5sThresholdIsNotBent() = runTest {
        val k = fixtures.ar1Kinship(25, 0.3)
        val model = model(fixtures.response(fixtures.values(k), 1.0, seed = 9), fixtures.design(25), k)
        assertTrue(model.kinship.minEigenvalue > 0.01)
        assertEquals(0.0, model.kinship.tassel5Bend)
        assertEquals(0.0, model.kinship.lowerDeltaBound)
    }

    @Test
    fun anIndefiniteKinshipFailsByDefaultAndFitsOnlyWhereTheCovarianceIsPositiveDefiniteWhenAccepted() = runTest {
        // A positive definite kinship with one direction pushed below zero: eigenvalue -0.05 against a largest of about 0.7.
        val n = 30
        val base = fixtures.markerKinship(n, 200, seed = 10)
        val eigen = SymmetricEigenDecomposition.of(base)
        val u = eigen.eigenvector(n - 1)
        val drop = eigen.eigenvalue(n - 1) + 0.05
        val bent = Array(n) { r -> DoubleArray(n) { c -> base[r][c] - drop * u[r] * u[c] } }
        val k = fixtures.kinship(bent)
        val y = fixtures.response(base, weight = 1.5, seed = 12)
        val x = fixtures.design(n)

        val failed = fit(y, x, k)
        assertIs<NullModelFit.Failure>(failed)
        val reason = assertIs<NullModelFailure.InvalidKinship>(failed.reason)
        assertTrue(reason.report.problems.single() is KinshipProblem.NotPositiveSemidefinite)
        assertContains(reason.message, "kinshipTolerance")

        val model = model(y, x, k, options = NullModelOptions(kinshipTolerance = 0.1))
        assertContains(model.flags, MixedModelFlag.IndefiniteKinship)
        assertTrue(model.kinship.indefinite)
        assertClose(0.05, model.kinship.lowerDeltaBound, 1e-5)
        assertTrue(model.delta > model.kinship.lowerDeltaBound)
        for (point in model.search.grid) {
            if (point.delta <= model.kinship.lowerDeltaBound) {
                assertTrue(point.logLikelihood.isNaN(), "delta ${point.delta}")
            } else {
                assertTrue(point.logLikelihood.isFinite(), "delta ${point.delta}")
            }
        }
        assertTrue(model.logLikelihoodAt(0.04).isNaN())
    }

    @Test
    fun aNonFiniteKinshipIsAFailedFit() = runTest {
        val values = fixtures.markerKinship(10, 30, seed = 13)
        values[3][2] = Double.NaN
        values[2][3] = Double.NaN
        val failed =
            assertIs<NullModelFit.Failure>(
                fit(fixtures.gaussians(10, 14), fixtures.design(10), fixtures.kinship(values)),
            )
        val reason = assertIs<NullModelFailure.InvalidKinship>(failed.reason)
        assertIs<KinshipProblem.NonFinite>(reason.report.problems.single())
        assertEquals(null, reason.report.minEigenvalue)
    }

    @Test
    fun failuresAreValuesNeverExceptions() = runTest {
        val k = fixtures.kinship(fixtures.markerKinship(6, 40, seed = 15))
        val y = fixtures.gaussians(6, seed = 16)

        val saturated = DenseMatrix(6, 6).also { for (i in 0 until 6) it[i, i] = 1.0 }
        val noDf = assertIs<NullModelFit.Failure>(fit(y, saturated, k)).reason
        assertEquals(NullModelFailure.NoResidualDegreesOfFreedom(6, 6), noDf)

        val constant = DoubleArray(6) { 4.25 }
        assertIs<NullModelFailure.ZeroResidualVariance>(
            assertIs<NullModelFit.Failure>(fit(constant, fixtures.design(6), k)).reason,
        )

        val missing = y.copyOf().also { it[2] = Double.NaN }
        assertEquals(
            NullModelFailure.NonFiniteData("the response", 2, Double.NaN).toString(),
            assertIs<NullModelFit.Failure>(fit(missing, fixtures.design(6), k)).reason.toString(),
        )
        val badDesign = fixtures.design(6, DoubleArray(6) { if (it == 4) Double.POSITIVE_INFINITY else 1.0 + it })
        assertIs<NullModelFailure.NonFiniteData>(assertIs<NullModelFit.Failure>(fit(y, badDesign, k)).reason)

        // Mismatched sizes and unknown taxa are caller errors, not failed fits.
        assertFailsWith<IllegalArgumentException> { fit(y.copyOf(5), fixtures.design(6), k, fixtures.names(6)) }
        assertFailsWith<IllegalArgumentException> { KinshipIncidence.of(k, listOf("T0", "nobody")) }
    }

    /**
     * A reason spells its numbers as Java writes them, on every platform, because `mlm` puts it in a warning and in the
     * modern report. Kotlin/Wasm's own spellings are 1.25e-14, 0.000045399929762484854, 0.000025, and
     * -0.000023673288576526727 (tassel-6#306).
     */
    @Test
    fun reasonsGiveTheirNumbersAsJavaWritesThem() {
        assertEquals(
            "the fixed effects fit the response exactly (residual norm 1.25E-14 against 3.5)",
            NullModelFailure.ZeroResidualVariance(1.25e-14, 3.5).message,
        )
        // exp(-10), where the REML search's lower bound puts delta.
        assertEquals(
            "the REML likelihood is not finite anywhere in the search interval " +
                "(search ended at delta = 4.5399929762484854E-5)",
            NullModelFailure.NonFiniteLikelihood(4.5399929762484854E-5).message,
        )
        fun invalid(problem: KinshipProblem) =
            NullModelFailure.InvalidKinship(KinshipReport(2, 1e-6, 0.0, null, null, null, listOf(problem))).message
        assertEquals(
            "the kinship matrix is not usable: the matrix is not symmetric; " +
                "rows 1 and 0 differ by 2.5E-5 at those columns",
            invalid(KinshipProblem.Asymmetric(1, 0, 2.5e-5)),
        )
        assertEquals(
            "the kinship matrix is not usable: the matrix is not positive semidefinite; its smallest eigenvalue " +
                "-0.12826277759278337 is below -2.3673288576526727E-5 (a looser kinshipTolerance accepts an " +
                "indefinite kinship, as TASSEL 5 does)",
            invalid(KinshipProblem.NotPositiveSemidefinite(-0.12826277759278337, -2.3673288576526727E-5)),
        )
    }

    @Test
    fun aliasedFixedEffectsAreReportedAndLeftOut() = runTest {
        val n = 40
        val k = fixtures.markerKinship(n, 120, seed = 17)
        val y = fixtures.response(k, 1.0, seed = 18)
        val c = fixtures.gaussians(n, seed = 19)
        val full = model(y, fixtures.design(n, c), fixtures.kinship(k))
        val twice = model(y, fixtures.design(n, c, DoubleArray(n) { 2.0 * c[it] }), fixtures.kinship(k))
        assertContentEquals(intArrayOf(2), twice.aliasedColumns)
        assertEquals(2, twice.rank)
        assertTrue(twice.fixedEffects[2].isNaN())
        assertClose(full.delta, twice.delta, 1e-12)
        assertClose(full.geneticVariance, twice.geneticVariance, 1e-12)
        assertClose(full.fixedEffects[1], twice.fixedEffects[1], 1e-10)
    }

    @Test
    fun theFitDoesNotDependOnObservationOrder() = runTest {
        val n = 35
        val k = fixtures.markerKinship(n, 150, seed = 20)
        val y = fixtures.response(k, 1.2, seed = 21)
        val c = fixtures.gaussians(n, seed = 22)
        val forward = model(y, fixtures.design(n, c), fixtures.kinship(k))
        val order = (0 until n).reversed().toList()
        val backward = model(
            DoubleArray(n) { y[order[it]] },
            fixtures.design(n, DoubleArray(n) { c[order[it]] }),
            fixtures.kinship(k),
            order.map { "T$it" },
        )
        assertClose(forward.delta, backward.delta, 1e-9)
        assertClose(forward.geneticVariance, backward.geneticVariance, 1e-9)
        assertClose(forward.logLikelihood, backward.logLikelihood, 1e-12)
        assertClose(forward.fixedEffects[1], backward.fixedEffects[1], 1e-9)
    }

    @Test
    fun theFixedEffectsAreTheGlsEstimatesAndTheRotationWhitensTheCovariance() = runTest {
        val n = 30
        val values = fixtures.markerKinship(n, 90, seed = 23)
        val k = fixtures.kinship(values)
        val y = fixtures.response(values, 1.0, seed = 24)
        val x = fixtures.design(n, fixtures.gaussians(n, seed = 25))
        val model = model(y, x, k)
        val stored = fixtures.values(k)
        val h = DenseMatrix(n, n)
        for (r in 0 until n) for (c in 0 until n) h[r, c] = stored[r][c] + if (r == c) model.delta else 0.0
        val design = rawDesign(x, y)
        val direct = GeneralizedLeastSquares.fit(design, Whitener.fromCovariance(h))
        val rotated = GeneralizedLeastSquares.fit(design, model.rotation.whitener(model.delta))
        for (j in 0 until 2) {
            assertClose(direct.coefficients[j], model.fixedEffects[j], 1e-9, "beta $j")
            assertClose(direct.coefficients[j], rotated.coefficients[j], 1e-9, "rotated beta $j")
        }
        // sigma_g^2 = r' H^-1 r / (n - q): the whitened residual mean square.
        assertClose(direct.residualVariance, model.geneticVariance, 1e-9)
        assertFailsWith<IllegalArgumentException> { model.rotation.whitener(-1e3) }
    }

    @Test
    fun replicatedTaxaEnterThroughZ() = runTest {
        // Ten taxa, observed 1 to 3 times each: Z K Z' over 20 observations.
        val taxa = 10
        val values = fixtures.markerKinship(taxa, 60, seed = 26)
        val k = fixtures.kinship(values)
        val names = listOf(0, 1, 1, 2, 3, 3, 3, 4, 5, 5, 6, 7, 7, 8, 9, 9, 0, 2, 4, 6).map { "T$it" }
        val incidence = KinshipIncidence.of(k, names)
        assertTrue(incidence.isReplicated)
        assertEquals(20, incidence.observations)
        assertEquals(10, incidence.taxa)
        assertEquals(incidence.taxonOf(16), incidence.taxonOf(0))
        assertEquals(names.distinct(), incidence.kinship.taxa.map { it.name })
        assertClose(incidence.kinship.distance(1, 1).toDouble(), incidence.covariance(1, 2), 0.0)

        val noise = fixtures.gaussians(20, seed = 27)
        val y = DoubleArray(20) { 4.0 + values[names[it].drop(1).toInt()].sum() + noise[it] }
        val model = model(y, fixtures.design(20), k, names)
        assertEquals(10, model.taxa)
        // Same answer as REML evaluated by brute force on the dense Z K Z' + delta I.
        val zkz = Array(20) { r -> DoubleArray(20) { c -> incidence.covariance(r, c) } }
        for (delta in listOf(0.1, model.delta, 7.0)) {
            assertClose(
                denseLogLikelihood(zkz, y, fixtures.design(20), delta),
                model.logLikelihoodAt(delta),
                1e-10,
                "delta $delta",
            )
        }
        assertClose(incidence.observationMeanDiagonal, (0 until 20).sumOf { zkz[it][it] } / 20, 1e-12)
    }

    @Test
    fun withoutReplicatesZIsTheIdentityInObservationOrder() {
        val k = fixtures.kinship(fixtures.markerKinship(5, 20, seed = 28))
        val incidence = KinshipIncidence.of(k, listOf("T3", "T0", "T4"))
        assertFalse(incidence.isReplicated)
        assertEquals(listOf("T3", "T0", "T4"), incidence.kinship.taxa.map { it.name })
        assertEquals(listOf(0, 1, 2), (0 until 3).map { incidence.taxonOf(it) })
        assertClose(incidence.meanDiagonal, incidence.observationMeanDiagonal, 1e-15)
    }

    @Test
    fun aCappedNewtonSearchIsFlaggedNotConverged() = runTest {
        val k = fixtures.markerKinship(60, 200, seed = 1)
        val y = fixtures.response(k, weight = 1.5, seed = 2)
        val x = fixtures.design(60, fixtures.gaussians(60, seed = 3))
        val capped =
            model(y, x, fixtures.kinship(k), options = NullModelOptions(search = RemlSearch(maxIterations = 1)))
        assertEquals(setOf(MixedModelFlag.NotConverged), capped.flags)
        assertFalse(capped.search.converged)
        assertTrue(capped.search.refinements.all { it.iterations == 1 })
    }

    @Test
    fun progressIsReportedThroughEveryStage() = runTest {
        val k = fixtures.markerKinship(20, 60, seed = 29)
        val messages = ArrayList<String?>()
        val fit = NullMixedModel.fit(
            fixtures.response(k, 1.0, seed = 30),
            fixtures.design(20),
            KinshipIncidence.of(fixtures.kinship(k), fixtures.names(20)),
            progress = { messages += it.message },
        )
        assertIs<NullModelFit.Success>(fit)
        assertEquals(
            listOf("Checking kinship matrix", "Decomposing kinship matrix", "Estimating variance components"),
            messages.distinct(),
        )
    }

    internal companion object {
        /** An eigenvector of `S K S` (`S` removes the mean) that is orthogonal to the intercept, largest or smallest. */
        fun projectedEigenvector(k: Array<DoubleArray>, largest: Boolean): DoubleArray {
            val n = k.size
            val rowMeans = DoubleArray(n) { r -> k[r].average() }
            val mean = rowMeans.average()
            val projected = Array(n) { r -> DoubleArray(n) { c -> k[r][c] - rowMeans[r] - rowMeans[c] + mean } }
            val eigen = SymmetricEigenDecomposition.of(projected)
            // The intercept direction has eigenvalue zero; skip it at the bottom of the spectrum.
            val index = if (largest) 0 else (n - 1 downTo 0).first { abs(eigen.eigenvalue(it)) > 1e-8 }
            return eigen.eigenvector(index)
        }

        /** REML by Cholesky of the dense `A + delta I`, the textbook form the R oracle also uses. */
        fun denseLogLikelihood(a: Array<DoubleArray>, y: DoubleArray, x: DenseMatrix, delta: Double): Double {
            val n = y.size
            val h = DenseMatrix(n, n)
            for (r in 0 until n) for (c in 0 until n) h[r, c] = a[r][c] + if (r == c) delta else 0.0
            val design = rawDesign(x, y)
            val gls = GeneralizedLeastSquares.fit(design, Whitener.fromCovariance(h))
            val factor = (Cholesky.of(h) as CholeskyResult.Success).factor.lower()
            var logDetH = 0.0
            for (i in 0 until n) logDetH += 2.0 * ln(factor[i, i])
            val whitened = GeneralizedLeastSquares.whiten(design, Whitener.fromCovariance(h))
            val logDetXhx = logDetGram(whitened.matrix)
            val logDetXx = logDetGram(x)
            val m = n - x.columns
            val s2 = gls.residualSumOfSquares / m
            return -(m * ln(2.0 * PI * s2) + logDetH + logDetXhx - logDetXx + m) / 2.0
        }

        /** A design over [x] and [y] whose first column is the intercept and the rest covariates. */
        fun rawDesign(x: DenseMatrix, y: DoubleArray): DesignMatrix {
            val terms = listOf<ModelTerm>(ModelTerm.Intercept) + (1 until x.columns).map { ModelTerm.Covariate("c$it") }
            val columns = (0 until x.columns).map { DesignColumn(if (it == 0) "(Intercept)" else "c$it", it) }
            return DesignMatrix(ModelSpec("y", terms), IntArray(y.size) { it }, x, y, columns)
        }

        fun logDetGram(x: DenseMatrix): Double {
            val qr = HouseholderQr.of(x, pivot = false)
            return qr.rDiagonal.sumOf { 2.0 * ln(abs(it)) }
        }
    }
}
