package net.maizegenetics.tassel.association.validation

import kotlinx.coroutines.test.runTest
import net.maizegenetics.tassel.association.AssociationStatus
import net.maizegenetics.tassel.association.AssociationTestKind
import net.maizegenetics.tassel.association.ClassOrder
import net.maizegenetics.tassel.association.GlmKernel
import net.maizegenetics.tassel.association.GlmOptions
import net.maizegenetics.tassel.association.MarkerEncoding
import net.maizegenetics.tassel.association.MarkerOptions
import net.maizegenetics.tassel.association.MlmOptions
import net.maizegenetics.tassel.association.SkipReason
import net.maizegenetics.tassel.association.VarianceEstimation
import net.maizegenetics.tassel.association.validation.Validation.data
import net.maizegenetics.tassel.association.validation.Validation.genotypes
import net.maizegenetics.tassel.association.validation.Validation.glm
import net.maizegenetics.tassel.association.validation.Validation.mlm
import net.maizegenetics.tassel.association.validation.Validation.phenotype
import net.maizegenetics.tassel.association.validation.Validation.recordsAt
import net.maizegenetics.tassel.association.validation.Validation.recordsOf
import net.maizegenetics.tassel.association.writeGlmStatistics
import net.maizegenetics.tassel.phenotype.AttributeType
import net.maizegenetics.tassel.phenotype.FactorAttribute
import net.maizegenetics.tassel.phenotype.NumericAttribute
import net.maizegenetics.tassel.stats.mixed.MixedModelFixtures
import kotlin.test.Test
import kotlin.test.assertEquals
import kotlin.test.assertTrue

/**
 * Behavior the validation suite (tassel-6#204) found wrong, written as the tests a fix must make pass. Each is ignored
 * until the issue it names is fixed; the fix removes the `@Ignore`. Each one fails on the code as of tassel-6#204.
 */
class KnownDefectsValidationTest {
    private val eight = (0 until 8).map { "T$it" }

    /**
     * Class means of m0's classes AA, CC, AC are 1, 3, 2.5: the marker's classes fit `exact` with no residual, and the
     * heterozygote is not the homozygotes' midpoint, so the allele count alone does not.
     */
    private val sites = listOf("AA AA CC CC AC AC AA CC", "AA CC AA CC AA CC AA CC")
    private val exact = NumericAttribute("exact", AttributeType.data, floatArrayOf(1f, 1f, 3f, 3f, 2.5f, 2.5f, 1f, 3f))
    private val c = NumericAttribute("c", AttributeType.covariate, floatArrayOf(0f, 1f, 2f, 3f, 4f, 5f, 6f, 7f))

    /**
     * tassel-6#253 (fixed): a trait the fixed effects already fit exactly (here a constant trait and `2 + 3c`) has nothing
     * left for a marker to explain, so no marker gets a p-value: every record is `Failed`, as MLM fails such a trait
     * (`EdgeCaseValidationTest.aResponseTheFixedEffectsFitExactlyFailsTheMixedModelWithItsReason`). Before the fix GLM
     * tested rounding noise and reported, for the constant trait, `F = 0.57, p = 0.60`.
     */
    @Test
    fun glmGivesNoPValueForATraitTheFixedEffectsFitExactly() = runTest {
        val pheno = phenotype(
            eight,
            NumericAttribute("constant", AttributeType.data, FloatArray(8) { 5f }),
            NumericAttribute("linear", AttributeType.data, FloatArray(8) { (2.0 + 3.0 * c.value(it)).toFloat() }),
            c,
        )
        val data = data(genotypes(sites, eight), pheno)
        for (kernel in GlmKernel.entries) {
            for (encoding in listOf(MarkerEncoding.genotype, MarkerEncoding.additive)) {
                val table = glm(data, GlmOptions(marker = MarkerOptions(encoding = encoding)), kernel)
                for (r in table.records) {
                    val where = "$kernel $encoding ${r.trait} ${r.marker} ${r.test}"
                    assertTrue(r.status != AssociationStatus.Ok, "$where: status ${r.status}")
                    assertTrue(r.p.isNaN() && r.log10P.isNaN(), "$where: p ${r.p}, log10 p ${r.log10P}")
                }
            }
        }
    }

    /**
     * tassel-6#253 (fixed): a marker whose classes fit the trait exactly leaves no residual, a perfect fit with
     * `F = Infinity, p = 0`. Before the fix the residual sum of squares came out as rounding noise, so GLM reported a
     * huge finite F whose value depended on rounding (`F = 6.8e31, p = 8.6e-64`) and, where the additive model fit
     * exactly too, a negative `dom_F`.
     */
    @Test
    fun glmReportsAnExactMarkerFitAsAPerfectFit() = runTest {
        val data = data(genotypes(sites, eight), phenotype(eight, exact))
        for (kernel in GlmKernel.entries) {
            val genotype = glm(data, kernel = kernel).recordsAt(0)
            val omnibus = genotype.single { it.test == AssociationTestKind.Genotype }
            assertEquals(Double.POSITIVE_INFINITY, omnibus.statistic, "$kernel F")
            assertEquals(0.0, omnibus.p, "$kernel p")
            assertEquals(Double.NEGATIVE_INFINITY, omnibus.log10P, "$kernel log10 p")
            for (r in genotype) {
                assertTrue(
                    r.statistic.isNaN() || r.statistic >= 0.0,
                    "$kernel ${r.test}: F ${r.statistic}",
                )
            }
            val additive = glm(data, GlmOptions(marker = MarkerOptions(encoding = MarkerEncoding.additive)), kernel)
                .recordsAt(0).single()
            // The additive model does not fit exactly (the heterozygote is not the midpoint), so it is an ordinary test.
            assertTrue(additive.statistic.isFinite() && additive.p > 0.0, "$kernel additive")
        }
    }

    /**
     * tassel-6#254 (fixed): a marker with no estimable column (its classes are the factor's levels) or with no
     * error degree of freedom left is not tested. GLM records it as `Skipped(NotEstimable)`, as MLM does (ADR-0027);
     * before the fix GLM recorded it as `Ok` with `NaN` statistics. TASSEL 5's compatible report keeps its row
     * (marker df 0, or error df 0) either way.
     */
    @Test
    fun glmRecordsAMarkerWithNothingToTestAsNotEstimable() = runTest {
        val taxa = (0 until 10).map { "T$it" }
        val y =
            NumericAttribute("y", AttributeType.data, floatArrayOf(1f, 1.5f, 2f, 4f, 4.5f, 3.25f, 7f, 6f, 6.5f, 7.75f))
        val f = FactorAttribute("f", IntArray(10) { if (it < 6) 0 else 1 }, listOf("a", "b"))
        val aliased = data(genotypes(listOf("AA AA AA AA AA AA CC CC CC CC"), taxa), phenotype(taxa, y, f))
        val three = listOf("T0", "T1", "T2")
        val saturated = data(
            genotypes(listOf("AA CC AC"), three),
            phenotype(three, NumericAttribute("y", AttributeType.data, floatArrayOf(1f, 2f, 4f))),
        )
        for (kernel in GlmKernel.entries) {
            for ((name, data) in listOf("aliased" to aliased, "saturated" to saturated)) {
                val table = glm(data, kernel = kernel)
                val omnibus = table.records.first()
                assertEquals(AssociationStatus.Skipped, omnibus.status, "$kernel $name")
                assertEquals(SkipReason.NotEstimable, omnibus.skipReason, "$kernel $name")
                val report = StringBuilder().also { table.writeGlmStatistics(it) }.toString().trim().lines()
                assertEquals(2, report.size, "$kernel $name: TASSEL 5's report keeps the marker's row")
            }
        }
    }

    /**
     * tassel-6#255 (fixed): under the `additive` and `additive-dominance` encodings a monomorphic marker
     * (all `AA`), or one whose every call is the same heterozygote, has no allele-count contrast. GLM skips it as
     * `Monomorphic`, and so does MLM under every encoding; before the fix MLM under these encodings reported it `Failed`
     * with "the covariance of the 0 observations with a call is not positive definite".
     */
    @Test
    fun mlmSkipsAMonomorphicMarkerUnderEveryEncoding() = runTest {
        val calls = listOf("AA AA CC CC AC AC AA CC", "AA AA AA AA AA AA AA AA", "AC AC AC AC AC AC AC AC")
        val y = NumericAttribute("y", AttributeType.data, floatArrayOf(1f, 2f, 4f, 3f, 2.5f, 1.5f, 0.5f, 3.25f))
        val data = data(genotypes(calls, eight), phenotype(eight, y))
        val kinship = MixedModelFixtures.ar1Kinship(8, 0.5)
        for (encoding in listOf(MarkerEncoding.additive, MarkerEncoding.additiveDominance)) {
            for (method in listOf(VarianceEstimation.P3d, VarianceEstimation.EachMarker)) {
                val options = MlmOptions(
                    marker = MarkerOptions(encoding = encoding, classOrder = ClassOrder.Mlm),
                    varianceEstimation = method,
                )
                val table = mlm(data, kinship, options)
                assertEquals(0L, table.summary.failed, "$encoding $method")
                for (site in 1..2) {
                    val r = table.recordsAt(site).single()
                    assertEquals(AssociationStatus.Skipped, r.status, "$encoding $method m$site: ${r.message}")
                    assertEquals(SkipReason.Monomorphic, r.skipReason, "$encoding $method m$site")
                }
                assertTrue(table.recordsOf("y").first().status == AssociationStatus.Ok)
            }
        }
    }
}
