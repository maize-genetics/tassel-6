package net.maizegenetics.tassel.association.validation

import kotlinx.coroutines.test.runTest
import net.maizegenetics.tassel.association.AssociationData
import net.maizegenetics.tassel.association.AssociationModel
import net.maizegenetics.tassel.association.AssociationSpec
import net.maizegenetics.tassel.association.AssociationStatus
import net.maizegenetics.tassel.association.AssociationTable
import net.maizegenetics.tassel.association.AssociationTestKind
import net.maizegenetics.tassel.association.ClassOrder
import net.maizegenetics.tassel.association.GlmKernel
import net.maizegenetics.tassel.association.GlmOptions
import net.maizegenetics.tassel.association.MarkerEncoding
import net.maizegenetics.tassel.association.MarkerOptions
import net.maizegenetics.tassel.association.MlmOptions
import net.maizegenetics.tassel.association.SkipReason
import net.maizegenetics.tassel.association.TAXA_WITHIN_MARKER
import net.maizegenetics.tassel.association.VarianceEstimation
import net.maizegenetics.tassel.association.validation.Validation.assertClose
import net.maizegenetics.tassel.association.validation.Validation.assertRecordsAgree
import net.maizegenetics.tassel.association.validation.Validation.data
import net.maizegenetics.tassel.association.validation.Validation.genotypes
import net.maizegenetics.tassel.association.validation.Validation.glm
import net.maizegenetics.tassel.association.validation.Validation.mlm
import net.maizegenetics.tassel.association.validation.Validation.phenotype
import net.maizegenetics.tassel.association.validation.Validation.recordsAt
import net.maizegenetics.tassel.association.validation.Validation.recordsOf
import net.maizegenetics.tassel.association.validation.Validation.reorderTaxa
import net.maizegenetics.tassel.association.validation.Validation.selectRows
import net.maizegenetics.tassel.association.validation.Validation.withMissingCalls
import net.maizegenetics.tassel.association.writeModernStatistics
import net.maizegenetics.tassel.distance.DistanceMatrix
import net.maizegenetics.tassel.distance.centeredIbs
import net.maizegenetics.tassel.genotype.GenotypeTable
import net.maizegenetics.tassel.phenotype.AttributeType
import net.maizegenetics.tassel.phenotype.FactorAttribute
import net.maizegenetics.tassel.phenotype.NumericAttribute
import net.maizegenetics.tassel.phenotype.PhenotypeTable
import net.maizegenetics.tassel.simulate.PhenotypeSimulation
import net.maizegenetics.tassel.simulate.simulateGenotypes
import net.maizegenetics.tassel.simulate.simulatePhenotypes
import net.maizegenetics.tassel.stats.StudentTDistribution
import net.maizegenetics.tassel.stats.fTestLog10PValue
import net.maizegenetics.tassel.stats.mixed.MixedModelFixtures
import net.maizegenetics.tassel.stats.mixed.MixedModelFlag
import net.maizegenetics.tassel.stats.mixed.NullMixedModelTest
import net.maizegenetics.tassel.stats.mixed.NullModelOptions
import kotlin.math.abs
import kotlin.math.log10
import kotlin.math.sqrt
import kotlin.random.Random
import kotlin.test.Test
import kotlin.test.assertContains
import kotlin.test.assertEquals
import kotlin.test.assertTrue

/**
 * The edge cases of the association brief (tassel-6#204, `ASSOCIATION_PLAN.md` section 8), one named test each, run
 * end to end through GLM (both kernels) and MLM. Each test checks the behavior against something computed another way:
 * the same data cleaned by hand, a fit of the taxon means, a one-way ANOVA or regression by hand, or an invariance.
 *
 * `docs/association-validation.md` maps every case to its tests here and in the kernel suites.
 */
class EdgeCaseValidationTest {
    /** A simulated panel: two subpopulations, two traits with known effects, a covariate, and its own kinship. */
    private class Panel(val genotypes: GenotypeTable, val phenotype: PhenotypeTable, val kinship: DistanceMatrix) {
        val taxa: List<String> get() = genotypes.taxa.names
    }

    private suspend fun panel(taxa: Int = 40, sites: Int = 12, seed: Long = 1, missingRate: Double = 0.0): Panel {
        val genotypes =
            simulateGenotypes(taxa, sites, missingRate = missingRate, seed = seed, subpopulations = 2, fst = 0.1)
        val traits = simulatePhenotypes(
            genotypes,
            PhenotypeSimulation(traits = 2, heritability = 0.6, causalMarkers = 3),
            seed,
        ).phenotype
        val random = Random(seed)
        // Quarter steps are exact in Float, so sums of covariates below are exact too.
        val c = NumericAttribute("c", AttributeType.covariate, FloatArray(taxa) { random.nextInt(-20, 20) / 4f })
        return Panel(genotypes, PhenotypeTable(traits.attributes + c), centeredIbs(genotypes))
    }

    private val kernels = GlmKernel.entries

    private suspend fun glmBoth(
        data: AssociationData,
        options: GlmOptions = GlmOptions(),
    ): Map<GlmKernel, AssociationTable> = kernels.associateWith { glm(data, options, it) }

    // --- taxa ----------------------------------------------------------------------------------------------------

    @Test
    fun unsortedAndPartlyOverlappingTaxaGiveTheResultsOfTheirIntersection() = runTest {
        val panel = panel(taxa = 50, sites = 16, seed = 11, missingRate = 0.04)
        val names = panel.taxa
        val random = Random(5)
        // Genotypes for taxa 0..44 and phenotypes for taxa 5..49, each in its own shuffled order; the kinship holds all
        // 50 in a third order. The analysis is the 40 taxa 5..44.
        val genotyped = (0 until 45).shuffled(random)
        val phenotyped = (5 until 50).shuffled(random)
        val kinship = panel.kinship.subset(names.shuffled(random)).matrix
        val common = (5 until 45).toList()
        val clean = data(reorderTaxa(panel.genotypes, common), selectRows(panel.phenotype, common))
        val messy = data(reorderTaxa(panel.genotypes, genotyped), selectRows(panel.phenotype, phenotyped))
        assertEquals(40, messy.numberOfObservations, "the join keeps phenotype rows of genotyped taxa")
        val cleanKinship = panel.kinship.subset(common.map { names[it] }).matrix

        for (kernel in kernels) {
            assertRecordsAgree(
                glm(clean, kernel = kernel).records.toList(),
                glm(messy, kernel = kernel).records.toList(),
                "glm $kernel",
            )
        }
        for (encoding in listOf(MarkerEncoding.genotype, MarkerEncoding.additive)) {
            val options = MlmOptions(marker = MarkerOptions(encoding = encoding, classOrder = ClassOrder.Mlm))
            val expected = mlm(clean, cleanKinship, options)
            val actual = mlm(messy, kinship, options)
            assertTrue(expected.records.all { it.observations <= 40 && it.model == AssociationModel.Mlm })
            assertRecordsAgree(expected.records.toList(), actual.records.toList(), "mlm $encoding", relative = 1e-6)
        }
    }

    // --- replicates -------------------------------------------------------------------------------------------------

    @Test
    fun balancedReplicatesTestTheMarkerAgainstTaxaWithinMarkerLikeTheTaxonMeans() = runTest {
        // Each of 30 taxa observed three times as mean - d, mean, mean + d (exact in Float), so the taxon means are the
        // unreplicated values. With balanced replicates every sum of squares is three times that of the means, so
        // the marker tested against taxa within marker is the means' F test, with the same df (decision Q1).
        val taxa = 30
        val genotypes = simulateGenotypes(taxa, 10, missingRate = 0.05, seed = 3)
        val random = Random(3)
        val means = FloatArray(taxa) { random.nextInt(-40, 40) / 4f + 2f * (genotypes.genotype(it, 0).toInt() and 1) }
        val covariate = FloatArray(taxa) { random.nextInt(0, 12).toFloat() }
        val spread = FloatArray(taxa) { random.nextInt(1, 8) / 4f }
        val names = genotypes.taxa.names
        val unreplicated = data(
            genotypes,
            phenotype(
                names,
                NumericAttribute("y", AttributeType.data, means),
                NumericAttribute("c", AttributeType.covariate, covariate),
            ),
        )
        val rows = (0 until 3 * taxa).map { it % taxa }
        val replicated = data(
            genotypes,
            phenotype(
                rows.map { names[it] },
                NumericAttribute(
                    "y",
                    AttributeType.data,
                    FloatArray(rows.size) {
                        means[rows[it]] +
                            (it / taxa - 1) * spread[rows[it]]
                    },
                ),
                NumericAttribute("c", AttributeType.covariate, FloatArray(rows.size) { covariate[rows[it]] }),
            ),
        )
        for ((kernel, table) in glmBoth(replicated)) {
            val expected = glm(unreplicated, kernel = kernel).records.filter { it.test == AssociationTestKind.Genotype }
                .toList()
            val actual = table.records.filter { it.test == AssociationTestKind.Genotype }.toList()
            assertEquals(expected.size, actual.size)
            for ((e, a) in expected.zip(actual)) {
                val where = "$kernel ${e.marker}"
                assertEquals(e.status, a.status, where)
                assertEquals(3 * e.observations, a.observations, "$where: observations")
                assertEquals(e.observations, a.taxa, "$where: taxa")
                if (e.status != AssociationStatus.Ok) continue
                assertEquals(TAXA_WITHIN_MARKER, a.message, where)
                assertEquals(e.numeratorDf, a.numeratorDf, "$where: marker df")
                assertEquals(e.denominatorDf, a.denominatorDf, "$where: taxa within marker df")
                assertClose(e.statistic, a.statistic, 1e-9, "$where: F")
                Validation.assertLog10Close(e.log10P, a.log10P, 1e-9, "$where: log10 p")
            }
        }

        // MLM puts the replicates through Z: every observation counts, the taxa are counted once, and the result does
        // not depend on the order of the replicate rows.
        val kinship = centeredIbs(genotypes)
        val table = mlm(replicated, kinship)
        val tested = table.records.filter { it.status == AssociationStatus.Ok }.toList()
        assertTrue(tested.isNotEmpty())
        for (r in tested) {
            assertEquals(r.observations, 3 * r.taxa, "${r.marker}: three observations per taxon")
            assertTrue(r.taxa in 1..taxa)
        }
        val shuffled = (0 until 3 * taxa).shuffled(Random(9))
        val reordered = data(genotypes, selectRows(replicated.data.phenotype, shuffled))
        assertRecordsAgree(
            table.records.toList(),
            mlm(reordered, kinship).records.toList(),
            "mlm replicate order",
            1e-6,
        )
    }

    // --- missing data ---------------------------------------------------------------------------------------------

    @Test
    fun aMissingPhenotypeIsTheSameAsADeletedObservation() = runTest {
        val panel = panel(seed = 21, missingRate = 0.03)
        val missing = setOf(3, 17, 29)
        val trait1 = panel.phenotype.attribute("trait1") as NumericAttribute
        val masked = NumericAttribute(
            "trait1",
            AttributeType.data,
            FloatArray(trait1.size) { if (it in missing) Float.NaN else trait1.value(it).toFloat() },
        )
        val withMissing = PhenotypeTable(panel.phenotype.attributes.map { if (it.name == "trait1") masked else it })
        val spec = AssociationSpec(traits = listOf("trait1"))
        val kept = panel.taxa.indices.filter { it !in missing }
        val withNaN = data(panel.genotypes, withMissing, spec)
        val deleted = data(panel.genotypes, selectRows(panel.phenotype, kept), spec)
        assertEquals(mapOf("trait" to 3), withNaN.excludedObservations[0])
        for (kernel in kernels) {
            assertRecordsAgree(
                glm(deleted, kernel = kernel).records.toList(),
                glm(withNaN, kernel = kernel).records.toList(),
                "glm $kernel",
            )
        }
        assertRecordsAgree(
            mlm(deleted, panel.kinship).records.toList(),
            mlm(withNaN, panel.kinship).records.toList(),
            "mlm",
            relative = 1e-6,
        )

        // The other trait keeps every observation and its results do not change.
        val both = data(panel.genotypes, withMissing)
        val complete = data(panel.genotypes, panel.phenotype)
        assertRecordsAgree(
            glm(complete).recordsOf("trait2"),
            glm(both).recordsOf("trait2"),
            "glm trait2",
            relative = 0.0,
        )
        assertRecordsAgree(
            mlm(complete, panel.kinship).recordsOf("trait2"),
            mlm(both, panel.kinship).recordsOf("trait2"),
            "mlm trait2",
            relative = 0.0,
        )
    }

    @Test
    fun aMissingCovariateDropsTheObservationForEveryTrait() = runTest {
        val panel = panel(seed = 22)
        val c = panel.phenotype.attribute("c") as NumericAttribute
        val missing = setOf(0, 13)
        val masked = NumericAttribute(
            "c",
            AttributeType.covariate,
            FloatArray(c.size) { if (it in missing) Float.NaN else c.value(it).toFloat() },
        )
        val withNaN = data(
            panel.genotypes,
            PhenotypeTable(panel.phenotype.attributes.map { if (it.name == "c") masked else it }),
        )
        val deleted = data(panel.genotypes, selectRows(panel.phenotype, panel.taxa.indices.filter { it !in missing }))
        assertEquals(listOf(mapOf("covariate" to 2), mapOf("covariate" to 2)), withNaN.excludedObservations)
        for (kernel in kernels) {
            assertRecordsAgree(
                glm(deleted, kernel = kernel).records.toList(),
                glm(withNaN, kernel = kernel).records.toList(),
                "glm $kernel",
            )
        }
        assertRecordsAgree(
            mlm(deleted, panel.kinship).records.toList(),
            mlm(withNaN, panel.kinship).records.toList(),
            "mlm",
            relative = 1e-6,
        )
    }

    @Test
    fun aMissingGenotypeDropsTheObservationFromThatMarkerOnly() = runTest {
        val panel = panel(seed = 23)
        val site = 4
        val rows = setOf(2, 9, 10, 31)
        val holed = withMissingCalls(panel.genotypes, site, rows)
        val complete = data(panel.genotypes, panel.phenotype)
        val withHoles = data(holed, panel.phenotype)
        // GLM: the marker is fitted on its kept rows, exactly as if they were the only observations.
        val keptRows = panel.taxa.indices.filter { it !in rows }
        val kept = data(panel.genotypes, selectRows(panel.phenotype, keptRows))
        for (kernel in kernels) {
            val full = glm(complete, kernel = kernel)
            val holes = glm(withHoles, kernel = kernel)
            assertRecordsAgree(
                glm(kept, kernel = kernel).recordsAt(site),
                holes.recordsAt(site),
                "glm $kernel at m$site",
            )
            assertTrue(holes.recordsAt(site).all { it.observations == 36 })
            for (marker in 0 until panel.genotypes.numberOfSites) {
                if (marker == site) continue
                assertRecordsAgree(full.recordsAt(marker), holes.recordsAt(marker), "glm $kernel m$marker", 0.0)
            }
        }
        // MLM (P3D and EachMarker): the null model does not see genotypes, so no other marker changes at all; the
        // marker itself is tested on its 36 kept observations (MlmTest checks that fit against a dense GLS by hand).
        for (method in listOf(MlmOptions(), MlmOptions(varianceEstimation = VarianceEstimation.EachMarker))) {
            val full = mlm(complete, panel.kinship, method)
            val holes = mlm(withHoles, panel.kinship, method)
            assertTrue(holes.recordsAt(site).all { it.observations == 36 && it.status == AssociationStatus.Ok })
            for (marker in 0 until panel.genotypes.numberOfSites) {
                if (marker == site) continue
                assertRecordsAgree(
                    full.recordsAt(marker),
                    holes.recordsAt(marker),
                    "mlm ${method.varianceEstimation} m$marker",
                    0.0,
                )
            }
        }
    }

    // --- alleles and sites ----------------------------------------------------------------------------------------

    private val eight = (0 until 8).map { "T$it" }
    private val eightTrait =
        NumericAttribute("y", AttributeType.data, floatArrayOf(1f, 2f, 4f, 3f, 2.5f, 1.5f, 0.5f, 3.25f))

    @Test
    fun monomorphicMarkersAreSkippedWithTheirReason() = runTest {
        val table = genotypes(listOf("AA AA CC CC AC AC AA CC", "AA AA AA AA AA AA AA AA"), eight)
        val data = data(table, phenotype(eight, eightTrait))
        for ((kernel, result) in glmBoth(data)) {
            // TASSEL 5 reports a monomorphic marker with no marker df; it is a Skipped(Monomorphic) record here.
            val records = result.recordsAt(1)
            assertTrue(records.isNotEmpty(), "$kernel")
            assertTrue(
                records.all {
                    it.status == AssociationStatus.Skipped && it.skipReason == SkipReason.Monomorphic
                },
            )
            assertTrue(records.all { it.p.isNaN() && it.log10P.isNaN() })
        }
        for (encoding in listOf(MarkerEncoding.additive, MarkerEncoding.additiveDominance)) {
            val result = glm(data, GlmOptions(marker = MarkerOptions(encoding = encoding)))
            assertEquals(listOf(SkipReason.Monomorphic), result.recordsAt(1).map { it.skipReason }, "glm $encoding")
        }
        val mlm = mlm(data, MixedModelFixtures.ar1Kinship(8, 0.5))
        assertEquals(listOf(SkipReason.Monomorphic), mlm.recordsAt(1).map { it.skipReason })
        assertEquals(AssociationStatus.Skipped, mlm.recordsAt(1).single().status)
    }

    @Test
    fun alleleFrequenciesAndMonomorphismAreJudgedOnEachTraitsOwnObservations() = runTest {
        // The only C allele is carried by T7, which has y1 but not y2: polymorphic for y1, monomorphic for y2.
        val table = genotypes(listOf("AA AA CC CC AC AC AA CC", "AA AA AA AA AA AA AA AC"), eight)
        val y2 = NumericAttribute("y2", AttributeType.data, FloatArray(8) { if (it == 7) Float.NaN else it * 0.5f })
        val y1 = NumericAttribute("y1", AttributeType.data, FloatArray(8) { eightTrait.value(it).toFloat() })
        val data = data(table, phenotype(eight, y1, y2))
        val additive = MarkerOptions(encoding = MarkerEncoding.additive)
        for (kernel in kernels) {
            val result = glm(data, GlmOptions(marker = additive), kernel)
            val tested = result.recordsAt(1).single { it.trait == "y1" }
            assertEquals(AssociationStatus.Ok, tested.status)
            assertEquals(1, tested.minorAlleleCount)
            assertEquals("C", tested.effectAllele)
            assertClose(1.0 / 16, tested.alleleFrequency, 1e-15, "y1 frequency")
            assertEquals(SkipReason.Monomorphic, result.recordsAt(1).single { it.trait == "y2" }.skipReason)
        }
        val mlm = mlm(data, MixedModelFixtures.ar1Kinship(8, 0.5))
        assertEquals(AssociationStatus.Ok, mlm.recordsAt(1).first { it.trait == "y1" }.status)
        assertEquals(SkipReason.Monomorphic, mlm.recordsAt(1).single { it.trait == "y2" }.skipReason)
    }

    @Test
    fun aRareAlleleIsTestedAndFilteredByCountOrFrequency() = runTest {
        // One heterozygous carrier among 40: a 1-df test whose slope is the carrier's deviation from the rest.
        val taxa = (0 until 40).map { "T$it" }
        val random = Random(31)
        val values = FloatArray(40) { random.nextInt(-40, 40) / 8f }
        val sites = listOf(
            (0 until 40).joinToString(" ") { if (it == 17) "AC" else "AA" },
            (0 until 40).joinToString(" ") { listOf("AA", "AC", "CC")[random.nextInt(3)] },
        )
        val data = data(genotypes(sites, taxa), phenotype(taxa, NumericAttribute("y", AttributeType.data, values)))
        val others = values.indices.filter { it != 17 }.map { values[it].toDouble() }
        val slope = values[17] - others.average()
        val residual = others.sumOf { (it - others.average()) * (it - others.average()) }
        val standardError = sqrt(residual / 38 * (1.0 + 1.0 / 39))
        for (kernel in kernels) {
            val rare = glm(
                data,
                GlmOptions(marker = MarkerOptions(encoding = MarkerEncoding.additive)),
                kernel,
            ).recordsAt(0).single()
            assertEquals(AssociationStatus.Ok, rare.status)
            assertEquals(1, rare.minorAlleleCount)
            assertEquals(1, rare.minorObs)
            assertClose(slope, rare.effect, 1e-10, "$kernel slope")
            assertClose(standardError, rare.standardError, 1e-10, "$kernel SE")
            val genotype = glm(data, kernel = kernel).recordsAt(0).first()
            assertEquals(1.0, genotype.numeratorDf, "two classes")
            assertEquals(1, genotype.minorObs)
        }
        val kinship = MixedModelFixtures.ar1Kinship(40, 0.3).renamed(taxa)
        val filters = listOf(
            MarkerOptions(minMac = 2) to SkipReason.MinorAlleleCount,
            MarkerOptions(minMaf = 0.05) to SkipReason.MinorAlleleFrequency,
            MarkerOptions(minClassSize = 2) to SkipReason.ClassSize,
        )
        for ((marker, reason) in filters) {
            for (kernel in kernels) {
                val result = glm(data, GlmOptions(marker = marker), kernel)
                assertEquals(reason, result.recordsAt(0).first().skipReason, "glm $kernel $reason")
                assertEquals(AssociationStatus.Ok, result.recordsAt(1).first().status, "glm $kernel $reason")
            }
            val mlm = mlm(data, kinship, MlmOptions(marker = marker.copy(classOrder = ClassOrder.Mlm)))
            assertEquals(reason, mlm.recordsAt(0).first().skipReason, "mlm $reason")
            assertEquals(AssociationStatus.Ok, mlm.recordsAt(1).first().status, "mlm $reason")
        }
    }

    @Test
    fun aMultiallelicSiteGetsTheOmnibusTestAndNoAlleleCountTest() = runTest {
        // Four classes (AA, CC, GG, AG): the omnibus test is the one-way ANOVA of the classes.
        val calls = "AA AA CC CC GG GG AG AG AA CC GG AG".split(" ")
        val taxa = calls.indices.map { "T$it" }
        val y = floatArrayOf(1f, 1.5f, 4f, 3.5f, 6f, 7f, 2f, 3f, 0.5f, 4.5f, 6.5f, 2.25f)
        val data =
            data(
                genotypes(listOf(calls.joinToString(" ")), taxa),
                phenotype(taxa, NumericAttribute("y", AttributeType.data, y)),
            )
        val groups = calls.indices.groupBy { calls[it] }.values.map { rows -> rows.map { y[it].toDouble() } }
        val grand = y.map { it.toDouble() }.average()
        val between = groups.sumOf { g -> g.size * (g.average() - grand) * (g.average() - grand) }
        val within = groups.sumOf { g -> g.sumOf { (it - g.average()) * (it - g.average()) } }
        val f = between / 3 / (within / 8)
        for (kernel in kernels) {
            val record = glm(data, kernel = kernel).recordsAt(0).first()
            assertEquals(AssociationTestKind.Genotype, record.test)
            assertEquals(3.0, record.numeratorDf)
            assertEquals(8.0, record.denominatorDf)
            assertClose(f, record.statistic, 1e-10, "$kernel F")
            assertClose(fTestLog10PValue(f, 3.0, 8.0), record.log10P, 1e-10, "$kernel log10 p")
            val additive = glm(data, GlmOptions(marker = MarkerOptions(encoding = MarkerEncoding.additive)), kernel)
            assertEquals(SkipReason.Multiallelic, additive.recordsAt(0).single().skipReason)
        }
        val kinship = MixedModelFixtures.ar1Kinship(12, 0.4).renamed(taxa)
        val mlm = mlm(data, kinship).recordsAt(0).first()
        assertEquals(AssociationStatus.Ok, mlm.status)
        assertEquals(3.0, mlm.numeratorDf)
        val mlmAdditive =
            mlm(
                data,
                kinship,
                MlmOptions(marker = MarkerOptions(encoding = MarkerEncoding.additive, classOrder = ClassOrder.Mlm)),
            )
        assertEquals(SkipReason.Multiallelic, mlmAdditive.recordsAt(0).single().skipReason)
    }

    @Test
    fun aHeterozygoteIsOneClassWhateverItsPhaseAndOneAlleleCopy() = runTest {
        val unphased = "AA AC CC AC AA CC AC AA CC AC".split(" ")
        val phased = unphased.mapIndexed { i, call -> if (call == "AC" && i % 2 == 1) "CA" else call }
        val taxa = unphased.indices.map { "T$it" }
        val y = floatArrayOf(1f, 2.5f, 4.25f, 2f, 0.75f, 3.5f, 3f, 1.25f, 4f, 2.75f)
        val pheno = phenotype(taxa, NumericAttribute("y", AttributeType.data, y))
        val one = data(genotypes(listOf(unphased.joinToString(" ")), taxa), pheno)
        val two = data(genotypes(listOf(phased.joinToString(" ")), taxa), pheno)
        // The additive test regresses y on copies of the effect allele, the heterozygote counting one.
        val minor = "C"
        val x = unphased.map { call -> call.count { it.toString() == minor }.toDouble() }
        val xm = x.average()
        val ym = y.map { it.toDouble() }.average()
        val slope = x.indices.sumOf { (x[it] - xm) * (y[it] - ym) } / x.sumOf { (it - xm) * (it - xm) }
        for (kernel in kernels) {
            for (encoding in MarkerEncoding.entries.filter { it != MarkerEncoding.dosage }) {
                val options = GlmOptions(marker = MarkerOptions(encoding = encoding))
                assertRecordsAgree(
                    glm(one, options, kernel).records.toList(),
                    glm(two, options, kernel).records.toList(),
                    "glm $kernel $encoding",
                    0.0,
                )
            }
            val effects = glm(one, kernel = kernel).effects.toList()
            assertEquals(
                listOf("A", "C", "M"),
                effects.map {
                    it.allele
                },
                "GLM's last class, the heterozygote, is the reference",
            )
            assertEquals(0.0, effects.last().estimate)
            val additive = glm(
                one,
                GlmOptions(marker = MarkerOptions(encoding = MarkerEncoding.additive)),
                kernel,
            ).records.single()
            assertEquals(minor, additive.effectAllele)
            assertClose(slope, additive.effect, 1e-10, "$kernel slope")
        }
        val kinship = MixedModelFixtures.ar1Kinship(10, 0.4).renamed(taxa)
        for (encoding in listOf(MarkerEncoding.genotype, MarkerEncoding.additive)) {
            val options = MlmOptions(marker = MarkerOptions(encoding = encoding, classOrder = ClassOrder.Mlm))
            assertRecordsAgree(
                mlm(one, kinship, options).records.toList(),
                mlm(two, kinship, options).records.toList(),
                "mlm $encoding",
                0.0,
            )
        }
    }

    // --- designs ---------------------------------------------------------------------------------------------------

    @Test
    fun aCollinearCovariateIsAliasedAndLeavesEveryTestUnchanged() = runTest {
        val panel = panel(seed = 41)
        val c = panel.phenotype.attribute("c") as NumericAttribute
        val random = Random(41)
        val d = FloatArray(c.size) { random.nextInt(-8, 8) / 4f }
        // c + d is exact in Float, so the third covariate is exactly the sum of the first two.
        val sum = FloatArray(c.size) { (c.value(it) + d[it]).toFloat() }
        val two = PhenotypeTable(panel.phenotype.attributes + NumericAttribute("d", AttributeType.covariate, d))
        val three = PhenotypeTable(two.attributes + NumericAttribute("cd", AttributeType.covariate, sum))
        val base = data(panel.genotypes, two)
        val aliased = data(panel.genotypes, three)
        assertEquals(listOf("c", "d", "cd"), aliased.covariates)
        for (kernel in kernels) {
            assertRecordsAgree(
                glm(base, kernel = kernel).records.toList(),
                glm(aliased, kernel = kernel).records.toList(),
                "glm $kernel",
                relative = 1e-8,
            )
        }
        assertRecordsAgree(
            mlm(base, panel.kinship).records.toList(),
            mlm(aliased, panel.kinship).records.toList(),
            "mlm",
            relative = 1e-6,
        )
    }

    @Test
    fun aRankDeficientMarkerCountsOnlyItsEstimableColumns() = runTest {
        // Factor f: level a is T0..T5, level b is T6..T9. m0's heterozygotes are exactly level b, so its heterozygote
        // contrast is the factor: one estimable df, AA against CC within level a. m1's classes are the factor itself.
        val taxa = (0 until 10).map { "T$it" }
        val sites = listOf("AA AA AA CC CC CC AC AC AC AC", "AA AA AA AA AA AA CC CC CC CC")
        val y = floatArrayOf(1f, 1.5f, 2f, 4f, 4.5f, 3.25f, 7f, 6f, 6.5f, 7.75f)
        val f = FactorAttribute("f", IntArray(10) { if (it < 6) 0 else 1 }, listOf("a", "b"))
        val data = data(genotypes(sites, taxa), phenotype(taxa, NumericAttribute("y", AttributeType.data, y), f))
        // Cell means AA|a, CC|a, AC|b: the 1-df test is AA against CC, over the within-cell error on 7 df.
        val cells = listOf(0..2, 3..5, 6..9).map { r -> r.map { y[it].toDouble() } }
        val within = cells.sumOf { g -> g.sumOf { (it - g.average()) * (it - g.average()) } }
        val contrast = (cells[0].average() - cells[1].average()).let { it * it * 3 * 3 / 6 }
        val f1 = contrast / (within / 7)
        for (kernel in kernels) {
            val partial = glm(data, kernel = kernel).recordsAt(0).first()
            assertEquals(1.0, partial.numeratorDf, "$kernel: one estimable df")
            assertEquals(7.0, partial.denominatorDf)
            assertClose(f1, partial.statistic, 1e-10, "$kernel F")
            val none = glm(data, kernel = kernel).recordsAt(1).first()
            assertEquals(0.0, none.numeratorDf, "$kernel: nothing estimable")
            assertTrue(none.statistic.isNaN() && none.p.isNaN() && none.log10P.isNaN())
        }
        val kinship = MixedModelFixtures.ar1Kinship(10, 0.3).renamed(taxa)
        val mlm = mlm(data, kinship)
        val partial = mlm.recordsAt(0).first()
        assertEquals(AssociationStatus.Ok, partial.status)
        assertEquals(1.0, partial.numeratorDf)
        assertEquals(SkipReason.NotEstimable, mlm.recordsAt(1).single().skipReason)
    }

    @Test
    fun aResponseTheFixedEffectsFitExactlyFailsTheMixedModelWithItsReason() = runTest {
        // A constant trait, and a trait that is exactly 2 + 3c: no residual variance is left after the fixed effects.
        val panel = panel(seed = 51)
        val c = panel.phenotype.attribute("c") as NumericAttribute
        val pheno = phenotype(
            panel.taxa,
            NumericAttribute("constant", AttributeType.data, FloatArray(c.size) { 5f }),
            NumericAttribute("exact", AttributeType.data, FloatArray(c.size) { (2.0 + 3.0 * c.value(it)).toFloat() }),
            c,
        )
        val mlm = mlm(data(panel.genotypes, pheno), panel.kinship)
        assertEquals(2L * panel.genotypes.numberOfSites, mlm.summary.failed)
        for (r in mlm.records) {
            assertEquals(AssociationStatus.Failed, r.status, r.marker)
            assertContains(r.message, "fit the response exactly")
            assertTrue(r.statistic.isNaN() && r.p.isNaN())
        }
    }

    @Test
    fun noResidualDegreesOfFreedomLeavesNothingToTest() = runTest {
        // Three taxa: a three-class marker uses every df, a two-class marker leaves one.
        val taxa = listOf("T0", "T1", "T2")
        val data = data(
            genotypes(listOf("AA CC AC", "AA CC CC"), taxa),
            phenotype(taxa, NumericAttribute("y", AttributeType.data, floatArrayOf(1f, 2f, 4f))),
        )
        for (kernel in kernels) {
            val result = glm(data, kernel = kernel)
            val saturated = result.recordsAt(0).first()
            assertEquals(0.0, saturated.denominatorDf, kernel.name)
            assertTrue(saturated.statistic.isNaN() && saturated.p.isNaN() && saturated.log10P.isNaN(), kernel.name)
            val oneLeft = result.recordsAt(1).first()
            assertEquals(1.0, oneLeft.denominatorDf)
            assertTrue(oneLeft.p in 0.0..1.0)
        }
        val kinship = MixedModelFixtures.ar1Kinship(3, 0.3).renamed(taxa)
        val mlm = mlm(data, kinship)
        assertEquals(SkipReason.NotEstimable, mlm.recordsAt(0).single().skipReason)
        assertEquals(AssociationStatus.Ok, mlm.recordsAt(1).first().status)
        // With as many fixed effects as observations the null model itself has no residual df: a failed fit.
        val two = listOf("T0", "T1")
        val saturatedNull = data(
            genotypes(listOf("AA CC"), two),
            phenotype(
                two,
                NumericAttribute("y", AttributeType.data, floatArrayOf(1f, 2f)),
                NumericAttribute("c", AttributeType.covariate, floatArrayOf(0f, 1f)),
            ),
        )
        val failed = mlm(saturatedNull, MixedModelFixtures.ar1Kinship(2, 0.3).renamed(two)).records.single()
        assertEquals(AssociationStatus.Failed, failed.status)
        assertContains(failed.message, "no residual degrees of freedom")
    }

    // --- kinship ------------------------------------------------------------------------------------------------------

    @Test
    fun aSingularKinshipFitsAndAnIndefiniteOneFailsEveryRecordWithoutFallingBackToGlm() = runTest {
        val panel = panel(taxa = 30, sites = 10, seed = 61)
        val data = data(panel.genotypes, panel.phenotype)
        // Singular: the kinship of 4 markers has rank at most 4 for 30 taxa. It is positive semidefinite, so it fits.
        val singular = centeredIbs(simulateGenotypes(30, 4, seed = 62)).renamed(panel.taxa)
        val fitted = mlm(data, singular)
        assertEquals(0L, fitted.summary.failed)
        assertTrue(fitted.records.any { it.status == AssociationStatus.Ok })
        assertTrue(fitted.records.all { it.model == AssociationModel.Mlm })

        // Indefinite: a large off-diagonal makes K indefinite. Every record fails and says why; none is a GLM fit.
        val values = MixedModelFixtures.values(panel.kinship)
        values[1][0] = 5.0
        values[0][1] = 5.0
        val indefinite = MixedModelFixtures.kinship(values, panel.taxa)
        val failed = mlm(data, indefinite)
        assertEquals(failed.size.toLong(), failed.summary.failed)
        for (r in failed.records) {
            assertEquals(AssociationStatus.Failed, r.status)
            assertEquals(AssociationModel.Mlm, r.model)
            assertContains(r.message, "kinship")
            assertTrue(r.statistic.isNaN() && r.p.isNaN() && r.geneticVariance.isNaN())
        }
        // Accepting the indefinite kinship is an explicit opt-in, and every record then says so.
        val accepted = mlm(data, indefinite, MlmOptions(nullModel = NullModelOptions(kinshipTolerance = 10.0)))
        val ok = accepted.records.filter { it.status == AssociationStatus.Ok }.toList()
        assertTrue(ok.isNotEmpty())
        assertTrue(ok.all { MixedModelFlag.IndefiniteKinship.label in it.flags.split(',') })
    }

    @Test
    fun boundaryVarianceSolutionsAreFlaggedOnEveryRecordOfTheTrait() = runTest {
        // y on the top eigenvector of S K S is all genetic (delta at the lowest grid value, h2 near 1); on the bottom
        // one it is all residual (delta at the highest, h2 near 0). NullMixedModelTest pins the fits; here the flags
        // reach every record of the trait, and the other trait is unaffected.
        val panel = panel(taxa = 30, sites = 30, seed = 71)
        val k = MixedModelFixtures.values(panel.kinship)
        val top = NullMixedModelTest.projectedEigenvector(k, largest = true)
        val bottom = NullMixedModelTest.projectedEigenvector(k, largest = false)
        val pheno = phenotype(
            panel.taxa,
            NumericAttribute("genetic", AttributeType.data, FloatArray(30) { (5.0 + 3.0 * top[it]).toFloat() }),
            NumericAttribute("residual", AttributeType.data, FloatArray(30) { (5.0 + 3.0 * bottom[it]).toFloat() }),
        )
        val result = mlm(data(panel.genotypes, pheno), panel.kinship)
        for ((trait, flag, h2) in listOf(
            Triple("genetic", MixedModelFlag.BoundaryLow, 1.0),
            Triple("residual", MixedModelFlag.BoundaryHigh, 0.0),
        )) {
            val records = result.recordsOf(trait)
            assertEquals((0 until 30).toList(), records.map { it.markerIndex }.distinct())
            for (r in records) {
                assertEquals(flag.label, r.flags, "$trait ${r.marker}")
                assertTrue(abs(r.heritability - h2) < 1e-3, "$trait h2 ${r.heritability}")
            }
            assertEquals(listOf(flag.label), result.mixedModels.single { it.trait == trait }.flags)
        }
    }

    // --- p-values ---------------------------------------------------------------------------------------------------

    @Test
    fun pValuesBelow1e300KeepAFiniteLog10PThatMatchesTheTTest() = runTest {
        // 400 taxa, y = 10 x + small noise with x the copies of C: the additive F is near 1e6 on 398 df, so p is far
        // below 1e-300. A second marker is unlinked noise.
        val random = Random(81)
        val names = (0 until 400).map { "T$it" }
        val copies = IntArray(400) {
            (if (random.nextDouble() < 0.4) 1 else 0) +
                (if (random.nextDouble() < 0.4) 1 else 0)
        }
        val sites = listOf(
            copies.joinToString(" ") { listOf("AA", "AC", "CC")[it] },
            (0 until 400).joinToString(" ") { listOf("GG", "GT", "TT")[random.nextInt(3)] },
        )
        val genotypes = genotypes(sites, names)
        val y = FloatArray(400) { (10.0 * copies[it] + 0.05 * random.nextInt(-10, 10)).toFloat() }
        val data = data(genotypes, phenotype(names, NumericAttribute("y", AttributeType.data, y)))
        val options = GlmOptions(marker = MarkerOptions(encoding = MarkerEncoding.additive))
        for (kernel in kernels) {
            val r = glm(data, options, kernel).recordsAt(0).single()
            assertTrue(r.log10P.isFinite() && r.log10P < -300, "$kernel log10 p ${r.log10P}")
            // p underflows once log10 p is below Double's range; until then it is the same number.
            if (r.log10P < -323.5) assertEquals(0.0, r.p) else assertClose(r.log10P, log10(r.p), 1e-6, "p")
            // An independent route: the two-sided t test of the estimate against its standard error.
            val t = r.effect / r.standardError
            val viaT = log10(2.0) + StudentTDistribution(r.denominatorDf).log10Sf(abs(t))
            assertTrue(abs(viaT - r.log10P) <= 1e-6 * abs(r.log10P), "$kernel: $viaT against ${r.log10P}")
            assertClose(fTestLog10PValue(r.statistic, 1.0, r.denominatorDf), r.log10P, 1e-12, "F route")
        }
        val modern = StringBuilder().also { glm(data, options).writeModernStatistics(it) }.toString()
        val header = modern.lines().first { it.startsWith("trait\t") }.split('\t')
        val row = modern.lines().first { it.startsWith("y\t0\t") }.split('\t')
        assertTrue(row[header.indexOf("log10_p")].toDouble() < -300)

        // MLM: under P3D the marker's effect is in the null model's residual variance, so its Wald F stays moderate;
        // re-estimated with the marker in the model (EachMarker) it reaches the same depth. A background kinship of
        // 200 other markers keeps the random effect from absorbing the marker.
        val background = centeredIbs(simulateGenotypes(400, 200, seed = 82)).renamed(names)
        val mlm = mlm(
            data,
            background,
            MlmOptions(
                marker = MarkerOptions(encoding = MarkerEncoding.additive, classOrder = ClassOrder.Mlm),
                varianceEstimation = VarianceEstimation.EachMarker,
            ),
        )
        val r = mlm.recordsAt(0).single()
        assertTrue(r.log10P.isFinite() && r.log10P < -300, "mlm log10 p ${r.log10P}")
        assertClose(fTestLog10PValue(r.statistic, r.numeratorDf, r.denominatorDf), r.log10P, 1e-12, "mlm F route")
    }

    // --- order -------------------------------------------------------------------------------------------------------

    @Test
    fun resultsComeInOneDeterministicOrderWhateverTheWorkersBlocksOrRowOrder() = runTest {
        val panel = panel(taxa = 36, sites = 23, seed = 91, missingRate = 0.05)
        val data = data(panel.genotypes, panel.phenotype)
        val markers = panel.genotypes.numberOfSites
        fun identities(table: AssociationTable) =
            table.records.map { Triple(it.markerIndex, it.trait, it.test) }.toList()

        val glmReference = glm(data, kernel = GlmKernel.Reference)
        // Marker order, each marker's traits in trait order, the omnibus test first (ADR-0027).
        val expected = (0 until markers).flatMap { m ->
            listOf("trait1", "trait2").flatMap { t ->
                val kinds = glmReference.records.filter {
                    it.markerIndex == m && it.trait == t
                }.map { it.test }.toList()
                assertEquals(AssociationTestKind.Genotype, kinds.first())
                kinds.map { Triple(m, t, it) }
            }
        }
        assertEquals(expected, identities(glmReference))
        val reports = StringBuilder().also { glmReference.writeModernStatistics(it) }.toString()
        for ((workers, block) in listOf(1 to 4096, 3 to 1, 4 to 5, 8 to 23)) {
            val fast = glm(data, GlmOptions(blockSize = block), GlmKernel.Fast, workers)
            assertEquals(expected, identities(fast), "glm workers $workers block $block")
            assertRecordsAgree(glmReference.records.toList(), fast.records.toList(), "glm workers $workers", 1e-9)
            val again = glm(data, GlmOptions(blockSize = block), GlmKernel.Reference)
            assertEquals(reports, StringBuilder().also { again.writeModernStatistics(it) }.toString(), "block $block")
        }
        // MLM sends each trait's markers together, trait by trait (each trait has its own null model), and the
        // records of a marker omnibus first.
        val mlmOne = mlm(data, panel.kinship)
        val mlmIds = identities(mlmOne)
        assertEquals(mlmIds.sortedWith(compareBy({ it.second }, { it.first })), mlmIds)
        assertEquals(markers * 2, mlmIds.count { it.third == AssociationTestKind.Genotype })
        for ((workers, block) in listOf(3 to 1, 4 to 5, 8 to 23)) {
            val other = mlm(data, panel.kinship, MlmOptions(blockSize = block), workers)
            assertEquals(
                mlmOne.records.map {
                    it.toString()
                }.toList(),
                other.records.map { it.toString() }.toList(),
                "mlm workers $workers block $block",
            )
        }
        // Reversing the phenotype rows does not change the order of the results.
        val reversed = data(panel.genotypes, selectRows(panel.phenotype, panel.taxa.indices.reversed().toList()))
        assertEquals(identities(glmReference), identities(glm(reversed, kernel = GlmKernel.Reference)))
        assertEquals(identities(mlmOne), identities(mlm(reversed, panel.kinship)))
        // Reports are trait-major (TASSEL 5's order) whatever the record order.
        val order = glmReference.recordOrder().map { glmReference[it].trait }
        assertEquals(order.sortedBy { if (it == "trait1") 0 else 1 }, order)
    }

    private fun DistanceMatrix.renamed(names: List<String>): DistanceMatrix =
        MixedModelFixtures.kinship(MixedModelFixtures.values(this), names)
}
