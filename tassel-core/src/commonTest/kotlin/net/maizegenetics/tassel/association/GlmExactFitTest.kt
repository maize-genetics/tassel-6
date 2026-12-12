package net.maizegenetics.tassel.association

import kotlinx.coroutines.test.runTest
import net.maizegenetics.tassel.dataset.DataSet
import net.maizegenetics.tassel.genotype.InMemoryGenotypeTable
import net.maizegenetics.tassel.genotype.Nucleotide
import net.maizegenetics.tassel.phenotype.AttributeType
import net.maizegenetics.tassel.phenotype.FactorAttribute
import net.maizegenetics.tassel.phenotype.NumericAttribute
import net.maizegenetics.tassel.phenotype.PhenotypeAttribute
import net.maizegenetics.tassel.phenotype.PhenotypeTable
import net.maizegenetics.tassel.position.Chromosome
import net.maizegenetics.tassel.position.Position
import net.maizegenetics.tassel.position.PositionList
import net.maizegenetics.tassel.taxa.TaxaList
import kotlin.test.Test
import kotlin.test.assertEquals
import kotlin.test.assertTrue

/**
 * GLM's zero-residual rule (tassel-6#253, [GLM_ZERO_RESIDUAL]) on hand-made designs whose answers are known exactly: a
 * trait the fixed effects fit exactly has no p-value at any marker, and a marker that fits a trait exactly is a perfect
 * fit, `F = Infinity, p = 0`. Every kernel path is run: the reference, and the fast kernel with each [DroppedRows].
 */
class GlmExactFitTest {
    private fun genotypes(sites: List<String>, taxa: List<String>): InMemoryGenotypeTable {
        val calls = sites.map { site -> site.split(" ").map { Nucleotide.genotype(it) } }
        return InMemoryGenotypeTable.of(
            TaxaList.of(taxa.distinct()),
            PositionList(sites.indices.map { Position(Chromosome.of(1), (it + 1) * 100, "m$it") }),
        ) { taxon, site -> calls[site][taxon] }
    }

    private fun phenotype(taxa: List<String>, vararg attributes: PhenotypeAttribute) =
        PhenotypeTable(listOf(PhenotypeTable.taxa(taxa)) + attributes)

    private fun trait(name: String, values: FloatArray) = NumericAttribute(name, AttributeType.data, values)

    /** Each kernel path's table, by name: the reference, and the fast kernel with each [DroppedRows]. */
    private suspend fun tables(
        data: AssociationData,
        options: GlmOptions,
        stats: GlmFastStats? = null,
    ): Map<String, AssociationTable> {
        suspend fun source() = if (options.marker.encoding == MarkerEncoding.dosage) {
            GenotypeMarkerSource.withDosage(data.data)
        } else {
            GenotypeMarkerSource.of(data.data)
        }
        val reference = glmTable(data, source(), options, kernel = GlmKernel.Reference)
        val tables = linkedMapOf("Reference" to reference)
        for (dropped in DroppedRows.entries) {
            val collector = AssociationCollector(options.maxP, MaxPRule.Glm, data.traits)
            glm(data, source(), options, collector, workers = 1, tuning = GlmFastTuning(dropped), stats = stats)
            tables["Fast $dropped"] = collector.finish(reference.provenance)
        }
        return tables
    }

    private fun AssociationTable.statistics(layout: GlmLayout): List<Map<String, String>> {
        val lines = buildString { writeGlmStatistics(this, layout) }.trim().lines().map { it.split('\t') }
        return lines.drop(1).map { lines[0].zip(it).toMap() }
    }

    /**
     * The base model (mean, factor `f`, covariate `c`) fits `constant`, `linear` (`2 + 3c`), and `byFactor` exactly, so
     * every marker fitted for them has only rounding left: each of its records is `Failed` with [GLM_EXACT_FIT] and no
     * statistic computed from the residual, under every encoding, in every kernel path, with a missing call (`m1`) and
     * for a monomorphic marker (`m2`, fitted under `genotype`). A marker that is not fitted keeps its skip. `y`, in the
     * same run, is tested as usual, so the rule is per trait. TASSEL 5's compatible report keeps the failed rows, with
     * `NaN` where TASSEL 5 prints rounding.
     */
    @Test
    fun aTraitTheFixedEffectsFitExactlyFailsEveryMarkerFittedForIt() = runTest {
        val taxa = (0 until 10).map { "t$it" }
        val c = FloatArray(10) { it.toFloat() }
        val level = IntArray(10) { if (it % 3 == 0) 0 else 1 }
        val genotypes = genotypes(
            listOf(
                "AA AA CC CC AC AC AA CC AC CC",
                "AA CC NN CC AA CC AA CC AA AC",
                "AA AA AA AA AA AA AA AA AA AA",
            ),
            taxa,
        )
        val pheno = phenotype(
            taxa,
            trait("constant", FloatArray(10) { 5f }),
            trait("linear", FloatArray(10) { 2f + 3f * c[it] }),
            trait("byFactor", FloatArray(10) { (if (level[it] == 0) 1.5f else 4.25f) - 0.5f * c[it] }),
            trait("y", floatArrayOf(1f, 2.5f, 4f, 3f, 2.25f, 6f, 1.5f, 3.75f, 5f, 2f)),
            FactorAttribute("f", level, listOf("a", "b")),
            NumericAttribute("c", AttributeType.covariate, c),
        )
        val data = AssociationData.of(DataSet.of(genotypes, pheno))
        val exact = setOf("constant", "linear", "byFactor")
        val stats = GlmFastStats()
        for (encoding in MarkerEncoding.entries) {
            val options = GlmOptions(marker = MarkerOptions(encoding = encoding))
            val layout = if (encoding == MarkerEncoding.dosage) GlmLayout.ReferenceProbability else GlmLayout.Genotype
            for ((kernel, table) in tables(data, options, stats)) {
                val records = table.records.toList()
                for (r in records) {
                    val where = "$encoding $kernel ${r.trait} ${r.marker} ${r.test}"
                    if (r.trait !in exact) {
                        assertTrue(r.status != AssociationStatus.Failed, "$where: ${r.message}")
                        if (r.marker != "m2") assertTrue(r.p in 0.0..1.0, "$where: p ${r.p}")
                        continue
                    }
                    assertTrue(r.p.isNaN() && r.log10P.isNaN() && r.statistic.isNaN(), "$where: F ${r.statistic}")
                    if (r.status == AssociationStatus.Skipped) {
                        // Only a marker that is not fitted keeps its skip: m2 is fitted only under `genotype`.
                        assertTrue(r.marker == "m2" && encoding != MarkerEncoding.genotype, where)
                        continue
                    }
                    assertEquals(AssociationStatus.Failed, r.status, where)
                    assertEquals(GLM_EXACT_FIT, r.message, where)
                    assertEquals(null, r.skipReason, where)
                    assertTrue(r.rSquared.isNaN() && r.markerMeanSquare.isNaN() && r.errorMeanSquare.isNaN(), where)
                }
                val failed = records.filter { it.trait in exact && it.status == AssociationStatus.Failed }
                assertEquals(failed.size.toLong(), table.summary.failed, "$encoding $kernel")
                assertTrue(failed.map { it.marker }.toSet().containsAll(listOf("m0", "m1")), "$encoding $kernel")

                val rows = table.statistics(layout)
                for (trait in exact) {
                    for (marker in listOf("m0", "m1")) {
                        val row = rows.single { it["Trait"] == trait && it["Marker"] == marker }
                        val where = "$encoding $kernel $trait $marker"
                        assertEquals("NaN", row["marker_F"], where)
                        assertEquals("NaN", row["p"], where)
                        assertTrue(row.getValue("error_df").toDouble() > 0.0, where)
                    }
                }
            }
        }
        assertTrue(stats.indicators > 0 && stats.patternMisses > 0, "both ways of fitting a missing call were run")
    }

    /**
     * With replicated taxa (the reference path in both kernels), a trait the fixed effects fit exactly fails every
     * fitted marker too: a constant one, and one linear in a covariate that varies within taxa.
     */
    @Test
    fun aReplicatedTraitTheFixedEffectsFitExactlyFails() = runTest {
        val names = (0 until 6).map { "t$it" }
        val rows = names + names
        val c = FloatArray(12) { (it * 7 % 12).toFloat() }
        val data = AssociationData.of(
            DataSet.of(
                genotypes(listOf("AA AA CC CC AC AC"), names),
                phenotype(
                    rows,
                    trait("constant", FloatArray(12) { 2.5f }),
                    trait("linear", FloatArray(12) { 0.75f - 1.25f * c[it] }),
                    NumericAttribute("c", AttributeType.covariate, c),
                ),
            ),
        )
        for ((kernel, table) in tables(data, GlmOptions())) {
            for (r in table.records) {
                val where = "$kernel ${r.trait} ${r.test}"
                assertEquals(AssociationStatus.Failed, r.status, where)
                assertEquals(GLM_EXACT_FIT, r.message, where)
                assertTrue(r.p.isNaN(), where)
            }
        }
    }

    /**
     * A marker that fits a trait exactly leaves a zero error: the test is a perfect fit, `F = Infinity`, `p = 0`,
     * `log10 p = -Infinity`, with a zero error mean square, in every kernel path. In `exact` the heterozygote is not the
     * homozygotes' midpoint, so the genotype classes fit it and the allele count does not; in `midpoint` both do, and
     * then the dominance test, which adds nothing to an exact fit, has no statistic. Under `genotype`, TASSEL 5's rule
     * turns a non-finite `add_F` or `dom_F` into `NaN`. No statistic is negative.
     */
    @Test
    fun aMarkerThatFitsATraitExactlyIsAPerfectFit() = runTest {
        val taxa = (0 until 8).map { "t$it" }
        val genotypes = genotypes(listOf("AA AA CC CC AC AC AA CC"), taxa)
        val pheno = phenotype(
            taxa,
            trait("exact", floatArrayOf(1f, 1f, 3f, 3f, 2.5f, 2.5f, 1f, 3f)),
            trait("midpoint", floatArrayOf(1f, 1f, 3f, 3f, 2f, 2f, 1f, 3f)),
        )
        val data = AssociationData.of(DataSet.of(genotypes, pheno))
        val perfect = "perfect"
        val finite = "finite"
        val none = "none"
        // Expected outcome of each record, by encoding, trait, and test.
        val expected = mapOf(
            MarkerEncoding.genotype to mapOf(
                "exact" to listOf(perfect, finite, none),
                "midpoint" to listOf(perfect, none, none),
            ),
            MarkerEncoding.additiveDominance to mapOf(
                "exact" to listOf(perfect, finite, perfect),
                "midpoint" to listOf(perfect, perfect, none),
            ),
            MarkerEncoding.additive to mapOf("exact" to listOf(finite), "midpoint" to listOf(perfect)),
            MarkerEncoding.dosage to mapOf("exact" to listOf(finite), "midpoint" to listOf(perfect)),
        )
        for ((encoding, byTrait) in expected) {
            for ((kernel, table) in tables(data, GlmOptions(marker = MarkerOptions(encoding = encoding)))) {
                for ((trait, outcomes) in byTrait) {
                    val records = table.records.filter { it.trait == trait }.toList()
                    assertEquals(outcomes.size, records.size, "$encoding $kernel $trait")
                    records.zip(outcomes).forEach { (r, outcome) ->
                        val where = "$encoding $kernel $trait ${r.test}"
                        assertEquals(AssociationStatus.Ok, r.status, where)
                        assertTrue(r.statistic.isNaN() || r.statistic >= 0.0, "$where: F ${r.statistic}")
                        when (outcome) {
                            perfect -> {
                                assertEquals(Double.POSITIVE_INFINITY, r.statistic, where)
                                assertEquals(0.0, r.p, where)
                                assertEquals(Double.NEGATIVE_INFINITY, r.log10P, where)
                            }
                            finite -> assertTrue(r.statistic.isFinite() && r.p > 0.0 && r.p < 0.01, "$where: p ${r.p}")
                            else -> assertTrue(r.statistic.isNaN() && r.p.isNaN(), "$where: F ${r.statistic}")
                        }
                    }
                    if (outcomes.first() == perfect) {
                        assertEquals(0.0, records.first().errorMeanSquare, "$encoding $kernel $trait")
                    }
                }
            }
        }
    }

    /**
     * The permutation null follows the same rule. A trait the base model fits exactly adds no p-value to it (its
     * permuted residuals are rounding), and its records have no `perm_p`. And in `y`, two taxa share the value 1, so a
     * permutation that puts both on the marker's two `AA` taxa is fitted exactly by the marker: its p is exactly 0,
     * where rounding used to give a tiny positive number.
     */
    @Test
    fun thePermutationNullFollowsTheSameRule() = runTest {
        val taxa = (0 until 4).map { "t$it" }
        val pheno = phenotype(
            taxa,
            trait("y", floatArrayOf(1f, 1f, 2f, 4f)),
            trait("constant", FloatArray(4) { 7f }),
        )
        val data = AssociationData.of(DataSet.of(genotypes(listOf("AA CC AA AC"), taxa), pheno))
        val permutation = PermutationOptions(permutations = 60, seed = 11L)
        val nullDistribution = glmPermutationNull(data, GenotypeMarkerSource.of(data.data), GlmOptions(), permutation)
        val y = nullDistribution.minimumP[0]
        assertTrue(y.any { it == 0.0 }, "a permutation fitted exactly has p = 0: ${y.toList()}")
        assertTrue(y.all { it == 0.0 || it > 1e-6 }, "no p is rounding over a zero error: ${y.toList()}")
        assertTrue(nullDistribution.minimumP[1].all { it == 1.0 }, "the constant trait adds no p")

        val table = glmTable(data, GenotypeMarkerSource.of(data.data), permutation = permutation)
        for (r in table.records.filter { it.trait == "constant" }) {
            assertEquals(AssociationStatus.Failed, r.status, "${r.test}")
            assertTrue(r.permutationP.isNaN(), "${r.test}: perm_p ${r.permutationP}")
        }
    }
}
