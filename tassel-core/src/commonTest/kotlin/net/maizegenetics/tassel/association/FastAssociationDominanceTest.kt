package net.maizegenetics.tassel.association

import kotlinx.coroutines.test.runTest
import kotlinx.io.Buffer
import net.maizegenetics.tassel.dataset.DataSet
import net.maizegenetics.tassel.genotype.GenotypeTable
import net.maizegenetics.tassel.io.HapMap
import net.maizegenetics.tassel.join.JoinType
import net.maizegenetics.tassel.join.alignGenotypePhenotype
import net.maizegenetics.tassel.phenotype.PhenotypeFiles
import net.maizegenetics.tassel.phenotype.PhenotypeTable
import net.maizegenetics.tassel.testing.OracleManifest
import net.maizegenetics.tassel.testing.SuspendLazy
import net.maizegenetics.tassel.testing.TestData
import net.maizegenetics.tassel.testing.Tolerance
import net.maizegenetics.tassel.testing.assertMatchesGolden
import kotlin.math.abs
import kotlin.test.Test
import kotlin.test.assertContains
import kotlin.test.assertEquals
import kotlin.test.assertFailsWith
import kotlin.test.assertTrue
import kotlin.test.fail
import kotlin.time.Duration.Companion.minutes

/**
 * `fast-association` with `encoding = additiveDominance` (#248) against TASSEL 5's `EqtlAssociationPlugin` goldens, with
 * the df departure F1 set aside cell by cell ([FastAssociationDepartures]), and against the independent fit of every
 * unfiltered pair (`testdata/oracle/models/fast-association-dominance.tests.tsv`), whose df each record must have.
 * Every [FastKernel] is checked against them (#283).
 */
class FastAssociationDominanceTest {
    private class Inputs {
        val complete = SuspendLazy { hapmap("association/mdp_genotype_chr9_10_nomissing.hmp.txt") }
        val chr9and10 = SuspendLazy { hapmap("tutorial/mdp_genotype_chr9_10.hmp.txt") }
        val traits = SuspendLazy { phenotype("phenotype/mdp_traits_nomissing.txt") }
        val structure = SuspendLazy { phenotype("tutorial/mdp_population_structure.txt") }
        val synthetic = SuspendLazy { hapmap("association/glm_synthetic.hmp.txt") }
        val edges = SuspendLazy { hapmap("association/fast_dominance_edges.hmp.txt") }
        val syntheticTraits = SuspendLazy { phenotype("association/fast_synthetic_traits.txt") }
    }

    private companion object {
        val HEAVY = 10.minutes
        val inputs = Inputs()
        val tutorialSpec = AssociationSpec(covariates = listOf("Q1", "Q2"))
        val UNFILTERED = FastAssociationOptions(maxP = 1.0, encoding = MarkerEncoding.additiveDominance)
        val DEFAULT = FastAssociationOptions(encoding = MarkerEncoding.additiveDominance)
        const val ORACLE = "oracle/models/fast-association-dominance.tests.tsv"

        val oracle: Map<String, List<Map<String, String>>> by lazy {
            val lines = TestData.readText(ORACLE).trimEnd('\n').split('\n')
            val header = lines.first().split('\t')
            lines.drop(1).map { header.zip(it.split('\t')).toMap() }.groupBy { it.getValue("run") }
        }

        suspend fun hapmap(path: String): GenotypeTable = hapmapText(TestData.readText(path))

        suspend fun hapmapText(text: String): GenotypeTable =
            HapMap.read(Buffer().also { it.write(text.encodeToByteArray()) })

        suspend fun phenotype(path: String): PhenotypeTable = phenotypeText(TestData.readText(path))

        suspend fun phenotypeText(text: String): PhenotypeTable =
            PhenotypeFiles.read(Buffer().also { it.write(text.encodeToByteArray()) }).table

        fun report(table: AssociationTable, form: NumberForm): String = buildString {
            table.writeFastAssociation(this, form)
        }
    }

    /**
     * Checks [table] against `golden/[run].txt`, against its full twin once F1's cells are set aside, and against the
     * oracle's rows for [run] if any: the same pairs, `n`, the df, the error df, and `r2`, `F`, and `p` within tolerance.
     */
    private fun check(run: String, table: AssociationTable) {
        assertMatchesGolden("golden/$run.txt", report(table, NumberForm.Tassel))
        FastAssociationDepartures.assertFullMatches("golden/$run.full.txt", report(table, NumberForm.Full))
        for (record in table.records) {
            assertEquals(AssociationTestKind.AdditiveDominance, record.test, run)
            assertEquals(MarkerEncoding.additiveDominance, record.encoding, run)
        }
        val expected = oracle[run] ?: return
        val tolerance = OracleManifest.load().tolerance(ORACLE) as Tolerance.Relative
        val records = table.records.associateBy { it.trait to it.marker }
        assertEquals(expected.map { it.getValue("trait") to it.getValue("marker") }.toSet(), records.keys, run)
        for (row in expected) {
            val record = records.getValue(row.getValue("trait") to row.getValue("marker"))
            val where = "$run ${record.trait} ${record.marker}"
            assertEquals(row.getValue("n").toInt(), record.observations, "$where n")
            assertEquals(row.getValue("marker_df").toDouble(), record.numeratorDf, "$where df")
            assertEquals(row.getValue("error_df").toDouble(), record.denominatorDf, "$where error df")
            for ((column, actual) in listOf("r2" to record.rSquared, "F" to record.statistic, "p" to record.p)) {
                val value = row.getValue(column).toDouble()
                if (abs(value - actual) > tolerance.value * abs(value)) {
                    fail("$where $column: TASSEL 6 $actual, OLS $value")
                }
            }
        }
    }

    private suspend fun run(
        input: FastAssociationData,
        options: FastAssociationOptions = UNFILTERED,
        workers: Int = associationWorkerCount(),
        kernel: FastKernel = FastKernel.Reference,
    ): AssociationTable = fastAssociationTable(input, options, workers = workers, kernel = kernel)

    private suspend fun tutorial(genotypes: GenotypeTable) =
        FastAssociationData.of(DataSet.of(genotypes, inputs.traits(), inputs.structure()), tutorialSpec)

    private suspend fun synthetic(join: JoinType = JoinType.intersect, genotypes: GenotypeTable? = null) =
        FastAssociationData.of(alignGenotypePhenotype(genotypes ?: inputs.synthetic(), inputs.syntheticTraits(), join))

    /** The df of each marker's records, which every trait shares. */
    private fun markerDf(table: AssociationTable): Map<String, Int> =
        table.records.groupBy({ it.marker }, { it.numeratorDf.toInt() }).mapValues { (_, df) -> df.distinct().single() }

    @Test
    fun tutorialWithoutMissingCalls() = runTest(timeout = HEAVY) {
        val input = tutorial(inputs.complete())
        for (kernel in FastKernel.entries) {
            val all = run(input, kernel = kernel)
            check("fast-association-dominance-tutorial/complete.max-p-1", all)
            check("fast-association-dominance-tutorial/complete.default", run(input, DEFAULT, kernel = kernel))
            // Inbreds without missing calls: most sites have three classes, and those with a heterozygote and one
            // homozygote only, or no heterozygote, are tested with 1 df.
            val df = markerDf(all).values.groupingBy { it }.eachCount()
            assertEquals(setOf(1, 2), df.keys)
            assertTrue("marker_df=2, or 1 at ${df[1]} markers" in all.provenance.model, all.provenance.model)
        }
    }

    @Test
    fun tutorialWithMissingCalls() = runTest(timeout = HEAVY) {
        val input = tutorial(inputs.chr9and10())
        for (kernel in FastKernel.entries) {
            check("fast-association-dominance-tutorial/missing.max-p-1", run(input, kernel = kernel))
        }
    }

    @Test
    fun syntheticJoinsAndEdgeSites() = runTest {
        for (kernel in FastKernel.entries) syntheticJoinsAndEdgeSites(kernel)
    }

    private suspend fun syntheticJoinsAndEdgeSites(kernel: FastKernel) {
        val intersect = run(synthetic(), kernel = kernel)
        check("fast-association-dominance-synthetic/intersect.max-p-1", intersect)
        check("fast-association-dominance-synthetic/intersect.default", run(synthetic(), DEFAULT, kernel = kernel))
        val union = run(synthetic(JoinType.union), kernel = kernel)
        check("fast-association-dominance-synthetic/union.max-p-1", union)
        // A missing call takes the tested observations' mean, so the joins agree; only the frequencies differ.
        fun withoutCounts(table: AssociationTable) =
            table.records.map { it.copy(alleleCount = 0, alleleFrequency = 0.0, minorAlleleCount = 0) }.toList()
        assertEquals(withoutCounts(intersect), withoutCounts(union))
        val expected = mapOf(
            "common_biallelic" to 2,
            "no_hets" to 1,
            "multiallelic" to 2,
            "indel" to 2,
            "rare_het" to 2,
            "rare_homozygote" to 2,
            "missing_calls" to 2,
            "two_class_het" to 1,
        )
        for (table in listOf(intersect, union)) {
            assertEquals(expected, markerDf(table))
            // monomorphic and mostly_missing, whose additive column is constant.
            assertEquals(mapOf("NotEstimable" to 2), table.provenance.excludedMarkers)
            assertEquals("additiveDominance", table.provenance.parameters["encoding"])
            assertEquals("imputeMean", table.provenance.parameters["missingGenotypes"])
            val model = table.provenance.model
            assertContains(model, "marker[additiveDominance: major-allele dosage + heterozygote indicator]")
            assertContains(model, "missingGenotypes=imputeMean (the dosage at the mean of the 36 tested observations")
            assertContains(model, "marker_df=2, or 1 at 2 markers whose heterozygote indicator is aliased")
            assertContains(model, "error_df=29 (2 df), 30 (1 df)")
            assertTrue(model.endsWith("; traits=y1,y2,y3"), model)
        }

        val edges = run(synthetic(genotypes = inputs.edges()), kernel = kernel)
        check("fast-association-dominance-synthetic/edges.max-p-1", edges)
        assertEquals(
            mapOf("half_calls" to 2, "two_class_missing" to 2, "hom_missing" to 1, "multiallelic_hets" to 1),
            markerDf(edges),
        )
        // het_only: every call heterozygous once N/N takes the mean dosage, so the additive column is constant.
        assertEquals(mapOf("NotEstimable" to 1), edges.provenance.excludedMarkers)
    }

    /** `encoding = additive`, the default, is the first release's scan, which the additive goldens check. */
    @Test
    fun additiveIsTheDefaultAndUnchanged() = runTest {
        assertEquals(MarkerEncoding.additive, FastAssociationOptions().encoding)
        val default = run(synthetic(), FastAssociationOptions(maxP = 1.0))
        val additive = run(synthetic(), FastAssociationOptions(maxP = 1.0, encoding = MarkerEncoding.additive))
        assertEquals(default.records.toList(), additive.records.toList())
        assertEquals("additive", additive.provenance.parameters["encoding"])
        assertTrue(additive.records.all { it.numeratorDf == 1.0 && it.test == AssociationTestKind.Additive })
        assertMatchesGolden(
            "golden/fast-association-synthetic/intersect.max-p-1.full.txt",
            report(additive, NumberForm.Full),
        )
    }

    @Test
    fun workersAndBlockSizesGiveTheSameRecords() = runTest(timeout = HEAVY) {
        val inputs = listOf(synthetic(), synthetic(genotypes = inputs.edges()), tutorial(inputs.chr9and10()))
        for (input in inputs) {
            val one = run(input, workers = 1).records.toList()
            assertTrue(one.isNotEmpty())
            val splits = listOf(Triple(3, 7, 65_536), Triple(8, 1, 65_536), Triple(3, 50, 20))
            for ((workers, blockSize, chunkRecords) in splits) {
                val options = UNFILTERED.copy(blockSize = blockSize, chunkRecords = chunkRecords)
                assertEquals(one, run(input, options, workers).records.toList(), "workers $workers, block $blockSize")
            }
        }
    }

    /**
     * A phenotyped taxon with no genotype row is a missing call at every marker: its dosage is the mean and it is not
     * heterozygous, as an all-`NN` genotype row is. TASSEL 5's `EqtlAssociationPlugin` fails there instead, reading the
     * heterozygosity of genotype row -1.
     */
    @Test
    fun anObservationWithoutGenotypesIsAMissingCall() = runTest {
        val hapmap = TestData.readText("association/glm_synthetic.hmp.txt").trimEnd('\n').split('\n')
        val withZz = hapmapText(
            hapmap.mapIndexed { i, line -> line + if (i == 0) "\tZZ" else "\tNN" }.joinToString("\n", postfix = "\n"),
        )
        val traits = phenotypeText(
            TestData.readText("association/fast_synthetic_traits.txt").trimEnd('\n') +
                "\nZZ\t12.5\t3.1\t14.0\teast\t4.2\t-1.0\n",
        )
        val absent = run(FastAssociationData.of(alignGenotypePhenotype(inputs.synthetic(), traits, JoinType.union)))
        val allMissing = run(FastAssociationData.of(alignGenotypePhenotype(withZz, traits, JoinType.union)))
        assertEquals(37, absent.records.first().observations)
        assertEquals(allMissing.records.toList(), absent.records.toList())
    }

    @Test
    fun otherEncodingsAreRefused() {
        for (encoding in listOf(MarkerEncoding.genotype, MarkerEncoding.dosage)) {
            val error = assertFailsWith<IllegalArgumentException> { FastAssociationOptions(encoding = encoding) }
            assertEquals(
                "fast-association tests encoding = additive or additiveDominance. For encoding = ${encoding.name}, " +
                    "use glm",
                error.message,
            )
        }
    }
}
