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
import kotlin.test.assertEquals
import kotlin.test.assertFailsWith
import kotlin.test.assertTrue
import kotlin.test.fail
import kotlin.time.Duration.Companion.minutes

/**
 * `fast-association` (#245) against TASSEL 5's FastAssociation goldens and the independent OLS fit (#244), through the
 * report the operation writes (`Trait Marker Chr Pos df r2 p`, [writeFastAssociation], #246).
 */
class FastAssociationTest {
    private class Inputs {
        val complete = SuspendLazy { hapmap("association/mdp_genotype_chr9_10_nomissing.hmp.txt") }
        val chr9and10 = SuspendLazy { hapmap("tutorial/mdp_genotype_chr9_10.hmp.txt") }
        val traits = SuspendLazy { phenotype("phenotype/mdp_traits_nomissing.txt") }
        val structure = SuspendLazy { phenotype("tutorial/mdp_population_structure.txt") }
        val synthetic = SuspendLazy { hapmap("association/glm_synthetic.hmp.txt") }
        val syntheticTraits = SuspendLazy { phenotype("association/fast_synthetic_traits.txt") }
    }

    private companion object {
        val HEAVY = 10.minutes
        val inputs = Inputs()

        /** `-excludeLastTrait` on the population structure file drops Q3, since Q1 + Q2 + Q3 = 1. */
        val tutorialSpec = AssociationSpec(covariates = listOf("Q1", "Q2"))
        val UNFILTERED = FastAssociationOptions(maxP = 1.0)

        val oracle: Map<String, List<Map<String, String>>> by lazy {
            val lines = TestData.readText("oracle/models/fast-association.tests.tsv").trimEnd('\n').split('\n')
            val header = lines.first().split('\t')
            lines.drop(1).map { header.zip(it.split('\t')).toMap() }.groupBy { it.getValue("run") }
        }

        suspend fun hapmap(path: String): GenotypeTable = hapmapText(TestData.readText(path))

        suspend fun hapmapText(text: String): GenotypeTable = HapMap.read(
            Buffer().also {
                it.write(text.encodeToByteArray())
            },
        )

        suspend fun phenotype(path: String): PhenotypeTable = phenotypeText(TestData.readText(path))

        suspend fun phenotypeText(text: String): PhenotypeTable =
            PhenotypeFiles.read(Buffer().also { it.write(text.encodeToByteArray()) }).table

        fun report(table: AssociationTable, form: NumberForm): String = buildString {
            table.writeFastAssociation(this, form)
        }
    }

    /** Checks [table] against `golden/[run].txt` and its full twin, and against the oracle's rows for [run] if any. */
    private fun check(run: String, table: AssociationTable) {
        assertMatchesGolden("golden/$run.txt", report(table, NumberForm.Tassel))
        assertMatchesGolden("golden/$run.full.txt", report(table, NumberForm.Full))
        val expected = oracle[run] ?: return
        val tolerance = OracleManifest.load().tolerance(
            "oracle/models/fast-association.tests.tsv",
        ) as Tolerance.Relative
        val records = table.records.associateBy { it.trait to it.marker }
        assertEquals(expected.map { it.getValue("trait") to it.getValue("marker") }.toSet(), records.keys, run)
        for (row in expected) {
            val record = records.getValue(row.getValue("trait") to row.getValue("marker"))
            assertEquals(row.getValue("n").toInt(), record.observations, "$run ${record.marker} n")
            assertEquals(row.getValue("error_df").toDouble(), record.denominatorDf, "$run ${record.marker} error df")
            for ((column, actual) in listOf("r2" to record.rSquared, "F" to record.statistic, "p" to record.p)) {
                val value = row.getValue(column).toDouble()
                if (abs(value - actual) > tolerance.value * abs(value)) {
                    fail("$run ${record.trait} ${record.marker} $column: TASSEL 6 $actual, OLS $value")
                }
            }
        }
    }

    private suspend fun run(
        input: FastAssociationData,
        options: FastAssociationOptions = UNFILTERED,
        workers: Int = associationWorkerCount(),
    ): AssociationTable = fastAssociationTable(input, options, workers = workers)

    private suspend fun tutorial(genotypes: GenotypeTable) =
        FastAssociationData.of(DataSet.of(genotypes, inputs.traits(), inputs.structure()), tutorialSpec)

    private suspend fun synthetic(join: JoinType = JoinType.intersect) =
        FastAssociationData.of(alignGenotypePhenotype(inputs.synthetic(), inputs.syntheticTraits(), join))

    @Test
    fun tutorialWithoutMissingCalls() = runTest(timeout = HEAVY) {
        val input = tutorial(inputs.complete())
        check("fast-association-tutorial/complete.max-p-1", run(input))
        check("fast-association-tutorial/complete.default", run(input, FastAssociationOptions()))
    }

    @Test
    fun tutorialWithMissingCalls() = runTest(timeout = HEAVY) {
        check("fast-association-tutorial/missing.max-p-1", run(tutorial(inputs.chr9and10())))
    }

    @Test
    fun syntheticIntersectAndUnion() = runTest {
        val intersect = run(synthetic())
        check("fast-association-synthetic/intersect.max-p-1", intersect)
        check("fast-association-synthetic/intersect.default", run(synthetic(), FastAssociationOptions()))
        val union = run(synthetic(JoinType.union))
        check("fast-association-synthetic/union.max-p-1", union)

        // Invariant markers are counted, not reported; the union's genotype-only rows have no phenotype at all.
        assertEquals(mapOf("NotEstimable" to 2), intersect.provenance.excludedMarkers)
        assertEquals(mapOf("NotEstimable" to 1), union.provenance.excludedMarkers)
        assertEquals(emptyMap(), intersect.provenance.excludedObservations)
        assertEquals(mapOf("phenotype" to 4), union.provenance.excludedObservations)
        for (table in listOf(intersect, union)) {
            assertEquals("imputeMean", table.provenance.parameters["missingGenotypes"])
            assertTrue("missingGenotypes=imputeMean" in table.provenance.model, table.provenance.model)
            val record = table.records.first()
            assertEquals(AssociationTestKind.Additive, record.test)
            assertEquals(MarkerEncoding.additive, record.encoding)
        }
    }

    /**
     * Workers split each run of a block's markers into bands and the bands are joined in order, so any split gives the
     * same records.
     */
    @Test
    fun workersAndBlockSizesGiveTheSameRecords() = runTest(timeout = HEAVY) {
        for (input in listOf(synthetic(), synthetic(JoinType.union), tutorial(inputs.chr9and10()))) {
            val one = run(input, workers = 1).records.toList()
            assertTrue(one.isNotEmpty())
            val splits = listOf(
                Triple(3, 7, FastAssociationOptions.DEFAULT_CHUNK_RECORDS),
                Triple(8, 1, FastAssociationOptions.DEFAULT_CHUNK_RECORDS),
                Triple(2, 10_000, FastAssociationOptions.DEFAULT_CHUNK_RECORDS),
                Triple(16, 5, FastAssociationOptions.DEFAULT_CHUNK_RECORDS),
                // Runs of a few markers within each block: one per worker, or chunkRecords / traits.
                Triple(1, 10_000, 1),
                Triple(3, 50, 20),
            )
            for ((workers, blockSize, chunkRecords) in splits) {
                val options = UNFILTERED.copy(blockSize = blockSize, chunkRecords = chunkRecords)
                assertEquals(
                    one,
                    run(input, options, workers).records.toList(),
                    "workers $workers, block $blockSize, chunk $chunkRecords",
                )
            }
        }
    }

    /** A phenotyped taxon with no genotype row is a missing call at every marker, as in TASSEL 5's union. */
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
    fun incompleteTraitsAndFixedEffectsAreRefused() = runTest {
        val cases = listOf(
            Triple("association/glm_synthetic.hmp.txt", "association/glm_synthetic_traits.txt", "covariate c1"),
            Triple("tutorial/mdp_genotype_chr9_10.hmp.txt", "tutorial/mdp_traits.txt", "phenotype dpoll"),
        )
        for ((genotypes, traits, what) in cases) {
            val error = assertFailsWith<IllegalArgumentException> {
                FastAssociationData.of(DataSet.of(hapmap(genotypes), phenotype(traits)))
            }
            assertTrue(error.message!!.startsWith("There is missing data in the $what ("), error.message)
        }
    }

    @Test
    fun optionsAreChecked() {
        assertEquals(0.001, FastAssociationOptions().maxP)
        assertEquals(MissingGenotypes.imputeMean, FastAssociationOptions().missingGenotypes)
        assertFailsWith<IllegalArgumentException> { FastAssociationOptions(missingGenotypes = MissingGenotypes.drop) }
        assertFailsWith<IllegalArgumentException> { FastAssociationOptions(maxP = 1.5) }
        assertFailsWith<IllegalArgumentException> { FastAssociationOptions(blockSize = 0) }
        assertFailsWith<IllegalArgumentException> { FastAssociationOptions(chunkRecords = 0) }
    }
}
