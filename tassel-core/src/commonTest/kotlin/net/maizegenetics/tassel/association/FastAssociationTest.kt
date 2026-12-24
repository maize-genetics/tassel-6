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
 * `fast-association` (#245) against TASSEL 5's FastAssociation goldens and the independent OLS fit (#244), through the
 * report the operation writes (`Trait Marker Chr Pos df r2 p`, [writeFastAssociation], #246). Every [FastKernel] is
 * checked against them (#283); [FastAssociationParityTest] compares the kernels with each other.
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
        kernel: FastKernel = FastKernel.Reference,
    ): AssociationTable = fastAssociationTable(input, options, workers = workers, kernel = kernel)

    private suspend fun tutorial(genotypes: GenotypeTable) =
        FastAssociationData.of(DataSet.of(genotypes, inputs.traits(), inputs.structure()), tutorialSpec)

    private suspend fun synthetic(join: JoinType = JoinType.intersect) =
        FastAssociationData.of(alignGenotypePhenotype(inputs.synthetic(), inputs.syntheticTraits(), join))

    @Test
    fun tutorialWithoutMissingCalls() = runTest(timeout = HEAVY) {
        val input = tutorial(inputs.complete())
        for (kernel in FastKernel.entries) {
            check("fast-association-tutorial/complete.max-p-1", run(input, kernel = kernel))
            check("fast-association-tutorial/complete.default", run(input, FastAssociationOptions(), kernel = kernel))
        }
    }

    @Test
    fun tutorialWithMissingCalls() = runTest(timeout = HEAVY) {
        val input = tutorial(inputs.chr9and10())
        for (kernel in FastKernel.entries) {
            check("fast-association-tutorial/missing.max-p-1", run(input, kernel = kernel))
        }
    }

    @Test
    fun syntheticIntersectAndUnion() = runTest {
        for (kernel in FastKernel.entries) syntheticIntersectAndUnion(kernel)
    }

    private suspend fun syntheticIntersectAndUnion(kernel: FastKernel) {
        val intersect = run(synthetic(), kernel = kernel)
        check("fast-association-synthetic/intersect.max-p-1", intersect)
        val default = run(synthetic(), FastAssociationOptions(), kernel = kernel)
        check("fast-association-synthetic/intersect.default", default)
        val union = run(synthetic(JoinType.union), kernel = kernel)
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
     * Workers take a run's markers in turn and the records are made in marker order, so any split gives the same records.
     * `FastAssociationScheduleTest` does this on several threads.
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
                // Chunks of a few markers within each run: one per worker, or chunkRecords / traits.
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

    /**
     * The synthetic traits and two traits with no variation outside the base model (#246): `flat`, a constant large
     * enough that `Q'` alone leaves it a residual norm above `1e-10` unless it is centered first, and `byGroup`, constant
     * within each `grp` level.
     */
    private suspend fun withConstantTraits(join: JoinType = JoinType.intersect): FastAssociationData {
        val level = mapOf("east" to "2", "west" to "5", "north" to "-1")
        val lines = TestData.readText("association/fast_synthetic_traits.txt").trimEnd('\n').split('\n')
        val traits = phenotypeText(
            lines.mapIndexed { i, line ->
                line + when (i) {
                    0 -> ""
                    1 -> "\tdata\tdata"
                    2 -> "\tflat\tbyGroup"
                    else -> "\t1000000\t" + level.getValue(line.split('\t')[4])
                }
            }.joinToString("\n", postfix = "\n"),
        )
        return FastAssociationData.of(alignGenotypePhenotype(inputs.synthetic(), traits, join))
    }

    /** A trait with no variation once the base model is fitted is not tested, and the other traits do not change. */
    @Test
    fun aTraitWithNoVariationIsNotTested() = runTest {
        for (join in listOf(JoinType.intersect, JoinType.union)) {
            val input = withConstantTraits(join)
            assertEquals(listOf("y1", "y2", "y3", "flat", "byGroup"), input.traits)
            val table = run(input)
            assertEquals(run(synthetic(join)).records.toList(), table.records.toList(), "$join")
            assertEquals(listOf("y1", "y2", "y3"), table.traits)
            assertEquals(mapOf(NO_VARIATION to listOf("flat", "byGroup")), table.provenance.excludedTraits)
            assertContains(table.provenance.headerLines(), "##excluded_traits.NoVariation=flat,byGroup")
            assertTrue(table.provenance.model.endsWith("; traits=y1,y2,y3"), table.provenance.model)
            val warning = "fast-association: 2 traits have no variation left once the mean, factors, and " +
                "covariates are fitted, and were not tested: flat, byGroup"
            assertEquals(listOf(warning), table.warnings)
        }
        // With no trait left to test, the run is refused.
        val error = assertFailsWith<IllegalArgumentException> {
            run(withConstantTraits().let { FastAssociationData.of(it.data, AssociationSpec(traits = listOf("flat"))) })
        }
        assertEquals(
            "fast-association has no trait to test: flat has no variation left once the mean, factors, and " +
                "covariates are fitted",
            error.message,
        )
    }

    @Test
    fun traitListsShowTenNames() {
        assertEquals("a, b", traitList(listOf("a", "b")))
        val names = (1..12).map { "t$it" }
        assertEquals("t1, t2, t3, t4, t5, t6, t7, t8, t9, t10, and 2 more", traitList(names))
    }

    /** Replicates share their taxon's marker value, so testing them as independent observations is refused (#246). */
    @Test
    fun replicatedTaxaAreRefused() = runTest {
        val rows = TestData.readText("association/fast_synthetic_traits.txt").trimEnd('\n').split('\n')
        // S01 three times and S02 twice.
        val replicated = phenotypeText((rows + rows[3] + rows[3] + rows[4]).joinToString("\n", postfix = "\n"))
        val error = assertFailsWith<IllegalArgumentException> {
            FastAssociationData.of(alignGenotypePhenotype(inputs.synthetic(), replicated, JoinType.intersect))
        }
        assertEquals(
            "fast-association tests every observation as independent, so each taxon must have one: taxon 'S01' has " +
                "3 observations, and 1 other taxon is replicated. Average the replicates with blues and test the " +
                "means with fast-association, or use glm, which tests the marker against taxa within the marker, " +
                "or mlm",
            error.message,
        )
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
        // With one of each missing, TASSEL 5 names the factor before the covariate and the covariate before the trait.
        val lines = TestData.readText("association/fast_synthetic_traits.txt").trimEnd('\n').split('\n')
        val cells = lines[3].split('\t')
        val columns = lines[2].split('\t')
        val missing = columns.indices.map { if (columns[it] in setOf("y1", "grp", "c1")) "?" else cells[it] }
        val withMissing = lines.take(3) + missing.joinToString("\t") + lines.drop(4)
        val data = alignGenotypePhenotype(
            inputs.synthetic(),
            phenotypeText(withMissing.joinToString("\n", postfix = "\n")),
            JoinType.intersect,
        )
        for ((spec, what) in listOf(
            AssociationSpec() to "factor grp",
            AssociationSpec(factors = emptyList()) to "covariate c1",
            AssociationSpec(factors = emptyList(), covariates = listOf("c2")) to "phenotype y1",
        )) {
            val error = assertFailsWith<IllegalArgumentException> { FastAssociationData.of(data, spec) }
            assertContains(error.message!!, "There is missing data in the $what (1 of 36 observations")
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
