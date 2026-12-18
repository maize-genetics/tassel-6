package net.maizegenetics.tassel.association

import kotlinx.coroutines.test.runTest
import net.maizegenetics.tassel.dataset.DataSet
import net.maizegenetics.tassel.distance.DistanceMatrix
import net.maizegenetics.tassel.filter.SiteFilter
import net.maizegenetics.tassel.filter.filterSites
import net.maizegenetics.tassel.stats.mixed.KinshipIncidence
import net.maizegenetics.tassel.stats.mixed.MixedModelInputs
import net.maizegenetics.tassel.stats.mixed.NullMixedModelTest
import net.maizegenetics.tassel.stats.mixed.NullModelFit
import net.maizegenetics.tassel.stats.mixed.NullModelOptions
import net.maizegenetics.tassel.stats.mixed.UpgmaTree
import net.maizegenetics.tassel.stats.mixed.tassel5MinusTwoLogLikelihood
import net.maizegenetics.tassel.taxa.TaxaList
import net.maizegenetics.tassel.taxa.Taxon
import net.maizegenetics.tassel.testing.goldenText
import kotlin.math.abs
import kotlin.math.max
import kotlin.random.Random
import kotlin.test.Test
import kotlin.test.assertContentEquals
import kotlin.test.assertEquals
import kotlin.test.assertFailsWith
import kotlin.test.assertFalse
import kotlin.test.assertTrue
import kotlin.time.Duration.Companion.minutes

/**
 * Compressed MLM (tassel-6#199): the UPGMA tree and its cut against a transliteration of PAL's own code (full scan,
 * positions, `lengths2Heights`) and hand-solved trees, the group kinship, the `Optimum` and `Custom` searches, a
 * compressed null model against a dense REML fit, order independence of the golden inputs' clustering (the tie-free
 * claim), and departure M3 against an independent likelihood.
 */
class MlmCompressionTest {
    private fun assertClose(expected: Double, actual: Double, what: String, tolerance: Double = 1e-9) {
        val scale = max(abs(expected), 1e-300)
        assertTrue(abs(expected - actual) <= tolerance * scale, "$what: expected $expected, got $actual")
    }

    /** The partition [groups] makes, as sorted sets of members, so two numberings of one partition compare equal. */
    private fun partition(groups: IntArray): Set<Set<Int>> =
        groups.indices.groupBy { groups[it] }.values.map { it.toSet() }.toSet()

    private fun matrix(vararg rows: DoubleArray) = Array(rows.size) { rows[it] }

    private fun tree(d: Array<DoubleArray>) = UpgmaTree.of(d.size) { r, c -> d[r][c] }

    /** The textbook UPGMA example (Wikipedia, five taxa a..e): ((a, b), e) at 8.5 and 11, (c, d) at 14, root 16.5. */
    @Test
    fun handSolvedTree() {
        val d = matrix(
            doubleArrayOf(0.0, 17.0, 21.0, 31.0, 23.0),
            doubleArrayOf(17.0, 0.0, 30.0, 34.0, 21.0),
            doubleArrayOf(21.0, 30.0, 0.0, 28.0, 39.0),
            doubleArrayOf(31.0, 34.0, 28.0, 0.0, 43.0),
            doubleArrayOf(23.0, 21.0, 39.0, 43.0, 0.0),
        )
        val tree = tree(d)
        assertEquals(setOf(setOf(0, 1, 2, 3, 4)), partition(tree.groups(1)))
        assertEquals(setOf(setOf(0, 1, 4), setOf(2, 3)), partition(tree.groups(2)))
        assertEquals(setOf(setOf(0, 1, 4), setOf(2), setOf(3)), partition(tree.groups(3)))
        assertEquals(setOf(setOf(0, 1), setOf(2), setOf(3), setOf(4)), partition(tree.groups(4)))
        assertContentEquals(intArrayOf(0, 1, 2, 3, 4), tree.groups(5))
        assertFailsWith<IllegalArgumentException> { tree.groups(0) }
        assertFailsWith<IllegalArgumentException> { tree.groups(6) }
        assertFailsWith<IllegalArgumentException> { UpgmaTree.of(1) { _, _ -> 0.0 } }
        assertFailsWith<IllegalArgumentException> { UpgmaTree.of(2) { _, _ -> Double.NaN } }
    }

    /**
     * A tie between pairs that share a taxon: `d(0, 1) = d(1, 2) = 1` and `d(0, 2) = 3`. PAL joins the first pair in
     * row-major order, so the order of the taxa decides which pair forms, as TASSEL 5's `HashSet` order decides it there.
     */
    @Test
    fun aTieBetweenOverlappingPairsGoesToTheFirstPair() {
        val d = matrix(doubleArrayOf(0.0, 1.0, 3.0), doubleArrayOf(1.0, 0.0, 1.0), doubleArrayOf(3.0, 1.0, 0.0))
        assertEquals(setOf(setOf(0, 1), setOf(2)), partition(tree(d).groups(2)))
        assertEquals(setOf(setOf(0, 1), setOf(2)), partition(PalUpgma(d).groups(2)))
        // The same taxa in the order 2, 1, 0: position p is taxon 2 - p, so the first tied pair is taxa (2, 1).
        val reversed = Array(3) { r -> DoubleArray(3) { c -> d[2 - r][2 - c] } }
        fun taxa(groups: IntArray) = partition(groups).map { members -> members.map { 2 - it }.toSet() }.toSet()
        assertEquals(setOf(setOf(1, 2), setOf(0)), taxa(tree(reversed).groups(2)))
        assertEquals(setOf(setOf(1, 2), setOf(0)), taxa(PalUpgma(reversed).groups(2)))
    }

    /** Two joins at the same height: a cut at that height takes both, so asking for 3 groups gives 2, as in TASSEL 5. */
    @Test
    fun joinsAtTheSameHeightLeaveFewerGroups() {
        val d = matrix(
            doubleArrayOf(0.0, 2.0, 10.0, 10.0),
            doubleArrayOf(2.0, 0.0, 10.0, 10.0),
            doubleArrayOf(10.0, 10.0, 0.0, 2.0),
            doubleArrayOf(10.0, 10.0, 2.0, 0.0),
        )
        assertEquals(setOf(setOf(0, 1), setOf(2, 3)), partition(tree(d).groups(3)))
        assertEquals(setOf(setOf(0, 1), setOf(2, 3)), partition(PalUpgma(d).groups(3)))
    }

    /**
     * [UpgmaTree] (per-row minima) against [PalUpgma] (PAL's code as written: a full scan per join, cluster positions,
     * and `lengths2Heights` on node objects) on random distances: continuous, small integers (many ties, including
     * between overlapping pairs and in heights), and with duplicated taxa. Every cut must give the same groups,
     * numbered the same way.
     */
    @Test
    fun matchesPalsUpgmaOnRandomDistances() {
        val random = Random(199)
        repeat(60) { trial ->
            val n = 2 + random.nextInt(30)
            val kind = trial % 3
            val points = Array(n) { DoubleArray(3) { random.nextDouble() } }
            val d = Array(n) { DoubleArray(n) }
            for (r in 0 until n) {
                for (c in 0 until r) {
                    val value = when (kind) {
                        0 -> random.nextDouble()
                        1 -> (1 + random.nextInt(4)).toDouble()
                        else -> {
                            // Taxa share points in pairs, so duplicated rows give zero distances.
                            val a = points[r / 2]
                            val b = points[c / 2]
                            (0..2).sumOf { (a[it] - b[it]) * (a[it] - b[it]) }
                        }
                    }
                    d[r][c] = value
                    d[c][r] = value
                }
            }
            val ours = tree(d)
            val pal = PalUpgma(d)
            for (count in 1 until n) {
                assertContentEquals(pal.groups(count), ours.groups(count), "trial $trial, n = $n, $count groups")
            }
            assertEquals(partition(pal.groups(n)), partition(ours.groups(n)))
        }
    }

    /** The group kinship is the mean over member pairs, self-pairs included, and observations map through their taxa. */
    @Test
    fun groupKinshipIsTheMeanOverMemberPairs() {
        val k = arrayOf(
            floatArrayOf(2.0f, 0.5f, 0.25f, 0.0f),
            floatArrayOf(0.5f, 1.5f, 0.125f, 0.75f),
            floatArrayOf(0.25f, 0.125f, 1.0f, 0.5f),
            floatArrayOf(0.0f, 0.75f, 0.5f, 3.0f),
        )
        val names = listOf("A", "B", "C", "D")
        val lower = FloatArray(10)
        for (r in 0 until 4) for (c in 0..r) lower[r * (r + 1) / 2 + c] = k[r][c]
        val kinship = DistanceMatrix(TaxaList(names.map { Taxon(it) }), lower)
        // Observations of C, A, A (a replicate), D, B: taxa in order of first appearance are C, A, D, B.
        val incidence = KinshipIncidence.of(kinship, listOf("C", "A", "A", "D", "B"))
        assertFalse(incidence.isCompressed)
        assertTrue(incidence.isReplicated)
        assertFalse(incidence.isIdentity)
        assertEquals(4, incidence.levels)
        // Groups over the incidence's taxa (C, A, D, B): {C, D} and {A, B}.
        val compressed = incidence.compress(intArrayOf(0, 1, 0, 1))
        assertTrue(compressed.isCompressed)
        assertFalse(compressed.isIdentity)
        assertEquals(2, compressed.groups)
        assertEquals(2, compressed.levels)
        assertEquals(4, compressed.taxa)
        assertEquals(5, compressed.observations)
        fun mean(a: List<Int>, b: List<Int>) = a.sumOf { i -> b.sumOf { j -> k[i][j].toDouble() } } / (a.size * b.size)
        val cd = listOf(2, 3)
        val ab = listOf(0, 1)
        assertEquals(mean(cd, cd), compressed.level(0, 0))
        assertEquals(mean(ab, ab), compressed.level(1, 1))
        assertEquals(mean(cd, ab), compressed.level(0, 1))
        assertEquals(mean(cd, ab), compressed.level(1, 0))
        // Observation 0 is C (group 0), observations 1 and 2 are A (group 1), 3 is D (group 0), 4 is B (group 1).
        assertEquals(listOf(0, 1, 1, 0, 1), (0 until 5).map { compressed.levelOf(it) })
        assertEquals(listOf(0, 1, 1, 2, 3), (0 until 5).map { compressed.taxonOf(it) })
        assertEquals(mean(cd, ab), compressed.covariance(0, 4))
        assertEquals(mean(ab, ab), compressed.covariance(1, 2))
        assertEquals((mean(cd, cd) + mean(ab, ab)) / 2, compressed.meanDiagonal)
        assertEquals((2 * mean(cd, cd) + 3 * mean(ab, ab)) / 5, compressed.observationMeanDiagonal)
        assertFailsWith<IllegalArgumentException> { compressed.compress(intArrayOf(0, 0, 0, 0)) }
        assertFailsWith<IllegalArgumentException> { incidence.compress(intArrayOf(0, 2, 0, 2)) }
        assertFailsWith<IllegalArgumentException> { incidence.compress(intArrayOf(0, 1, 0)) }
    }

    /**
     * TASSEL 5's `Optimum` levels: `n`, then `floor(n * 0.98^e)` for `e = 2, 3, ...`, each once, while above 3. For the
     * tutorial traits they are exactly the levels TASSEL 5 reports plus those it could not fit (M3).
     */
    @Test
    fun optimumLevelsAreTassel5s() {
        assertEquals(listOf(10, 9, 8, 7, 6, 5, 4), optimumLevels(10))
        assertEquals(listOf(4), optimumLevels(4))
        assertEquals(emptyList(), optimumLevels(3))
        assertEquals(emptyList(), optimumLevels(1))
        for (label in listOf("mdp_kinship.q.optimum", "centered_ibs.q.optimum")) {
            val file = "mlm-compressed/$label.compression.full.txt"
            val rows = goldenText("golden/$file").trim().lines().drop(1).map { it.split('\t') }
            val omitted = MlmDepartures.omitted(file)
            for ((trait, traitRows) in rows.groupBy { it[0] }) {
                val reported = traitRows.map { it[1].toInt() }
                val taxa = reported.first()
                assertEquals(1.0, traitRows.first()[2].toDouble(), "$label $trait: the first level is every taxon")
                assertEquals(
                    optimumLevels(taxa),
                    (reported + omitted[trait].orEmpty()).sortedDescending(),
                    "$label $trait",
                )
            }
        }
    }

    private suspend fun synthetic(): AssociationData =
        AssociationData.of(DataSet.of(MixedModelInputs.synthetic(), MixedModelInputs.syntheticTraits()))

    /**
     * On the synthetic data (40 taxa): every level `Optimum` reports is the REML likelihood of its partition, checked at
     * the reported variance components against a dense Cholesky REML of `Z K_g Z' + delta I` built from the tree's
     * groups by hand; the kept level has the best likelihood, and only a strictly better one replaces the uncompressed
     * model.
     */
    @Test
    fun optimumLevelsAreDenseRemlFitsOfTheirPartitions() = runTest {
        val data = synthetic()
        val kinship = MixedModelInputs.syntheticKinship()
        val inputs = MixedModelInputs.traits(
            DataSet.of(MixedModelInputs.synthetic(), MixedModelInputs.syntheticTraits()),
            kinship,
        )
        for (trait in inputs) {
            val result = compressedNullModel(trait.design, trait.incidence, MlmCompression.Optimum, NullModelOptions())
            val uncompressed = (result.levels.first())
            val taxa = trait.incidence.taxa
            assertEquals(taxa, uncompressed.groups)
            val tree = UpgmaTree.ofKinship(trait.incidence.kinship)
            for (level in result.levels) {
                val groups = tree.groups(level.groups)
                assertEquals(groups.max() + 1, level.actualGroups)
                val compressed = trait.incidence.compress(groups)
                val n = compressed.observations
                val a = Array(n) { r -> DoubleArray(n) { c -> compressed.covariance(r, c) } }
                val delta = level.residualVariance / level.geneticVariance
                val dense = NullMixedModelTest.denseLogLikelihood(a, trait.design.response, trait.design.matrix, delta)
                assertClose(dense, level.logLikelihood, "${trait.trait} at ${level.groups} groups", 1e-9)
                assertClose(
                    tassel5MinusTwoLogLikelihood(dense, n - trait.design.matrix.columns),
                    level.tassel5MinusTwoLogLikelihood,
                    "${trait.trait} -2LnLk at ${level.groups} groups",
                )
            }
            val fit = result.fit as NullModelFit.Success
            val best = result.levels.maxOf { it.logLikelihood }
            assertEquals(best, fit.model.logLikelihood)
            val first = result.levels.indexOfFirst { it.logLikelihood == best }
            val kept = result.levels[first]
            assertEquals(
                if (kept.groups ==
                    taxa
                ) {
                    0
                } else {
                    kept.actualGroups
                },
                if (result.incidence.isCompressed) result.incidence.groups else 0,
            )
        }
        // Through mlm: the summary carries the levels and the groups, and the statistics use the compressed model.
        val table = mlmTable(
            data,
            kinship,
            GenotypeMarkerSource.of(data.data),
            MlmOptions(compression = MlmCompression.Optimum),
        )
        for (summary in table.mixedModels) {
            assertTrue(summary.compressionLevels.isNotEmpty())
            val best = summary.compressionLevels.maxBy { it.logLikelihood }
            assertEquals(best.logLikelihood, summary.logLikelihood)
            assertEquals(if (best.groups == summary.taxa) 0 else best.actualGroups, summary.groups)
        }
        val report = buildString { table.writeMlmCompression(this) }.trim().lines()
        assertEquals("Trait\t# groups\tCompression\t-2LnLk\tVar_genetic\tVar_error", report[0])
        assertEquals(table.mixedModels.sumOf { it.compressionLevels.size }, report.size - 1)
    }

    /** `Custom`: `round(n / x)` groups, at least two; `x = 1` is the uncompressed model; `x < 1` is refused. */
    @Test
    fun customCompression() = runTest {
        val kinship = MixedModelInputs.syntheticKinship()
        val inputs = MixedModelInputs.traits(
            DataSet.of(MixedModelInputs.synthetic(), MixedModelInputs.syntheticTraits()),
            kinship,
        )
        val trait = inputs.first()
        val taxa = trait.incidence.taxa
        val plain = compressedNullModel(trait.design, trait.incidence, MlmCompression.None, NullModelOptions())
        val one = compressedNullModel(trait.design, trait.incidence, MlmCompression.Custom(1.0), NullModelOptions())
        assertFalse(one.incidence.isCompressed)
        assertEquals(
            (plain.fit as NullModelFit.Success).model.logLikelihood,
            (one.fit as NullModelFit.Success).model.logLikelihood,
        )
        for (x in listOf(1.4, 2.0, 3.0, 7.5)) {
            val result =
                compressedNullModel(trait.design, trait.incidence, MlmCompression.Custom(x), NullModelOptions())
            val count = kotlin.math.round(taxa / x).toInt()
            assertTrue(result.incidence.isCompressed, "x = $x")
            assertEquals(
                partition(UpgmaTree.ofKinship(trait.incidence.kinship).groups(count)).size,
                result.incidence.groups,
            )
            assertTrue(result.levels.isEmpty())
        }
        // Two groups is the fewest: one is confounded with the mean (the likelihood is flat in delta).
        val two =
            compressedNullModel(trait.design, trait.incidence, MlmCompression.Custom(taxa / 2.0), NullModelOptions())
        assertEquals(2, two.incidence.groups)
        for (x in listOf(taxa / 1.4, 1e6)) {
            assertFailsWith<IllegalArgumentException> {
                compressedNullModel(trait.design, trait.incidence, MlmCompression.Custom(x), NullModelOptions())
            }
        }
        assertFailsWith<IllegalArgumentException> { MlmCompression.Custom(0.99) }
        assertFailsWith<IllegalArgumentException> { MlmCompression.Custom(Double.POSITIVE_INFINITY) }
        assertFailsWith<IllegalArgumentException> { MlmCompression.Custom(Double.NaN) }
    }

    /** The spec: `compression` defaults to `None` (plan decision Q5), and `Optimum` and `Custom` reach the kernel. */
    @Test
    fun specCompressionDefaultsToNone() = runTest(timeout = 5.minutes) {
        assertEquals(MlmCompressionLevel.None, mlmOperation.parameter("compression")?.default)
        assertEquals(1.0, mlmOperation.parameter("customCompression")?.default)
        val input = DataSet.of(
            MixedModelInputs.synthetic(),
            MixedModelInputs.syntheticTraits(),
            MixedModelInputs.syntheticKinship(),
        )
        suspend fun run(vararg values: Pair<String, Any?>) = mlmOperation.run(input, mlmOperation.bind(mapOf(*values)))
        val none = run()
        assertTrue(none.mixedModels.all { it.groups == 0 && it.compressionLevels.isEmpty() })
        assertFalse(none.provenance.model.contains("compression"))
        val custom = run("compression" to MlmCompressionLevel.Custom, "customCompression" to 4.0)
        assertTrue(custom.mixedModels.all { it.groups in 1 until it.taxa && it.compressionLevels.isEmpty() })
        assertTrue(custom.provenance.model.contains("compression=custom:4.0"))
        val optimum = run("compression" to MlmCompressionLevel.Optimum)
        assertTrue(optimum.mixedModels.all { it.compressionLevels.isNotEmpty() })
        assertTrue(optimum.provenance.model.contains("compression=optimum"))
        val data = synthetic()
        val direct = mlmTable(
            data,
            MixedModelInputs.syntheticKinship(),
            GenotypeMarkerSource.of(data.data),
            MlmOptions(compression = MlmCompression.Optimum),
        )
        assertEquals(direct.records.map { it.toString() }.toList(), optimum.records.map { it.toString() }.toList())
        assertFailsWith<IllegalArgumentException> {
            run(
                "compression" to MlmCompressionLevel.Custom,
                "customCompression" to 0.5,
            )
        }
    }

    /**
     * The tie-free claim for the compression goldens (ADR-0029): every level `Optimum` tries cuts the tree into the same
     * groups whether a trait's taxa are clustered in TASSEL 6's order (first appearance), in TASSEL 5's `HashSet` order,
     * or reversed, for both tutorial kinships and every trait. So TASSEL 6 reproduces TASSEL 5's groups on these inputs,
     * which the matching compression reports confirm level by level.
     */
    @Test
    fun goldenInputsClusterTheSameInAnyOrder() = runTest(timeout = 5.minutes) {
        val inputs = MixedModelInputs
        val genotypes = filterSites(inputs.chr9and10(), SiteFilter(minMaf = 0.05))
        val order = traitsFileOrder()
        for (kinship in listOf(inputs.tutorialKinship(), inputs.centeredIbs())) {
            val traits = inputs.traits(
                DataSet.of(genotypes, inputs.traits(), inputs.structure()),
                kinship,
                inputs.tutorialSpec,
            )
            for (trait in traits) {
                val matrix = trait.incidence.kinship
                val names = matrix.taxa.names
                val orders = listOf(names, tassel5ClusterOrder(order)(names), names.reversed())
                val trees = orders.map { UpgmaTree.ofKinship(matrix.subset(it).matrix) }
                for (count in optimumLevels(names.size)) {
                    val partitions = trees.zip(orders).map { (tree, ordered) ->
                        val groups = tree.groups(count)
                        groups.indices.groupBy {
                            groups[it]
                        }.values.map { members -> members.map { ordered[it] }.toSet() }
                            .toSet()
                    }
                    assertEquals(1, partitions.toSet().size, "${trait.trait}: $count groups depend on the order")
                }
            }
        }
    }

    /** TASSEL 5 adds a trait's taxa to its `HashSet` in phenotype order, which is `mdp_traits.txt`'s row order. */
    private fun traitsFileOrder(): List<String> =
        net.maizegenetics.tassel.testing.TestData.readText("tutorial/mdp_traits.txt").lines().drop(2)
            .map { it.substringBefore('\t').trim() }.filter { it.isNotEmpty() }

    /**
     * Departure M4 by both programs' own numbers: in the cells an M4 rule sets aside, TASSEL 5's and TASSEL 6's
     * `add_effect` are each half the difference of their own two homozygous class effects (the effects report), the
     * class effects agree to `1e-8`, the cancellation amplifies them more than a thousandfold, and the two `add_effect`
     * differ by no more than the class effects' differences explain. `add_F` is `add_effect^2` over a variance, so it
     * carries the same relative error twice.
     */
    @Test
    fun cancellationExplainsTheAddEffectDeparture() = runTest(timeout = 10.minutes) {
        val label = "mlm-compressed/centered_ibs.q.optimum"
        assertEquals(setOf("add_effect", "add_F"), MlmDepartures.columns("M4", "$label.stats.full.txt"))
        val marker = "PZA03097.7"
        val trait = "EarDia"
        fun rows(path: String) = goldenText(path).trim().lines().map { it.split('\t') }
        val goldenStats = rows("golden/$label.stats.full.txt")
        val goldenEffects = rows("golden/$label.effects.full.txt")
        val inputs = MixedModelInputs
        val genotypes = filterSites(inputs.chr9and10(), SiteFilter(minMaf = 0.05))
        val data = AssociationData.of(
            DataSet.of(genotypes, inputs.traits(), inputs.structure()),
            AssociationSpec(traits = listOf(trait), covariates = listOf("Q1", "Q2")),
        )
        val table = mlmTable(
            data,
            inputs.centeredIbs(),
            GenotypeMarkerSource.of(data.data),
            MlmOptions(compression = MlmCompression.Optimum),
        )
        val stats = buildString {
            table.writeMlmStatistics(this, NumberForm.Full)
        }.trim().lines().map { it.split('\t') }
        val effects = buildString { table.writeMlmEffects(this, NumberForm.Full) }.trim().lines().map { it.split('\t') }
        fun addEffect(rows: List<List<String>>) =
            rows.single { it[0] == trait && it[1] == marker }[rows[0].indexOf("add_effect")].toDouble()
        fun classEffects(rows: List<List<String>>) =
            rows.filter { it[0] == trait && it[1] == marker }.map { it[5].toDouble() }.take(2)
        val (b1, b2) = classEffects(goldenEffects)
        val (c1, c2) = classEffects(effects)
        val tassel5 = addEffect(goldenStats)
        val tassel6 = addEffect(stats)
        val scale = max(abs(b1), abs(b2))
        assertTrue(scale / abs(tassel5) > 1000.0, "the class effects cancel")
        assertClose(
            (b1 - b2) / 2.0,
            tassel5,
            "TASSEL 5's add_effect from its class effects",
            1e-15 * scale / abs(tassel5),
        )
        assertClose(
            (c1 - c2) / 2.0,
            tassel6,
            "TASSEL 6's add_effect from its class effects",
            1e-15 * scale / abs(tassel6),
        )
        assertClose(b1, c1, "first class effect", 1e-8)
        assertClose(b2, c2, "second class effect", 1e-8)
        assertTrue(
            abs(tassel6 - tassel5) <= (abs(c1 - b1) + abs(c2 - b2)) / 2.0 + 1e-15 * scale,
            "the difference is the class effects'",
        )
        assertTrue(abs(tassel6 - tassel5) > 1e-6 * abs(tassel5), "the rule sets aside a cell that differs")
    }

    /**
     * Departure M3 against an independent likelihood: every compression level an `omit` rule names has no TASSEL 5 row
     * (its EJML eigendecomposition did not converge there), and TASSEL 6's row for it is the REML fit of the level's
     * groups: at TASSEL 6's `delta` the likelihood equals a dense Cholesky REML of `Z K_g Z' + delta I`, which no
     * eigendecomposition enters, and no nearby `delta` beats it. None of these levels is the optimum, so the level
     * `Optimum` keeps, and every other report, is TASSEL 5's.
     */
    @Test
    fun levelsTassel5CouldNotFitAreDenseRemlFits() = runTest(timeout = 10.minutes) {
        val inputs = MixedModelInputs
        val genotypes = filterSites(inputs.chr9and10(), SiteFilter(minMaf = 0.05))
        val cases = listOf(
            Triple("mdp_kinship.q.optimum", inputs.tutorialKinship(), MixedModelInputs.TUTORIAL_KINSHIP_TOLERANCE),
            Triple("centered_ibs.q.optimum", inputs.centeredIbs(), null),
        )
        for ((label, kinship, tolerance) in cases) {
            val file = "mlm-compressed/$label.compression.full.txt"
            val golden = goldenText("golden/$file").trim().lines().drop(1).map { it.split('\t') }
                .map { it[0] to it[1].toInt() }.toSet()
            val omitted = MlmDepartures.omitted(file)
            assertTrue(omitted.isNotEmpty(), label)
            val options = tolerance?.let { NullModelOptions(kinshipTolerance = it) } ?: NullModelOptions()
            val dataSet = DataSet.of(genotypes, inputs.traits(), inputs.structure())
            for (trait in inputs.traits(dataSet, kinship, inputs.tutorialSpec)) {
                val result = compressedNullModel(trait.design, trait.incidence, MlmCompression.Optimum, options)
                val byGroups = result.levels.associateBy { it.groups }
                val best = result.levels.maxBy { it.logLikelihood }
                val tree = UpgmaTree.ofKinship(trait.incidence.kinship)
                for (groups in omitted[trait.trait].orEmpty()) {
                    assertTrue((trait.trait to groups) !in golden, "$label ${trait.trait} $groups has a TASSEL 5 row")
                    val level = byGroups.getValue(groups)
                    val compressed = trait.incidence.compress(tree.groups(groups))
                    val n = compressed.observations
                    val a = Array(n) { r -> DoubleArray(n) { c -> compressed.covariance(r, c) } }
                    fun dense(delta: Double) =
                        NullMixedModelTest.denseLogLikelihood(a, trait.design.response, trait.design.matrix, delta)
                    val delta = level.residualVariance / level.geneticVariance
                    val what = "$label ${trait.trait} at $groups groups"
                    assertClose(dense(delta), level.logLikelihood, what)
                    if (delta < 1e5) {
                        for (factor in listOf(0.99, 1.01)) {
                            assertTrue(
                                dense(delta * factor) <= level.logLikelihood + 1e-9 * abs(level.logLikelihood),
                                what,
                            )
                        }
                    }
                    assertTrue(level.logLikelihood < best.logLikelihood, "$what is the optimum")
                }
            }
        }
    }
}

/**
 * PAL's `UPGMATree` and TASSEL 5's `TreeClusters`, written as they are: a root with every taxon as a child, a full scan
 * of cluster positions for the closest pair (strict `<`, so the first pair in row-major order wins a tie),
 * `joinChilds`, alias shifting, branch lengths `d / 2 - height`, `lengths2Heights` on node objects, and the cut from
 * each external node in postorder. The reference for [UpgmaTree].
 */
private class PalUpgma(d: Array<DoubleArray>) {
    private class Node(val taxon: Int = -1) {
        var parent: Node? = null
        val children = ArrayList<Node>()
        var branch = 0.0
        var height = 0.0
    }

    private val n = d.size
    private val root = Node()
    private val external: List<Node>
    private val sortedHeights: DoubleArray

    init {
        val distance = Array(n) { d[it].copyOf() }
        for (i in 0 until n) {
            Node(i).also {
                it.parent = root
                root.children += it
            }
        }
        val alias = IntArray(n) { it }
        val height = DoubleArray(n)
        val oc = IntArray(n) { 1 }
        var clusters = n
        fun dist(a: Int, b: Int) = distance[alias[a]][alias[b]]
        while (true) {
            var besti = 0
            var bestj = 1
            var dmin = dist(0, 1)
            for (i in 0 until clusters - 1) {
                for (j in i + 1 until clusters) {
                    if (dist(i, j) < dmin) {
                        dmin = dist(i, j)
                        besti = i
                        bestj = j
                    }
                }
            }
            val abi = alias[besti]
            val abj = alias[bestj]
            val dij = dist(besti, bestj)
            root.children[besti].branch = dij / 2.0 - height[abi]
            root.children[bestj].branch = dij / 2.0 - height[abj]
            if (clusters == 2) break
            for (k in 0 until clusters) {
                if (k != besti && k != bestj) {
                    val ak = alias[k]
                    val sum = (oc[abi] + oc[abj]).toDouble()
                    val value = (oc[abi] / sum) * dist(k, besti) + (oc[abj] / sum) * dist(k, bestj)
                    distance[ak][abi] = value
                    distance[abi][ak] = value
                }
            }
            distance[abi][abi] = 0.0
            height[abi] = dist(besti, bestj) / 2.0
            oc[abi] += oc[abj]
            val joined = Node()
            val child1 = root.children[besti]
            val child2 = root.children[bestj]
            root.children[besti] = joined
            joined.parent = root
            root.children.removeAt(bestj)
            child1.parent = joined
            child2.parent = joined
            joined.children += child1
            joined.children += child2
            for (i in bestj until clusters - 1) alias[i] = alias[i + 1]
            clusters--
        }
        fun maxPath(node: Node): Double {
            if (node.children.isEmpty()) return 0.0
            var longest = Double.NEGATIVE_INFINITY
            for (c in node.children) longest = max(c.branch + maxPath(c), longest)
            return longest
        }
        fun heights(node: Node, value: Double) {
            var h = value
            if (node !== root) h -= node.branch
            node.height = h
            for (c in node.children) heights(c, h)
        }
        heights(root, maxPath(root))
        val leaves = ArrayList<Node>()
        val internal = ArrayList<Node>()
        fun postorder(node: Node) {
            for (c in node.children) postorder(c)
            if (node.children.isEmpty()) leaves += node else internal += node
        }
        postorder(root)
        external = leaves
        sortedHeights = internal.map { it.height }.sorted().toDoubleArray()
    }

    /** `TreeClusters.getGroups`, mapped to taxa as `CompressedDoubleMatrix` maps them, with groups numbered compactly. */
    fun groups(count: Int): IntArray {
        val byExternal = IntArray(n)
        if (count == n) {
            for (t in 0 until n) byExternal[t] = t
        } else if (count != 1) {
            val limit = sortedHeights[(n - 1) - count]
            byExternal.fill(-1)
            var group = 0
            for (t in 0 until n) {
                if (byExternal[t] != -1) continue
                var node = external[t]
                while (node.parent != null && node.parent!!.height <= limit) node = node.parent!!
                fun assign(x: Node) {
                    if (x.children.isEmpty()) byExternal[external.indexOf(x)] = group
                    for (c in x.children) assign(c)
                }
                assign(node)
                group++
            }
        }
        val compact = HashMap<Int, Int>()
        for (t in 0 until n) compact.getOrPut(byExternal[t]) { compact.size }
        val result = IntArray(n)
        for (t in 0 until n) result[external[t].taxon] = compact.getValue(byExternal[t])
        return result
    }
}
