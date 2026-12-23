package net.maizegenetics.tassel.association

import kotlinx.coroutines.test.runTest
import net.maizegenetics.tassel.dataset.DataSet
import net.maizegenetics.tassel.distance.DistanceMatrix
import net.maizegenetics.tassel.distance.centeredIbs
import net.maizegenetics.tassel.filter.SiteFilter
import net.maizegenetics.tassel.filter.filterSites
import net.maizegenetics.tassel.genotype.Allele
import net.maizegenetics.tassel.genotype.Genotype
import net.maizegenetics.tassel.genotype.InMemoryGenotypeTable
import net.maizegenetics.tassel.genotype.Nucleotide
import net.maizegenetics.tassel.math.Cholesky
import net.maizegenetics.tassel.math.CholeskyResult
import net.maizegenetics.tassel.math.DenseMatrix
import net.maizegenetics.tassel.math.HouseholderQr
import net.maizegenetics.tassel.math.Triangular
import net.maizegenetics.tassel.phenotype.AttributeType
import net.maizegenetics.tassel.phenotype.FactorAttribute
import net.maizegenetics.tassel.phenotype.NumericAttribute
import net.maizegenetics.tassel.phenotype.PhenotypeTable
import net.maizegenetics.tassel.position.Chromosome
import net.maizegenetics.tassel.position.Position
import net.maizegenetics.tassel.position.PositionList
import net.maizegenetics.tassel.stats.fTestPValue
import net.maizegenetics.tassel.stats.mixed.KinshipIncidence
import net.maizegenetics.tassel.stats.mixed.MixedModelInputs
import net.maizegenetics.tassel.stats.mixed.NullMixedModel
import net.maizegenetics.tassel.stats.mixed.NullModelFit
import net.maizegenetics.tassel.stats.mixed.tassel5MinusTwoLogLikelihood
import net.maizegenetics.tassel.taxa.TaxaList
import net.maizegenetics.tassel.testing.goldenText
import kotlin.math.abs
import kotlin.math.max
import kotlin.random.Random
import kotlin.test.Test
import kotlin.test.assertContains
import kotlin.test.assertEquals
import kotlin.test.assertFailsWith
import kotlin.test.assertFalse
import kotlin.test.assertNull
import kotlin.test.assertTrue
import kotlin.test.fail

/**
 * The MLM kernel against independent computations: each marker's GLS fit of its kept rows from a Cholesky factor of
 * their own covariance (no eigenbasis, no indicator columns, no FWL), with P3D's variance components (tassel-6#197) or,
 * under EachMarker (#198), those of the kept rows' own null mixed model with the marker in `X` (its own
 * eigendecomposition, no indicators); failure without a GLM fallback, observation and taxon counts with replicated taxa,
 * TASSEL 5's `maxP` rule, the departures, results independent of the worker count, and the spec.
 */
class MlmTest {
    private suspend fun synthetic(): AssociationData =
        AssociationData.of(DataSet.of(MixedModelInputs.synthetic(), MixedModelInputs.syntheticTraits()))

    private fun assertClose(expected: Double, actual: Double, what: String, tolerance: Double = 1e-9) {
        val scale = max(abs(expected), 1e-300)
        assertTrue(abs(expected - actual) <= tolerance * scale, "$what: expected $expected, got $actual")
    }

    /** A copy of [kinship] with the (1, 0) entry replaced, which makes it indefinite when large. */
    private fun indefinite(kinship: DistanceMatrix): DistanceMatrix {
        val n = kinship.numberOfTaxa
        val lower = FloatArray(n * (n + 1) / 2)
        for (row in 0 until n) {
            for (column in 0..row) {
                lower[row * (row + 1) / 2 + column] =
                    kinship.distance(row, column)
            }
        }
        lower[1] = 5f
        return DistanceMatrix(kinship.taxa, lower)
    }

    /**
     * The GLS fit of [trait] at [marker] by hand: the kept rows (trait, covariate, and call present), `H_K` from the
     * kinship by name plus `delta I`, whitened by its Cholesky factor, and two QR fits (base, base plus marker).
     */
    private class HandFit(val f: Double, val df: Int, val errorDf: Int, val coefficients: DoubleArray, val r2: Double)

    private fun handFit(
        data: AssociationData,
        kinship: DistanceMatrix,
        trait: String,
        marker: Int,
        delta: Double,
        sigma2: Double,
        markerColumns: (Byte) -> DoubleArray,
        width: Int,
    ): HandFit {
        val phenotype = data.data.phenotype
        val index = data.traits.indexOf(trait)
        val kept = data.observations(index).filter {
            val g = data.data.genotypes.genotype(data.data.genotypeRow(it), marker)
            Genotype.firstAllele(g) != Allele.UNKNOWN && Genotype.secondAllele(g) != Allele.UNKNOWN
        }
        val n = kept.size
        val taxa = kept.map { kinship.taxa.indexOf(phenotype.taxon(it)) }
        val h = DenseMatrix(n, n)
        for (a in 0 until n) {
            for (b in 0 until n) {
                h[a, b] = kinship.distance(taxa[a], taxa[b]).toDouble() + if (a == b) delta else 0.0
            }
        }
        val lower = (Cholesky.of(h) as CholeskyResult.Success).factor.lower()
        val covariates = data.covariates.map { phenotype.attribute(it) as NumericAttribute }
        val p0 = 1 + covariates.size
        val x = DenseMatrix(n, p0 + width)
        for (i in 0 until n) {
            x[i, 0] = 1.0
            covariates.forEachIndexed { c, attribute -> x[i, 1 + c] = attribute.value(kept[i]) }
            val columns = markerColumns(data.data.genotypes.genotype(data.data.genotypeRow(kept[i]), marker))
            for (j in 0 until width) x[i, p0 + j] = columns[j]
        }
        val response = phenotype.attribute(trait) as NumericAttribute
        val y = DoubleArray(n) { response.value(kept[it]) }
        val mean = y.average()
        val centered = DoubleArray(n) { y[it] - mean }
        for (j in 0 until x.columns) {
            val column = x.columnCopy(j)
            Triangular.solveLower(lower, n, column)
            column.copyInto(x.data, j * n)
        }
        Triangular.solveLower(lower, n, y)
        Triangular.solveLower(lower, n, centered)
        fun rss(columns: Int): Pair<Double, DoubleArray> {
            val qr = HouseholderQr.of(DenseMatrix(n, columns, x.data.copyOf(n * columns)), pivot = false)
            val z = y.copyOf().also { qr.applyQt(it) }
            var sum = 0.0
            for (i in columns until n) sum += z[i] * z[i]
            return sum to qr.solve(y)
        }
        val (baseRss, _) = rss(p0)
        val (fullRss, coefficients) = rss(p0 + width)
        val ss = baseRss - fullRss
        return HandFit(
            ss / (width * sigma2),
            width,
            n - p0 - width,
            coefficients.copyOfRange(p0, p0 + width),
            ss / centered.sumOf { it * it },
        )
    }

    @Test
    fun aGenotypeTestIsTheGlsFitOfTheKeptRows() = runTest {
        val data = synthetic()
        val kinship = MixedModelInputs.syntheticKinship()
        val table = mlmTable(data, kinship, GenotypeMarkerSource.of(data.data))
        val positions = data.data.genotypes.positions
        // Every trait (both boundaries and an interior optimum), at markers with and without missing calls, the one that
        // drops most of its rows, and a three-class site.
        for (summary in table.mixedModels) {
            for (name in listOf("common_biallelic", "missing_calls", "mostly_missing", "rare_het", "multiallelic")) {
                val marker = (0 until positions.size).first { positions[it].name == name }
                val record = table.records.first { it.trait == summary.trait && it.markerIndex == marker }
                val effects = table.effects.filter { it.trait == summary.trait && it.markerIndex == marker }.toList()
                val labels = effects.map { it.allele }
                val hand = handFit(data, kinship, summary.trait, marker, summary.delta, summary.geneticVariance, { g ->
                    val label = Nucleotide.iupac(g).toString()
                    DoubleArray(labels.size - 1) { if (labels[it] == label) 1.0 else 0.0 }
                }, labels.size - 1)
                val what = "${summary.trait} $name"
                assertEquals(hand.df.toDouble(), record.numeratorDf, "$what df")
                assertEquals(hand.errorDf.toDouble(), record.denominatorDf, "$what error df")
                assertClose(hand.f, record.statistic, "$what F", 1e-8)
                assertClose(fTestPValue(hand.f, hand.df.toDouble(), hand.errorDf.toDouble()), record.p, "$what p", 1e-7)
                assertClose(hand.r2, record.rSquared, "$what MarkerR2", 1e-8)
                hand.coefficients.forEachIndexed { cls, b -> assertClose(b, effects[cls].estimate, "$what $cls", 1e-7) }
                assertEquals(0.0, effects.last().estimate, "$what reference class")
            }
        }
    }

    @Test
    fun anAdditiveTestIsTheGlsFitOfTheAlleleCount() = runTest {
        val data = synthetic()
        val kinship = MixedModelInputs.syntheticKinship()
        val options =
            MlmOptions(marker = MarkerOptions(encoding = MarkerEncoding.additive, classOrder = ClassOrder.Mlm))
        val table = mlmTable(data, kinship, GenotypeMarkerSource.of(data.data), options)
        val positions = data.data.genotypes.positions
        for (summary in table.mixedModels) {
            for (name in listOf("common_biallelic", "missing_calls", "rare_homozygote")) {
                val marker = (0 until positions.size).first { positions[it].name == name }
                val record = table.records.first { it.trait == summary.trait && it.markerIndex == marker }
                assertEquals(AssociationTestKind.Additive, record.test)
                val allele = record.effectAllele
                val hand = handFit(data, kinship, summary.trait, marker, summary.delta, summary.geneticVariance, { g ->
                    val copies = listOf(Genotype.firstAllele(g), Genotype.secondAllele(g))
                        .count { Nucleotide.alleleString(it) == allele }
                    doubleArrayOf(copies.toDouble())
                }, 1)
                val what = "${summary.trait} $name additive"
                assertClose(hand.f, record.statistic, "$what F", 1e-8)
                assertClose(hand.coefficients[0], record.effect, "$what effect", 1e-7)
                // A 1-df Wald F is the squared ratio of the estimate to its standard error.
                assertClose(record.statistic, (record.effect / record.standardError).let { it * it }, "$what SE", 1e-8)
                assertTrue(record.ciLower < record.effect && record.effect < record.ciUpper, "$what interval")
            }
        }
    }

    @Test
    fun aFailedNullModelGivesFailedRecordsAndNeverAGlm() = runTest {
        val data = synthetic()
        val table = mlmTable(data, indefinite(MixedModelInputs.syntheticKinship()), GenotypeMarkerSource.of(data.data))
        val markers = data.data.genotypes.numberOfSites
        assertEquals(data.traits.size.toLong() * markers, table.summary.failed)
        assertEquals(0L, table.summary.tested)
        for (record in table.records) {
            assertEquals(AssociationStatus.Failed, record.status)
            assertContains(record.message, "kinship matrix is not usable")
            assertContains(record.message, "kinshipTolerance")
            assertTrue(record.statistic.isNaN() && record.p.isNaN() && record.effect.isNaN(), record.toString())
            assertEquals(VarianceEstimation.P3d, record.varianceEstimation)
        }
        assertEquals(0, table.effectCount)
        assertTrue(table.mixedModels.all { it.failure != null && it.residuals.isEmpty() })
        // The TASSEL 5-compatible report has nothing to say about a failed fit; the modern one names the reason.
        assertEquals(1, buildString { table.writeMlmStatistics(this) }.trim().lines().size)
        assertContains(buildString { table.writeModernStatistics(this) }, "failed\t\tnull model failed")
        assertTrue(table.mlmResiduals().isEmpty())
    }

    /**
     * A default `mlm` on the tutorial refuses `mdp_kinship.txt` as indefinite for every trait (tassel-6#277). The
     * warning and every marker's `message` cell are the same on every platform, the numbers spelled as Java writes
     * them. Kotlin/Wasm's own spelling of the EarHT threshold is -0.00002367104775898303 (tassel-6#306).
     */
    @Test
    fun theTutorialKinshipFailsWithTheSameWarningOnEveryPlatform() = runTest {
        val inputs = MixedModelInputs
        val genotypes = inputs.chr9and10()
        val table = mlmOperation.run(
            DataSet.of(genotypes, inputs.traits(), inputs.tutorialKinship()),
            mlmOperation.bind(emptyMap()),
        )
        fun reason(smallest: String, threshold: String) =
            "null model failed: the kinship matrix is not usable: the matrix is not positive semidefinite; " +
                "its smallest eigenvalue $smallest is below $threshold " +
                "(a looser kinshipTolerance accepts an indefinite kinship, as TASSEL 5 does)"
        val reasons = mapOf(
            "EarHT" to reason("-0.12817068902391057", "-2.367104775898303E-5"),
            "dpoll" to reason("-0.12682938968851268", "-2.366169316382724E-5"),
            "EarDia" to reason("-0.11489298037115486", "-2.3547471094250666E-5"),
        )
        assertEquals(reasons.map { (trait, reason) -> "mlm: $trait: $reason" }, table.warnings)
        val modern = buildString { table.writeModernStatistics(this) }.lines()
        val header = modern.first { it.startsWith("trait\t") }.split('\t')
        val rows = modern.drop(modern.indexOf(header.joinToString("\t")) + 1).filter { it.isNotEmpty() }
        val messages = rows.map { it.split('\t') }.groupBy({ it[0] }, { it[header.indexOf("message")] })
        assertEquals(reasons.keys, messages.keys)
        for ((trait, reason) in reasons) {
            assertEquals(listOf(reason), messages.getValue(trait).distinct(), trait)
            assertEquals(genotypes.numberOfSites, messages.getValue(trait).size, trait)
        }
    }

    @Test
    fun observationsWithoutAKinshipRowAreLeftOutAndCounted() = runTest {
        val data = synthetic()
        val kinship = MixedModelInputs.syntheticKinship()
        val first30 = kinship.subset((1..30).map { "S" + it.toString().padStart(2, '0') }).matrix
        val table = mlmTable(data, first30, GenotypeMarkerSource.of(data.data))
        for ((index, summary) in table.mixedModels.withIndex()) {
            val outside = data.observations(index).count {
                data.data.phenotype.taxon(it).drop(1).toInt() > 30
            }
            assertEquals(outside, summary.notInKinship, summary.trait)
            assertEquals(data.observations(index).size - outside, summary.observations, summary.trait)
            assertEquals(outside, table.provenance.excludedObservations["${summary.trait}.kinship"], summary.trait)
        }
        // y_upper is NA for S04 alone, so a kinship of S04 leaves it nothing: it fails, and says why.
        val alone = mlmTable(data, kinship.subset(listOf("S04")).matrix, GenotypeMarkerSource.of(data.data))
        val upper = alone.mixedModels.first { it.trait == "y_upper" }
        assertEquals(0, upper.observations)
        assertContains(upper.failure.orEmpty(), "no residual degrees of freedom")
    }

    @Test
    fun replicatedTaxaCountObservationsAndTaxa() = runTest {
        val genotypes = filterSites(MixedModelInputs.chr9and10(), SiteFilter(minMaf = 0.05))
        val data = AssociationData.of(DataSet.of(genotypes, MixedModelInputs.replicates()))
        val kinship = MixedModelInputs.tutorialKinship()
        val table = mlmTable(data, kinship, GenotypeMarkerSource.of(data.data))
        val phenotype = data.data.phenotype
        val set = data.observations(0).filter { kinship.taxa.indexOf(phenotype.taxon(it)) >= 0 }
        val summary = table.mixedModels.single()
        assertEquals(set.size, summary.observations)
        assertEquals(set.map { phenotype.taxon(it) }.distinct().size, summary.taxa)
        assertTrue(summary.taxa < summary.observations, "the trait has replicated taxa")
        var replicated = 0
        for (record in table.records) {
            if (record.status != AssociationStatus.Ok) continue
            val called = set.filter {
                val g = data.data.genotypes.genotype(data.data.genotypeRow(it), record.markerIndex)
                Genotype.firstAllele(g) != Allele.UNKNOWN && Genotype.secondAllele(g) != Allele.UNKNOWN
            }
            assertEquals(called.size, record.observations, record.marker)
            assertEquals(called.map { phenotype.taxon(it) }.distinct().size, record.taxa, record.marker)
            if (record.taxa < record.observations) replicated++
        }
        assertTrue(replicated > 0)
    }

    @Test
    fun maxPKeepsMarkersWithNoP() = runTest {
        val data = synthetic()
        val kinship = MixedModelInputs.syntheticKinship()
        val all = mlmTable(data, kinship, GenotypeMarkerSource.of(data.data))
        val kept = mlmTable(data, kinship, GenotypeMarkerSource.of(data.data), MlmOptions(maxP = 0.05))
        val expected = all.records.filter { it.test == AssociationTestKind.Genotype && !(it.p > 0.05) }
            .map { it.trait to it.marker }.toList()
        val actual = kept.records.filter {
            it.test == AssociationTestKind.Genotype
        }.map { it.trait to it.marker }.toList()
        assertEquals(expected, actual)
        assertTrue(actual.any { it.second == "monomorphic" }, "a marker with no p is kept")
        assertEquals(all.summary, kept.summary, "the counts cover every record")
        // Every trait keeps its None row.
        val lines = buildString { kept.writeMlmStatistics(this) }.lines()
        assertEquals(data.traits, lines.filter { "\tNone\t" in it }.map { it.substringBefore('\t') })
    }

    @Test
    fun everyDroppedRowStrategyIsUsedAndAgrees() = runTest {
        val data = synthetic()
        val kinship = MixedModelInputs.syntheticKinship()
        val stats = MlmStats()
        val collector = AssociationCollector(traits = data.traits)
        mlm(data, kinship, GenotypeMarkerSource.of(data.data), MlmOptions(), collector, stats = stats)
        assertTrue(stats.fullSet > 0 && stats.indicators > 0 && stats.patterns > 0, "every basis is used")
        val auto = collector.finish(AnalysisProvenance("mlm"))
        for (rows in listOf(MlmDroppedRows.Indicators, MlmDroppedRows.PatternDecomposition)) {
            val other = mlmTable(
                data,
                kinship,
                GenotypeMarkerSource.of(data.data),
                tuning = MlmTuning(droppedRows = rows, patternCacheDoubles = 0),
            )
            assertEquals(auto.size, other.size)
            for (i in 0 until auto.size) {
                val a = auto[i]
                val b = other[i]
                assertEquals(a.denominatorDf, b.denominatorDf, "$rows ${a.marker}")
                if (!a.statistic.isNaN()) assertClose(a.statistic, b.statistic, "$rows ${a.trait} ${a.marker}", 1e-9)
            }
        }
    }

    @Test
    fun theNullRowAndResidualsComeFromTheNullModel() = runTest {
        val data = synthetic()
        val table = mlmTable(data, MixedModelInputs.syntheticKinship(), GenotypeMarkerSource.of(data.data))
        for (summary in table.mixedModels) {
            // c1 and the intercept: q = 2, one observation less for c1's NA (S21).
            assertEquals(2, summary.rank)
            assertEquals(summary.observations - 2, summary.residualDf)
            assertEquals(summary.observations, summary.residuals.size)
            assertEquals(summary.residualTaxa.size, summary.residuals.size)
            assertTrue(summary.residuals.all { it.isFinite() })
        }
        val modern = buildString { table.writeModernStatistics(this) }
        assertContains(modern, "#schema=association/3")
        assertContains(modern, "##kinship=taxa=40")
        val header = modern.lines().first { it.startsWith("trait\t") }.split('\t')
        val upper = modern.lines().first { it.startsWith("y_upper\t") }.split('\t')
        assertEquals("boundary-high", upper[header.indexOf("flags")])
        assertEquals("p3d", upper[header.indexOf("variance_estimation")])
        assertClose(table.mixedModels[0].logLikelihood, upper[header.indexOf("log_likelihood")].toDouble(), "lnL")
    }

    /**
     * Departure M1 (`errordf`) by TASSEL 5's own numbers: under P3D every marker row's printed `p` is `F` on `df` and
     * `n - (q + df)` degrees of freedom, where `n` is the observation count TASSEL 5 prints as `errordf` and `q` counts
     * the base columns. That is the df this port prints; TASSEL 5's `None` row prints `n - (q - 1)`, this port `n - q`.
     * Under EachMarker TASSEL 5 prints `n - (q + df - 1)` and computes `p` on one fewer ([eachMarkerErrordfIsOneAboveTheDfTassel5sPUses]).
     */
    @Test
    fun errordfIsTheDfTassel5sOwnPValueUses() = runTest {
        val files = listOf(
            "mlm-p3d/mdp_kinship.q" to 3,
            "mlm-p3d/mdp_kinship.noq" to 1,
            "mlm-p3d/centered_ibs.q" to 3,
            "mlm-p3d/centered_ibs.noq" to 1,
            "mlm-replicates/p3d" to 2,
            "mlm-synthetic/kinship.p3d" to 2,
            "mlm-synthetic/kinship_singular.p3d" to 2,
            "mlm-compressed/mdp_kinship.q.optimum" to 3,
            "mlm-compressed/centered_ibs.q.optimum" to 3,
            "mlm-compressed/mdp_kinship.q.custom3" to 3,
        )
        for ((label, q) in files) {
            assertEquals(setOf("errordf"), MlmDepartures.columns("M1", "$label.stats.full.txt"))
            val lines = goldenText("golden/$label.stats.full.txt").trim().lines().map { it.split('\t') }
            val header = lines[0]
            fun cell(row: List<String>, name: String) = row[header.indexOf(name)]
            var checked = 0
            for (row in lines.drop(1)) {
                val printed = cell(row, "errordf").toDouble().toInt()
                if (cell(row, "Marker") == "None") continue
                val df = cell(row, "df").toInt()
                val p = cell(row, "p").toDouble()
                if (df == 0 || p.isNaN()) continue
                val corrected = printed - q - df
                assertClose(p, fTestPValue(cell(row, "F").toDouble(), df.toDouble(), corrected.toDouble()), label, 1e-9)
                checked++
            }
            assertTrue(checked > 0, label)
        }
    }

    @Test
    fun eachMarkerErrordfIsOneAboveTheDfTassel5sPUses() = runTest {
        val files = listOf(
            "mlm-each-marker/mdp_kinship.q",
            "mlm-each-marker/centered_ibs.noq",
            "mlm-replicates/each-marker",
            "mlm-synthetic/kinship.each-marker",
            "mlm-synthetic/kinship_singular.each-marker",
        )
        for (label in files) {
            assertEquals(setOf("errordf"), MlmDepartures.columns("M1", "$label.stats.full.txt"))
            val lines = goldenText("golden/$label.stats.full.txt").trim().lines().map { it.split('\t') }
            val header = lines[0]
            fun cell(row: List<String>, name: String) = row[header.indexOf(name)]
            var checked = 0
            for (row in lines.drop(1)) {
                if (cell(row, "Marker") == "None") continue
                val df = cell(row, "df").toInt()
                val p = cell(row, "p").toDouble()
                if (df == 0 || p.isNaN()) continue
                val corrected = cell(row, "errordf").toDouble() - 1
                assertClose(p, fTestPValue(cell(row, "F").toDouble(), df.toDouble(), corrected), label, 1e-9)
                checked++
            }
            assertTrue(checked > 0, label)
        }
    }

    /**
     * Departure M2 by TASSEL 5's own numbers: every cell the rule sets aside is a marker with no column on its kept rows
     * (df 0), where TASSEL 5 prints rounding noise as `MarkerR2`, and this port prints 0.
     */
    @Test
    fun eachMarkerMarkerR2OfAMarkerWithNoColumnIsNoise() = runTest {
        val rules = mapOf(
            "mlm-replicates/each-marker" to "PZA02111.1",
            "mlm-synthetic/kinship.each-marker" to "monomorphic",
            "mlm-synthetic/kinship_singular.each-marker" to "monomorphic",
        )
        for ((label, marker) in rules) {
            assertEquals(setOf("MarkerR2"), MlmDepartures.columns("M2", "$label.stats.full.txt"))
            val lines = goldenText("golden/$label.stats.full.txt").trim().lines().map { it.split('\t') }
            val header = lines[0]
            val rows = lines.filter { it[header.indexOf("Marker")] == marker }
            assertTrue(rows.isNotEmpty(), label)
            for (row in rows) {
                assertEquals("0", row[header.indexOf("df")], "$label $marker")
                assertTrue(abs(row[header.indexOf("MarkerR2")].toDouble()) < 1e-26, "$label $marker")
            }
        }
        val data = synthetic()
        val options = MlmOptions(varianceEstimation = VarianceEstimation.EachMarker)
        val table = mlmTable(data, MixedModelInputs.syntheticKinship(), GenotypeMarkerSource.of(data.data), options)
        val monomorphic = table.records.filter { it.marker == "monomorphic" }.toList()
        assertEquals(data.traits.size, monomorphic.size)
        assertTrue(
            monomorphic.all {
                it.rSquared == 0.0 &&
                    it.numeratorDf == 0.0 &&
                    it.skipReason == SkipReason.Monomorphic
            },
        )
    }

    /**
     * EachMarker against the kept rows' own null mixed model with the marker in `X`: [NullMixedModel.fit] on their
     * response, intercept, covariate, and marker columns, with its own decomposition of their kinship, then the GLS
     * fit by hand at its `delta` and `sigma_g^2`. Every trait (both `h^2` boundaries and an interior optimum), at markers
     * with and without missing calls, the one that drops most of its rows, and a three-class site.
     */
    @Test
    fun eachMarkerIsTheKeptRowsOwnRemlFitWithTheMarker() = runTest {
        val data = synthetic()
        val kinship = MixedModelInputs.syntheticKinship()
        val options = MlmOptions(varianceEstimation = VarianceEstimation.EachMarker)
        val table = mlmTable(data, kinship, GenotypeMarkerSource.of(data.data), options)
        val phenotype = data.data.phenotype
        val positions = data.data.genotypes.positions
        val covariates = data.covariates.map { phenotype.attribute(it) as NumericAttribute }
        for ((index, summary) in table.mixedModels.withIndex()) {
            val response = phenotype.attribute(summary.trait) as NumericAttribute
            for (name in listOf("common_biallelic", "missing_calls", "mostly_missing", "rare_het", "multiallelic")) {
                val marker = (0 until positions.size).first { positions[it].name == name }
                val record = table.records.first { it.trait == summary.trait && it.markerIndex == marker }
                val effects = table.effects.filter { it.trait == summary.trait && it.markerIndex == marker }.toList()
                val labels = effects.map { it.allele }
                val width = labels.size - 1
                val columns = { g: Byte ->
                    val label = Nucleotide.iupac(g).toString()
                    DoubleArray(width) { if (labels[it] == label) 1.0 else 0.0 }
                }
                val kept = data.observations(index).filter {
                    val g = data.data.genotypes.genotype(data.data.genotypeRow(it), marker)
                    Genotype.firstAllele(g) != Allele.UNKNOWN && Genotype.secondAllele(g) != Allele.UNKNOWN
                }
                val x = DenseMatrix(kept.size, 1 + covariates.size + width)
                kept.forEachIndexed { i, observation ->
                    x[i, 0] = 1.0
                    covariates.forEachIndexed { c, attribute -> x[i, 1 + c] = attribute.value(observation) }
                    val g = data.data.genotypes.genotype(data.data.genotypeRow(observation), marker)
                    columns(g).forEachIndexed { j, v -> x[i, 1 + covariates.size + j] = v }
                }
                val y = DoubleArray(kept.size) { response.value(kept[it]) }
                val incidence = KinshipIncidence.of(kinship, kept.map { phenotype.taxon(it) })
                val own = (NullMixedModel.fit(y, x, incidence) as NullModelFit.Success).model
                val what = "${summary.trait} $name"
                assertEquals(VarianceEstimation.EachMarker, record.varianceEstimation, what)
                assertClose(own.geneticVariance, record.geneticVariance, "$what genetic variance", 1e-7)
                assertClose(own.residualVariance, record.residualVariance, "$what residual variance", 1e-7)
                assertClose(own.heritability, record.heritability, "$what h2", 1e-7)
                assertClose(own.logLikelihood, record.logLikelihood, "$what lnL", 1e-9)
                assertEquals(own.flags.joinToString(",") { it.label }, record.flags, what)
                val hand = handFit(data, kinship, summary.trait, marker, own.delta, own.geneticVariance, columns, width)
                assertEquals(hand.df.toDouble(), record.numeratorDf, "$what df")
                assertEquals(hand.errorDf.toDouble(), record.denominatorDf, "$what error df")
                assertClose(hand.f, record.statistic, "$what F", 1e-7)
                assertClose(fTestPValue(hand.f, hand.df.toDouble(), hand.errorDf.toDouble()), record.p, "$what p", 1e-6)
                assertClose(hand.r2, record.rSquared, "$what MarkerR2", 1e-7)
                hand.coefficients.forEachIndexed { cls, b -> assertClose(b, effects[cls].estimate, "$what $cls", 1e-6) }
                // TASSEL 5's -2LnLikelihood of the marker's model, as the compatible report derives it.
                assertClose(
                    own.tassel5MinusTwoLogLikelihood,
                    tassel5MinusTwoLogLikelihood(record.logLikelihood, record.denominatorDf.toInt()),
                    "$what -2lnL",
                    1e-9,
                )
            }
        }
    }

    @Test
    fun eachMarkerUsesBothSearchPathsAndTheyAgree() = runTest {
        val (data, kinship) = randomMlmDesign(31)
        val options = MlmOptions(varianceEstimation = VarianceEstimation.EachMarker)
        val stats = MlmStats()
        val collector = AssociationCollector(traits = data.traits)
        mlm(data, kinship, GenotypeMarkerSource.of(data.data), options, collector, stats = stats)
        assertTrue(stats.reestimatedOnPattern > 0, "some searches run on a kept-row decomposition")
        assertTrue(stats.reestimated > stats.reestimatedOnPattern, "some run with indicators")
        val auto = collector.finish(AnalysisProvenance("mlm"))
        assertTrue(
            auto.records.any {
                it.status == AssociationStatus.Ok && it.observations < data.observations(0).size
            },
        )
        for (rows in listOf(MlmDroppedRows.Indicators, MlmDroppedRows.PatternDecomposition)) {
            val tuning = MlmTuning(droppedRows = rows, patternCacheDoubles = 0)
            val other = mlmTable(data, kinship, GenotypeMarkerSource.of(data.data), options, tuning = tuning)
            assertEquals(auto.size, other.size)
            for (i in 0 until auto.size) {
                val a = auto[i]
                val b = other[i]
                val what = "$rows ${a.trait} ${a.marker}"
                assertEquals(a.status, b.status, what)
                assertEquals(a.denominatorDf, b.denominatorDf, what)
                if (!a.statistic.isNaN()) assertClose(a.statistic, b.statistic, "$what F", 1e-7)
                if (!a.geneticVariance.isNaN()) assertClose(a.geneticVariance, b.geneticVariance, "$what var", 1e-7)
            }
        }
    }

    /**
     * A marker whose classes are a factor's levels has no column of its own: `NotEstimable` under both methods (TASSEL 5
     * inverts a singular matrix under P3D and drops the marker without a row under EachMarker), and absent from the
     * compatible report, as TASSEL 5's EachMarker leaves it.
     */
    @Test
    fun aMarkerAliasedWithAFactorIsNotEstimable() = runTest {
        val random = Random(5)
        val taxa = 40
        val names = (0 until taxa).map { "t$it" }
        val levels = IntArray(taxa) { it % 2 }
        val genotypes = InMemoryGenotypeTable.of(
            TaxaList.of(names),
            PositionList((0 until 2).map { Position(Chromosome.of(1), (it + 1) * 10, "s$it") }),
        ) { taxon, site ->
            Nucleotide.genotype(
                if (site ==
                    0
                ) {
                    listOf("AA", "CC")[levels[taxon]]
                } else {
                    listOf("GG", "GT", "TT").random(random)
                },
            )
        }
        val phenotype = PhenotypeTable(
            listOf(
                PhenotypeTable.taxa(names),
                NumericAttribute(
                    "y",
                    AttributeType.data,
                    FloatArray(taxa) {
                        (levels[it] + random.nextGaussian()).toFloat()
                    },
                ),
                FactorAttribute("f", levels, listOf("a", "b")),
            ),
        )
        // randomGlmDesign names its taxa t0, t1, ... as here, so its genotypes give a kinship for these taxa.
        val (_, kinship) = randomMlmDesign(6, taxa = taxa, markers = 60)
        val data = AssociationData.of(DataSet.of(genotypes, phenotype))
        for (method in listOf(VarianceEstimation.P3d, VarianceEstimation.EachMarker)) {
            val table = mlmTable(
                data,
                kinship,
                GenotypeMarkerSource.of(data.data),
                MlmOptions(varianceEstimation = method),
            )
            val aliased = table.records.single { it.marker == "s0" }
            assertEquals(SkipReason.NotEstimable, aliased.skipReason, "$method")
            assertEquals(AssociationStatus.Ok, table.records.first { it.marker == "s1" }.status, "$method")
            val report = buildString { table.writeMlmStatistics(this) }
            assertFalse("\ts0\t" in report, "$method: TASSEL 5 prints no row for it")
        }
    }

    @Test
    fun anyNumberOfWorkersGivesTheSameBytes() = runTest {
        val (data, kinship) = randomMlmDesign(17, taxa = 70, markers = 60)
        for (method in listOf(VarianceEstimation.P3d, VarianceEstimation.EachMarker)) {
            suspend fun run(workers: Int, blockSize: Int): List<String> {
                val table = mlmTable(
                    data,
                    kinship,
                    GenotypeMarkerSource.of(data.data),
                    MlmOptions(varianceEstimation = method, blockSize = blockSize),
                    tuning = MlmTuning(patternCacheDoubles = 2_000L * workers, rotationDoubles = 700L),
                    workers = workers,
                )
                return table.records.map { it.toString() }.toList() + table.effects.map { it.toString() }
            }
            val one = run(1, 20)
            for ((workers, blockSize) in listOf(2 to 20, 3 to 7, 8 to 1, 16 to 60)) {
                assertEquals(one, run(workers, blockSize), "$method: workers $workers, block size $blockSize")
            }
        }
    }

    @Test
    fun theAutoRuleForEachMarkerDependsOnTheDroppedRowsAlone() {
        // A few dropped rows cost little as indicators; many cost more than decomposing the kept rows once.
        for (n in listOf(40, 281, 1000, 5000)) {
            assertFalse(eachMarkerPrefersPattern(n, 1, 3), "n = $n, one dropped row")
            assertTrue(eachMarkerPrefersPattern(n, n / 2, 3), "n = $n, half dropped")
            val switch = (1 until n).first { eachMarkerPrefersPattern(n, it, 3) }
            assertTrue((switch until n).all { eachMarkerPrefersPattern(n, it, 3) }, "n = $n: one switch point")
        }
    }

    @Test
    fun theSpecKeepsTassel5sFlagNamesAndDefaults() {
        assertEquals("mlm", mlmOperation.id)
        assertEquals("MLMPlugin", mlmOperation.legacyPlugin)
        assertEquals(DataSet::class, mlmOperation.inputType)
        val legacy = mapOf(
            "varianceEstimation" to "mlmVarCompEst",
            "compression" to "mlmCompressionLevel",
            "customCompression" to "mlmCustomCompression",
            "maxP" to "mlmMaxP",
            "outputFile" to "mlmOutputFile",
        )
        legacy.forEach { (name, tassel5) -> assertEquals(name, mlmOperation.parameterByLegacyName(tassel5)?.name) }
        assertEquals(MlmVarianceEstimation.P3D, mlmOperation.parameter("varianceEstimation")?.default)
        assertEquals(MlmCompressionLevel.None, mlmOperation.parameter("compression")?.default)
        assertEquals(MarkerEncoding.genotype, mlmOperation.parameter("encoding")?.default)
        assertEquals(1.0, mlmOperation.parameter("maxP")?.default)
        assertNull(mlmOperation.parameter("minClassSize"), "TASSEL 5's MLM has no class-size filter")
    }

    @Test
    fun runningTheSpecIsTheSameAsCallingTheKernel() = runTest {
        val kinship = MixedModelInputs.syntheticKinship()
        val set = DataSet.of(MixedModelInputs.synthetic(), MixedModelInputs.syntheticTraits(), kinship)
        val viaSpec = mlmOperation.run(set, mlmOperation.bind(mapOf("maxP" to 0.5)))
        val data = synthetic()
        val direct = mlmTable(data, kinship, GenotypeMarkerSource.of(data.data), MlmOptions(maxP = 0.5))
        assertEquals(direct.records.map { it.statistic }.toList(), viaSpec.records.map { it.statistic }.toList())
        assertEquals("mlm", viaSpec.provenance.operation)
        assertEquals("0.5", viaSpec.provenance.parameters["maxP"])
        // The default, in Java's spelling on every platform; Kotlin/Wasm's own is 0.000001 (tassel-6#303).
        assertEquals("1.0E-6", viaSpec.provenance.parameters["kinshipTolerance"])
        assertEquals(3, viaSpec.mixedModels.size)
        val eachMarker = mlmOperation.run(
            set,
            mlmOperation.bind(mapOf("varianceEstimation" to MlmVarianceEstimation.EachMarker)),
        )
        val options = MlmOptions(varianceEstimation = VarianceEstimation.EachMarker)
        val reestimated = mlmTable(data, kinship, GenotypeMarkerSource.of(data.data), options)
        assertEquals(
            reestimated.records.map {
                it.toString()
            }.toList(),
            eachMarker.records.map { it.toString() }.toList(),
        )
        assertContains(eachMarker.provenance.model, "variance=eachmarker")
        val modern = buildString { eachMarker.writeModernStatistics(this) }
        val header = modern.lines().first { it.startsWith("trait\t") }.split('\t')
        val rows = modern.lines().filter { it.startsWith("y_mid\t") }.map { it.split('\t') }
        assertTrue(rows.all { it[header.indexOf("variance_estimation")] == "eachmarker" })
        // Each marker carries its own estimates.
        assertTrue(rows.map { it[header.indexOf("log_likelihood")] }.distinct().size > 1)
    }

    @Test
    fun theSpecRefusesWhatLaterTasksPort() = runTest {
        val kinship = MixedModelInputs.syntheticKinship()
        val set = DataSet.of(MixedModelInputs.synthetic(), MixedModelInputs.syntheticTraits(), kinship)
        suspend fun message(input: DataSet = set, vararg values: Pair<String, Any?>) =
            assertFailsWith<IllegalArgumentException> {
                mlmOperation.run(input, mlmOperation.bind(mapOf(*values)))
            }.message.orEmpty()
        assertContains(message(values = arrayOf("encoding" to MarkerEncoding.dosage)), "dosage")
        val noKinship = DataSet.of(MixedModelInputs.synthetic(), MixedModelInputs.syntheticTraits())
        assertContains(message(noKinship), "exactly one kinship")
        // The tutorial kinship is indefinite: refused by default, fit when the tolerance is loosened.
        val tutorial = DataSet.of(
            filterSites(MixedModelInputs.chr9and10(), SiteFilter(minMaf = 0.45)),
            MixedModelInputs.traits(),
            MixedModelInputs.tutorialKinship(),
        )
        val strict = mlmOperation.run(tutorial, mlmOperation.bind())
        assertTrue(strict.records.all { it.status == AssociationStatus.Failed })
        val loose = mlmOperation.run(tutorial, mlmOperation.bind(mapOf("kinshipTolerance" to 1e-2)))
        assertTrue(loose.records.any { it.status == AssociationStatus.Ok })
        assertTrue(loose.records.first().flags.contains("indefinite-kinship"))
        if (loose.mixedModels.any { it.failure != null }) fail("a loosened tolerance fits every trait")
    }

    @Test
    fun theOptionsCheckTheirArguments() {
        assertFailsWith<IllegalArgumentException> { MlmOptions(varianceEstimation = VarianceEstimation.None) }
        assertFailsWith<IllegalArgumentException> { MlmOptions(maxP = 2.0) }
        assertFailsWith<IllegalArgumentException> {
            MlmOptions(marker = MarkerOptions(encoding = MarkerEncoding.dosage))
        }
        assertFailsWith<IllegalArgumentException> { MlmTuning(rotationDoubles = 0) }
        assertEquals(ClassOrder.Mlm, MlmOptions().marker.classOrder)
    }
}

/** [randomGlmDesign] as association data, with a Centered IBS kinship of its own genotypes for MLM. */
internal suspend fun randomMlmDesign(
    seed: Int,
    taxa: Int = 90,
    markers: Int = 70,
    missingRate: Double = 0.06,
): Pair<AssociationData, DistanceMatrix> {
    val input = randomGlmDesign(seed, taxa, markers, missingRate)
    val data = AssociationData.of(input)
    return data to centeredIbs(data.data.genotypes)
}
