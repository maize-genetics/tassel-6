package net.maizegenetics.tassel.association

import kotlinx.coroutines.test.runTest
import net.maizegenetics.tassel.dataset.DataSet
import net.maizegenetics.tassel.distance.DistanceMatrix
import net.maizegenetics.tassel.stats.ChiSquaredDistribution
import net.maizegenetics.tassel.stats.mixed.MixedModelInputs
import net.maizegenetics.tassel.testing.GoldenManifest
import net.maizegenetics.tassel.testing.OracleManifest
import net.maizegenetics.tassel.testing.TestData
import net.maizegenetics.tassel.testing.Tolerance
import kotlin.math.abs
import kotlin.math.log10
import kotlin.math.max
import kotlin.math.pow
import kotlin.math.sqrt
import kotlin.test.Test
import kotlin.test.assertEquals
import kotlin.test.assertFalse
import kotlin.test.assertTrue
import kotlin.test.fail
import kotlin.time.Duration.Companion.minutes

/**
 * TASSEL 6's additive GLM, P3D MLM, and EachMarker MLM against PLINK 2 `--glm`, GCTA `--mlma`, and GEMMA `-lmm 1` on
 * the same inputs (#205, ADR-0029 kind 2): the fixtures in `testdata/oracle/tools/`, written by
 * `scripts/oracle/generate-oracles.sh --tools`. Each fixture's `[tools-*]` MANIFEST section holds the tolerances (a
 * tool output's on log10 p, `column.*` on the rest) and a `mismatch.*` note for every way TASSEL 6 and the tool differ.
 * A comparison may only rely on a note that exists, and every note of the kinds it compares must be relied on, so a
 * difference is never absorbed by a tolerance without an explanation, and an explanation never outlives its cause.
 *
 * A tool prints a number to a fixed precision, so the number stands for an interval ([Printed]); a tolerance bounds
 * TASSEL 6's distance from that interval. Effects are aligned by allele name: the tools report the converter's A1 (the
 * fixture's `sites.tsv`), TASSEL 6 its minor allele among each trait's observations.
 */
class ExternalToolOracleTest {
    private companion object {
        /** The tutorial runs test about 400 markers for 3 traits; EachMarker fits REML at every one. */
        val HEAVY = 10.minutes
        val ADDITIVE = MarkerOptions(encoding = MarkerEncoding.additive)
        val MLM_ADDITIVE = MarkerOptions(encoding = MarkerEncoding.additive, classOrder = ClassOrder.Mlm)
        val CHI_SQUARE_1 = ChiSquaredDistribution(1.0)
    }

    private val inputs = MixedModelInputs

    @Test
    fun glmTutorialMatchesPlink2() = runTest(timeout = HEAVY) {
        val dataSet = DataSet.of(inputs.chr9and10(), inputs.traits(), inputs.structure())
        glmAgainstPlink2("glm-tutorial", AssociationData.of(dataSet, inputs.tutorialSpec))
    }

    @Test
    fun glmSyntheticMatchesPlink2() = runTest {
        val data = AssociationData.of(
            DataSet.of(inputs.synthetic(), inputs.phenotype("association/glm_synthetic_traits.txt")),
        )
        glmAgainstPlink2("glm-synthetic", data)
    }

    @Test
    fun p3dTutorialMatchesGcta() = runTest(timeout = HEAVY) {
        p3dAgainstGcta("mlm-tutorial", tutorialMlm(), inputs.centeredIbs())
    }

    @Test
    fun p3dSyntheticMatchesGcta() = runTest {
        p3dAgainstGcta("mlm-synthetic", syntheticMlm(), inputs.syntheticKinship())
    }

    @Test
    fun eachMarkerTutorialMatchesGemma() = runTest(timeout = HEAVY) {
        eachMarkerAgainstGemma("mlm-tutorial", tutorialMlm(), inputs.centeredIbs())
    }

    @Test
    fun eachMarkerSyntheticMatchesGemma() = runTest {
        eachMarkerAgainstGemma("mlm-synthetic", syntheticMlm(), inputs.syntheticKinship())
    }

    private suspend fun tutorialMlm(): AssociationData {
        val genotypes = inputs.hapmap("association/mdp_genotype_chr9_10_nomissing.hmp.txt")
        return AssociationData.of(DataSet.of(genotypes, inputs.traits(), inputs.structure()), inputs.tutorialSpec)
    }

    private suspend fun syntheticMlm(): AssociationData =
        AssociationData.of(DataSet.of(inputs.synthetic(), inputs.syntheticTraits()))

    // --- PLINK 2 ------------------------------------------------------------------------------------------------

    private suspend fun glmAgainstPlink2(fixture: String, data: AssociationData) {
        val fx = Fixture(fixture)
        val digits = fx.digits("plink2")
        val table = glmTable(data, GenotypeMarkerSource.of(data.data), GlmOptions(marker = ADDITIVE))
        val records = byTraitAndMarker(table)
        fx.notes.use("plink2.printed-digits")
        for (trait in fx.traits) {
            val path = "tools/$fixture/plink2.$trait.glm.linear"
            val log10P = fx.tolerance(path)
            val rows = readTable(path).associateBy { it.getValue("ID") }
            fx.checkRowsAreKeptSites(rows.keys, path)
            for ((marker, site) in fx.sites) {
                val record = records[trait to marker] ?: fail("TASSEL 6 has no record for $trait $marker")
                val row = rows[marker]
                val label = "$fixture $trait $marker"
                when {
                    row == null -> fx.checkLeftOut(site, record, label)
                    row.getValue("ERRCODE") == "CONST_OMITTED_ALLELE" -> {
                        fx.notes.use("plink2.const-omitted-allele")
                        assertEquals(SkipReason.Monomorphic, record.skipReason, label)
                    }
                    else -> {
                        assertEquals(".", row.getValue("ERRCODE"), label)
                        assertEquals(AssociationStatus.Ok, record.status, label)
                        val sign = fx.sign(site, row.getValue("A1"), record, label)
                        val alleles = 2 * record.observations
                        val a1Count = if (sign > 0) record.alleleCount else alleles - record.alleleCount
                        fx.count("plink2", "OBS_CT", record.observations, row, label)
                        fx.count("plink2", "ALLELE_CT", alleles, row, label)
                        fx.count("plink2", "A1_CT", a1Count, row, label)
                        fx.value("plink2", "A1_FREQ", a1Count.toDouble() / alleles, row, digits, label)
                        fx.value("plink2", "BETA", sign * record.effect, row, digits, label)
                        fx.value("plink2", "SE", record.standardError, row, digits, label)
                        fx.value("plink2", "T_STAT", sign * record.effect / record.standardError, row, digits, label)
                        val p = Printed(row.getValue("P"), digits)
                        check(log10P, p.log10Distance(record.log10P), 1.0) {
                            "$label log10 p ${record.log10P} vs P ${p.text}"
                        }
                    }
                }
            }
        }
        fx.notes.assertAllUsed("plink2", "sites")
    }

    // --- GCTA ---------------------------------------------------------------------------------------------------

    /** The last AI-REML iteration in a GCTA log excerpt, which holds the variance components of its tests. */
    private class GctaReml(text: String) {
        val observations: Int
        val geneticVariance: Printed
        val residualVariance: Printed
        val constrained: Boolean

        init {
            val lines = text.lines()
            observations = lines.first { it.contains(" observations, ") }.substringBefore(' ').toInt()
            val header = lines.indexOfFirst { it.startsWith("Iter.\tlogL\tV(G)\tV(e)") }
            val last = lines.drop(header + 1).takeWhile { it.firstOrNull()?.isDigit() == true }.last().split('\t')
            geneticVariance = Printed(last[2], null)
            residualVariance = Printed(last[3], null)
            constrained = last.any { it.contains("constrained") }
        }
    }

    private suspend fun p3dAgainstGcta(fixture: String, data: AssociationData, kinship: DistanceMatrix) {
        val fx = Fixture(fixture)
        val digits = fx.digits("gcta")
        val table = mlmTable(data, kinship, GenotypeMarkerSource.of(data.data), MlmOptions(marker = MLM_ADDITIVE))
        val records = byTraitAndMarker(table)
        val nullModels = table.mixedModels.associateBy { it.trait }
        fx.notes.use("gcta.single-precision")
        fx.notes.use("gcta.chi-square")
        for (trait in fx.traits) {
            val model = nullModels.getValue(trait)
            val remlPath = "tools/$fixture/gcta.$trait.reml.txt"
            val reml = GctaReml(TestData.readOracleText(remlPath))
            assertEquals(model.observations, reml.observations, "$fixture $trait observations")
            // The ratio of GCTA's variance scale to TASSEL 6's: 1 inside the bounds, where both are REML maxima.
            val scale = when {
                "boundary-high" in model.flags -> {
                    fx.notes.use("gcta.constraint")
                    assertTrue(reml.constrained && reml.geneticVariance.value <= 1e-4 * reml.residualVariance.value)
                    reml.residualVariance.value / model.residualVariance
                }
                "boundary-low" in model.flags -> {
                    fx.notes.use("gcta.constraint")
                    assertTrue(reml.constrained && reml.residualVariance.value <= 1e-4 * reml.geneticVariance.value)
                    reml.geneticVariance.value / model.geneticVariance
                }
                else -> {
                    fx.notes.use("gcta.reml-convergence")
                    assertFalse(reml.constrained, "$fixture $trait")
                    val tolerance = fx.tolerance(remlPath)
                    for ((name, printed, actual) in listOf(
                        Triple("V(G)", reml.geneticVariance, model.geneticVariance),
                        Triple("V(e)", reml.residualVariance, model.residualVariance),
                    )) {
                        check(tolerance, printed.distance(actual), printed.value) {
                            "$fixture $trait $name $actual vs ${printed.text}"
                        }
                    }
                    1.0
                }
            }
            val path = "tools/$fixture/gcta.$trait.mlma"
            val log10P = fx.tolerance(path)
            val rows = readTable(path).associateBy { it.getValue("SNP") }
            fx.checkRowsAreKeptSites(rows.keys, path)
            for ((marker, site) in fx.sites) {
                val record = records[trait to marker] ?: fail("TASSEL 6 has no record for $trait $marker")
                val row = rows[marker]
                val label = "$fixture P3D $trait $marker"
                if (row == null) {
                    fx.checkLeftOut(site, record, label)
                    continue
                }
                assertEquals(AssociationStatus.Ok, record.status, label)
                assertEquals(site.a2, row.getValue("A2"), label)
                val sign = fx.sign(site, row.getValue("A1"), record, label)
                fx.value("gcta", "Freq", fx.a1Frequency(sign, record), row, digits, label)
                val se = Printed(row.getValue("se"), digits)
                val b = Printed(row.getValue("b"), digits)
                check(fx.column("gcta", "b"), b.distance(sign * record.effect) / se.value, 1.0) {
                    "$label b ${sign * record.effect} vs ${b.text} (se ${se.text})"
                }
                fx.value("gcta", "se", record.standardError * sqrt(scale), row, digits, label)
                val p = Printed(row.getValue("p"), digits)
                val chiSquare = CHI_SQUARE_1.log10Sf(record.statistic / scale)
                check(log10P, p.log10Distance(chiSquare), 1.0) { "$label chi-square log10 p $chiSquare vs p ${p.text}" }
            }
        }
        fx.notes.assertAllUsed("gcta", "sites")
    }

    // --- GEMMA --------------------------------------------------------------------------------------------------

    private suspend fun eachMarkerAgainstGemma(fixture: String, data: AssociationData, kinship: DistanceMatrix) {
        val fx = Fixture(fixture)
        val digits = fx.digits("gemma")
        val options = MlmOptions(marker = MLM_ADDITIVE, varianceEstimation = VarianceEstimation.EachMarker)
        val records = byTraitAndMarker(mlmTable(data, kinship, GenotypeMarkerSource.of(data.data), options))
        fx.notes.use("gemma.lambda-search")
        for (trait in fx.traits) {
            val path = "tools/$fixture/gemma.$trait.assoc.txt"
            val log10P = fx.tolerance(path)
            val rows = readTable(path).associateBy { it.getValue("rs") }
            fx.checkRowsAreKeptSites(rows.keys, path)
            for ((marker, site) in fx.sites) {
                val record = records[trait to marker] ?: fail("TASSEL 6 has no record for $trait $marker")
                val row = rows[marker]
                val label = "$fixture EachMarker $trait $marker"
                if (row == null) {
                    fx.checkLeftOut(site, record, label)
                    continue
                }
                assertEquals(AssociationStatus.Ok, record.status, label)
                assertEquals("0", row.getValue("n_miss"), label)
                assertEquals(site.a2, row.getValue("allele0"), label)
                val sign = fx.sign(site, row.getValue("allele1"), record, label)
                fx.value("gemma", "af", fx.a1Frequency(sign, record), row, null, label)
                val se = Printed(row.getValue("se"), digits)
                val beta = Printed(row.getValue("beta"), digits)
                check(fx.column("gemma", "beta"), beta.distance(sign * record.effect) / se.value, 1.0) {
                    "$label beta ${sign * record.effect} vs ${beta.text} (se ${se.text})"
                }
                fx.value("gemma", "se", record.standardError, row, digits, label)
                fx.value("gemma", "l_remle", record.geneticVariance / record.residualVariance, row, digits, label)
                val p = Printed(row.getValue("p_wald"), digits)
                check(log10P, p.log10Distance(record.log10P), 1.0) {
                    "$label log10 p ${record.log10P} vs p_wald ${p.text}"
                }
            }
        }
        fx.notes.assertAllUsed("gemma", "sites")
    }

    // --- Shared -------------------------------------------------------------------------------------------------

    private class Site(val status: String, val a1: String, val a2: String)

    /** Uses of a `mismatch.*` note, so a test can show it relied on exactly the documented differences. */
    private class Notes(private val section: GoldenManifest.Section) {
        private val used = mutableSetOf<String>()

        fun use(key: String): String = section["mismatch.$key"].also { used += key }

        fun assertAllUsed(vararg kinds: String) {
            fun ofKinds(keys: Iterable<String>) = keys.filter { key -> kinds.any { key.startsWith("$it.") } }.toSet()
            val notes = section.properties.keys.filter { it.startsWith("mismatch.") }
                .map { it.removePrefix("mismatch.") }
            val message = "[${section.name}] mismatch notes of ${kinds.toList()} documented vs relied on"
            assertEquals(ofKinds(notes), ofKinds(used), message)
        }
    }

    private class Fixture(val name: String) {
        val manifest = OracleManifest.load()
        val section = manifest.section("tools-$name")
        val notes = Notes(section)
        val traits = section["traits"].split(' ')
        val sites: Map<String, Site> = readTable("tools/$name/sites.tsv").associate {
            it.getValue("site") to Site(it.getValue("status"), it.getValue("a1"), it.getValue("a2"))
        }

        fun digits(tool: String): Int = manifest.section("external-tools")["printed_digits.$tool"].toInt()

        fun tolerance(path: String): Tolerance = manifest.tolerance("oracle/$path")

        fun column(tool: String, column: String): Tolerance = Tolerance.parse(section["column.$tool.$column"])

        /** Every tool row is a site that tool-inputs.py kept, and every kept site has a row. */
        fun checkRowsAreKeptSites(markers: Set<String>, path: String) {
            assertEquals(sites.filterValues { it.status == "kept" }.keys, markers, path)
        }

        /** A site without a tool row was left out by tool-inputs.py for a documented reason. */
        fun checkLeftOut(site: Site, record: AssociationRecord, label: String) {
            when (site.status) {
                "monomorphic" -> {
                    notes.use("sites.monomorphic")
                    assertEquals(SkipReason.Monomorphic, record.skipReason, label)
                }
                "multiallelic" -> {
                    notes.use("sites.multiallelic")
                    assertEquals(SkipReason.Multiallelic, record.skipReason, label)
                }
                "missing-calls" -> {
                    notes.use("sites.missing-calls")
                    assertEquals(AssociationStatus.Ok, record.status, label)
                }
                else -> fail("$label: a ${site.status} site has no tool row")
            }
        }

        /** +1 when TASSEL 6's effect allele is the tool's A1, -1 when it is A2. */
        fun sign(site: Site, a1: String, record: AssociationRecord, label: String): Double {
            assertEquals(site.a1, a1, "$label A1")
            return when (record.effectAllele) {
                site.a1 -> 1.0
                site.a2 -> -1.0
                else -> fail("$label: effect allele ${record.effectAllele} is not ${site.a1} or ${site.a2}")
            }
        }

        fun a1Frequency(sign: Double, record: AssociationRecord): Double =
            if (sign > 0) record.alleleFrequency else 1.0 - record.alleleFrequency

        fun count(tool: String, column: String, expected: Int, row: Map<String, String>, label: String) {
            assertEquals(Tolerance.Exact(), column(tool, column), "column.$tool.$column")
            assertEquals(expected, row.getValue(column).toInt(), "$label $column")
        }

        fun value(tool: String, column: String, actual: Double, row: Map<String, String>, digits: Int?, label: String) {
            val printed = Printed(row.getValue(column), digits)
            check(column(tool, column), printed.distance(actual), printed.value) {
                "$label $column $actual vs ${printed.text}"
            }
        }
    }

    private fun byTraitAndMarker(table: AssociationTable): Map<Pair<String, String>, AssociationRecord> =
        table.records.groupBy { it.trait to it.marker }.mapValues { (key, records) ->
            records.singleOrNull() ?: fail("$key has ${records.size} records")
        }
}

/**
 * A number a tool printed: [significantDigits] significant digits, or as many decimals as [text] has when null. It
 * stands for the interval of half a unit in its last digit around it.
 */
private class Printed(val text: String, significantDigits: Int?) {
    val value = text.toDouble()
    private val halfUnit = 0.5 * 10.0.pow(lastDigitExponent(text, significantDigits))

    /** How far [actual] lies outside the interval. */
    fun distance(actual: Double): Double = max(0.0, abs(actual - value) - halfUnit)

    /** How far [log10Actual] lies outside log10 of the interval, for a printed p value. */
    fun log10Distance(log10Actual: Double): Double {
        val low = if (value > halfUnit) log10(value - halfUnit) else Double.NEGATIVE_INFINITY
        val high = log10(value + halfUnit)
        return max(0.0, max(low - log10Actual, log10Actual - high))
    }

    private companion object {
        /** The power of ten of [text]'s last printed digit, from its text so that no logarithm rounds it. */
        fun lastDigitExponent(text: String, significantDigits: Int?): Int {
            val mantissa = text.substringBefore('e').substringBefore('E').trimStart('-', '+')
            val exponent = text.lowercase().substringAfter('e', "0").toInt()
            val point = mantissa.indexOf('.').let { if (it < 0) mantissa.length else it }
            if (significantDigits == null) return exponent - max(0, mantissa.length - point - 1)
            val first = mantissa.indexOfFirst { it in '1'..'9' }
            require(first >= 0) { "'$text' has no significant digit" }
            val leading = if (first < point) point - first - 1 else point - first
            return exponent + leading - significantDigits + 1
        }
    }
}

/** A tool's tab-separated output, one map per row keyed by its header. */
private fun readTable(path: String): List<Map<String, String>> {
    val lines = TestData.readOracleText(path).lines().filter { it.isNotEmpty() }
    val header = lines.first().split('\t')
    return lines.drop(1).map { line -> header.zip(line.split('\t')).toMap() }
}

private fun check(tolerance: Tolerance, distance: Double, reference: Double, label: () -> String) {
    val allowed = when (tolerance) {
        is Tolerance.Absolute -> tolerance.value
        is Tolerance.Relative -> tolerance.value * abs(reference)
        is Tolerance.Exact -> 0.0
        else -> error("$tolerance does not apply to a tool's number")
    }
    if (!(distance <= allowed)) fail("${label()}: $distance outside the printed interval, $tolerance allows $allowed")
}
