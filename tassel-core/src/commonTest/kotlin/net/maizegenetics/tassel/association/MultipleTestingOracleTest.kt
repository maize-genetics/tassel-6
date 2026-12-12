package net.maizegenetics.tassel.association

import kotlinx.coroutines.test.runTest
import net.maizegenetics.tassel.dataset.DataSet
import net.maizegenetics.tassel.stats.Log10PAdjustment
import net.maizegenetics.tassel.stats.PValueCorrection
import net.maizegenetics.tassel.stats.mixed.MixedModelInputs
import net.maizegenetics.tassel.table.doubleToString
import net.maizegenetics.tassel.testing.OracleManifest
import net.maizegenetics.tassel.testing.TestData
import net.maizegenetics.tassel.testing.assertDelimitedMatches
import kotlin.math.log10
import kotlin.math.pow
import kotlin.test.Test
import kotlin.time.Duration.Companion.minutes

/**
 * Multiple-testing corrections and lambda GC against R's `p.adjust` and `qchisq` (`testdata/oracle/models/`, ADR-0029
 * kind 2, tassel-6#207): families of p-values made by the fixture script, and the TASSEL 5 GLM tutorial's p adjusted
 * trait by trait, which a `glm` run with `correction = bh` must reproduce from its own p. Tolerances are the
 * manifest's.
 */
class MultipleTestingOracleTest {
    private fun fixture(name: String) = TestData.readOracleText("models/$name")

    private fun check(name: String, actual: String) = assertDelimitedMatches(
        fixture(name),
        actual,
        OracleManifest.load().tolerance("oracle/models/$name"),
        source = "oracle/models/$name",
    )

    private fun rows(name: String) = fixture(name).trim().lines().drop(1).map { it.split('\t') }

    private fun number(value: Double): String = if (value.isNaN()) "NA" else doubleToString(value)

    @Test
    fun bonferroniAndBhAreRsPAdjust() {
        val families = rows("p-adjust.tsv").groupBy { it[0] }
        val actual = buildString {
            append("family\tindex\tp\tbonferroni\tbh\n")
            for ((family, rows) in families) {
                val log10Ps = rows.filter { it[2] != "NA" }.map { log10(it[2].toDouble()) }.toDoubleArray()
                val bonferroni = Log10PAdjustment.of(log10Ps, PValueCorrection.bonferroni)
                val bh = Log10PAdjustment.of(log10Ps, PValueCorrection.bh)
                for (row in rows) {
                    val log10P = if (row[2] == "NA") Double.NaN else log10(row[2].toDouble())
                    val cells = listOf(
                        family,
                        row[1],
                        row[2],
                        number(10.0.pow(bonferroni[log10P])),
                        number(10.0.pow(bh[log10P])),
                    )
                    append(cells.joinToString("\t")).append('\n')
                }
            }
        }
        check("p-adjust.tsv", actual)
    }

    @Test
    fun lambdaIsRsMedianChiSquared() {
        val families = rows("p-adjust.tsv").groupBy { it[0] }
        val actual = buildString {
            append("family\ttests\tmedian_p\tlambda\n")
            for ((family, rows) in families) {
                val log10Ps = rows.filter { it[2] != "NA" }.map { log10(it[2].toDouble()) }.toDoubleArray()
                val median = medianP(log10Ps)
                append("$family\t${log10Ps.size}\t${number(median)}\t${number(genomicInflation(median))}\n")
            }
        }
        check("p-adjust.lambda.tsv", actual)
    }

    @Test
    fun theTutorialGlmAdjustsEachTraitsTestedMarkersAsR() = runTest(timeout = 10.minutes) {
        val data = AssociationData.of(
            DataSet.of(
                MixedModelInputs.hapmap("tutorial/mdp_genotype.hmp.txt"),
                MixedModelInputs.traits(),
                MixedModelInputs.structure(),
            ),
            MixedModelInputs.tutorialSpec,
        )
        val table = glmTable(
            data,
            GenotypeMarkerSource.of(data.data),
            GlmOptions(correction = PValueCorrection.bh),
            mapOf("correction" to "bh"),
        )
        // TASSEL 5's report has a row for every marker it tests; one without a p (monomorphic) is untested.
        val main = markerTests(table.recordOrder().asSequence().map { table[it] }).map { it.main }
            .filter { it.reportedByTassel5() }.toList()
        val tested = main.filter { it.counted }.groupingBy { it.trait }.eachCount()
        val adjusted = buildString {
            append("Trait\tMarker\tp\tbonferroni\tbh\n")
            for (record in main) {
                val bonferroni = Log10PAdjustment.bonferroni(tested.getValue(record.trait))[record.log10P]
                val cells = if (record.counted) {
                    listOf(number(record.p), number(10.0.pow(bonferroni)), number(record.pAdjusted))
                } else {
                    listOf("NA", "NA", "NA")
                }
                append((listOf(record.trait, record.marker) + cells).joinToString("\t")).append('\n')
            }
        }
        check("glm-tutorial.p-adjust.tsv", adjusted)

        val inflation = buildString {
            append("family\ttests\tmedian_p\tlambda\n")
            for (trait in table.summary.inflation) {
                val log10Ps = main.filter { it.trait == trait.trait && it.counted }.map { it.log10P }.toDoubleArray()
                append("${trait.trait}\t${trait.tests}\t${number(medianP(log10Ps))}\t${number(trait.lambda)}\n")
            }
        }
        check("glm-tutorial.lambda.tsv", inflation)
    }
}
