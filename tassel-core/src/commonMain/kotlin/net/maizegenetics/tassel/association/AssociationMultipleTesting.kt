package net.maizegenetics.tassel.association

import net.maizegenetics.tassel.stats.Log10PAdjustment
import net.maizegenetics.tassel.stats.PValueCorrection
import net.maizegenetics.tassel.table.doubleToString
import kotlin.math.round

/**
 * One trait's genomic inflation factor (tassel-6#207): [lambda] is [genomicInflation] of the median `p` of the trait's
 * [tests] main tests (each tested marker's first record, as [plotPoints] reads them), over every test of the run and
 * not only those a `maxP` filter kept. NaN when the trait has no tested marker, and infinite when the median `p` is 0,
 * as when more than half of the tests are exact fits.
 */
internal data class GenomicInflation(val trait: String, val tests: Int, val lambda: Double)

/** The tests of one trait and test kind, which a correction adjusts together (tassel-6#207). */
internal data class TestFamily(val trait: String, val test: AssociationTestKind)

/**
 * Whether a record is a test that corrections and lambda GC count: tested, with a `log10 p`. A marker that fits its trait
 * exactly counts: its `p` is 0 and its `log10 p` is `-Infinity` (tassel-6#324). [RecordColumns.countedAt] is the same
 * rule for a table's row.
 */
internal val AssociationRecord.counted: Boolean
    get() = status == AssociationStatus.Ok && !log10P.isNaN()

/**
 * What a scan's multiple-testing corrections and lambda GC need (tassel-6#207): every counted record's `log10 p` by
 * family, which [PValueCorrection.bh] needs, or only how many there are, which Bonferroni needs; and each trait's main
 * tests. It sees every record, so it goes before the `maxP` filter. Not thread safe; put it behind an
 * [OrderedAssociationSink].
 *
 * Holds 8 bytes per (trait, marker) for lambda GC, and 8 more per counted record under BH, until [finish]: a median and
 * a false discovery rate need every value. Its own time is [AssociationStage.Adjust] of [profile] (tassel-6#276).
 */
internal class MultipleTestingSink(
    private val correction: PValueCorrection,
    private val downstream: AssociationSink,
    private val profile: AssociationProfile? = null,
) : AssociationSink {
    private val families = LinkedHashMap<TestFamily, FamilyValues>()
    private val mainTests = LinkedHashMap<String, DoubleColumn>()
    private var previousTrait: String? = null
    private var previousMarker = -1

    override suspend fun accept(chunk: AssociationChunk) {
        profile.stage(AssociationStage.Adjust) { keep(chunk) }
        downstream.accept(chunk)
    }

    private fun keep(chunk: AssociationChunk) {
        for (record in chunk.records) {
            // A (trait, marker)'s records are adjacent, main test first, and never span chunks (AssociationChunk).
            val main = record.trait != previousTrait || record.markerIndex != previousMarker
            previousTrait = record.trait
            previousMarker = record.markerIndex
            if (!record.counted) continue
            if (main) mainTests.getOrPut(record.trait) { DoubleColumn() }.add(record.log10P)
            if (correction != PValueCorrection.none) {
                families.getOrPut(TestFamily(record.trait, record.test)) {
                    FamilyValues(keepValues = correction == PValueCorrection.bh)
                }.add(record.log10P)
            }
        }
    }

    /** Each family's adjustment and each of [traits]' lambda GC, then those of any other trait seen, in order seen. */
    fun finish(traits: List<String>): MultipleTesting {
        val inflation = (traits + mainTests.keys).distinct().map { trait ->
            val values = mainTests[trait]?.toArray() ?: DoubleArray(0)
            val lambda = if (values.isEmpty()) Double.NaN else genomicInflation(medianP(values))
            GenomicInflation(trait, values.size, lambda)
        }
        val adjustments = families.mapValues { (_, family) ->
            when (val values = family.values) {
                null -> Log10PAdjustment.bonferroni(family.count)
                else -> Log10PAdjustment.of(values.toArray(), correction)
            }
        }
        return MultipleTesting(correction, inflation, adjustments)
    }

    private class FamilyValues(keepValues: Boolean) {
        val values = if (keepValues) DoubleColumn() else null
        var count = 0
            private set

        fun add(log10P: Double) {
            values?.add(log10P)
            count++
        }
    }
}

/**
 * A scan's multiple-testing corrections and lambda GC, once every record is in (tassel-6#207). Each trait's tests of
 * each kind (the omnibus genotype test, the additive, the dominance) form a family of their own, adjusted over the
 * family's counted tests: skipped and failed tests, and tests with no `log10 p`, are not in it and get no adjusted
 * value.
 *
 * @property inflation Each trait's lambda GC, in the run's trait order.
 */
internal class MultipleTesting(
    val correction: PValueCorrection,
    val inflation: List<GenomicInflation>,
    private val adjustments: Map<TestFamily, Log10PAdjustment>,
) {
    /**
     * The adjusted `log10 p` of a test of [trait] and kind [test] whose `log10 p` is [log10P]: NaN under
     * [PValueCorrection.none], or for a test that is not counted ([counted]), which the caller checks.
     */
    fun log10Adjusted(trait: String, test: AssociationTestKind, log10P: Double): Double =
        adjustment(TestFamily(trait, test))?.get(log10P) ?: Double.NaN

    /** The adjustment of [family]'s tests, as [log10Adjusted] uses it; null for a family with no counted test. */
    fun adjustment(family: TestFamily): Log10PAdjustment? = adjustments[family]
}

/**
 * The modern statistics report's lines for [inflation] (tassel-6#207), after the provenance: `##lambda_gc.<trait>=`
 * with every digit, or `NaN` for a trait with no tested marker.
 */
internal fun inflationHeaderLines(inflation: List<GenomicInflation>): List<String> =
    inflation.map { "##lambda_gc.${clean(it.trait)}=${doubleToString(it.lambda)}" }

/** What a front end tells the user of [inflation] (tassel-6#207), one line per trait, lambda to three decimals. */
internal fun inflationNotes(operation: String, inflation: List<GenomicInflation>): List<String> = inflation.map {
    if (it.tests == 0) {
        "$operation: ${it.trait}: lambda GC is not defined: no marker was tested"
    } else {
        val rounded = if (it.lambda.isFinite()) round(it.lambda * 1000.0) / 1000.0 else it.lambda
        "$operation: ${it.trait}: lambda GC = ${doubleToString(rounded)} over ${it.tests} " +
            if (it.tests == 1) "marker" else "markers"
    }
}

private fun clean(text: String): String = text.replace('\t', ' ').replace('\n', ' ').replace('\r', ' ')
