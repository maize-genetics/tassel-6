package net.maizegenetics.tassel.association

import kotlin.math.log10
import kotlin.random.Random

/**
 * A made-up GLM scan for the report writers (tassel-6#279), built as it is read, so a scan of any size holds one chunk
 * at a time. It covers [markers] markers in chunks of [chunkMarkers], and each chunk lists every one of [traits] marker
 * by marker, as a kernel sends them.
 *
 * Each (trait, marker) has a genotype test, and every other marker additive and dominance tests too, with two effects.
 * Every marker of the last trait is skipped for its class sizes (`ClassSize`), which TASSEL 5 does not report, so that
 * trait's legacy rows and effects are empty. Every seventh marker of the other traits is monomorphic, which TASSEL 5
 * reports. Marker names are not ASCII, so a row has more UTF-8 bytes than characters. The values of marker `m` come from
 * a seed of their own, so every reading of the scan sees the same records.
 */
internal class SyntheticReportScan(
    val traits: List<String>,
    private val markers: Int,
    private val chunkMarkers: Int,
    private val seed: Int = 279,
) {
    val chunks: Sequence<AssociationChunk>
        get() = sequence {
            for ((sequence, first) in (0 until markers step chunkMarkers).withIndex()) {
                val records = ArrayList<AssociationRecord>()
                val effects = ArrayList<AssociationEffect>()
                for (marker in first until minOf(first + chunkMarkers, markers)) add(marker, records, effects)
                yield(AssociationChunk(sequence, records, effects))
            }
        }

    private fun add(marker: Int, records: MutableList<AssociationRecord>, effects: MutableList<AssociationEffect>) {
        val random = Random(seed * 1_000_003 + marker)
        val name = "mårker_$marker"
        val chromosome = (marker % 3 + 1).toString()
        val position = 1_000 + 7 * marker
        for ((index, trait) in traits.withIndex()) {
            val base = AssociationRecord(trait, marker, name, chromosome, position, observations = 90, taxa = 90)
            when {
                index == traits.lastIndex -> records += base.copy(
                    status = AssociationStatus.Skipped,
                    skipReason = SkipReason.ClassSize,
                    message = "class size below 5",
                )
                marker % 7 == 3 -> records += base.copy(
                    minorObs = 0,
                    numeratorDf = 0.0,
                    denominatorDf = 89.0,
                    status = AssociationStatus.Skipped,
                    skipReason = SkipReason.Monomorphic,
                )
                else -> {
                    records += test(base, random, AssociationTestKind.Genotype, 2.0).copy(
                        effectAllele = "A",
                        comparisonAllele = "C",
                        alleleFrequency = random.nextDouble(),
                        minorObs = 10 + marker % 20,
                        rSquared = random.nextDouble(),
                        markerMeanSquare = random.nextDouble(0.0, 1e4),
                        errorMeanSquare = random.nextDouble(),
                        modelDf = 4.0,
                        modelMeanSquare = random.nextDouble(0.0, 1e8),
                    )
                    if (marker % 2 == 0) {
                        records += test(base, random, AssociationTestKind.Additive, 1.0)
                        records += test(base, random, AssociationTestKind.Dominance, 1.0)
                    }
                    effects +=
                        AssociationEffect(
                            trait,
                            marker,
                            name,
                            chromosome,
                            position,
                            "A",
                            40,
                            random.nextDouble(-2.0, 2.0),
                        )
                    effects += AssociationEffect(trait, marker, name, chromosome, position, "C", 50, 0.0)
                }
            }
        }
    }

    private fun test(
        base: AssociationRecord,
        random: Random,
        test: AssociationTestKind,
        df: Double,
    ): AssociationRecord {
        val p = random.nextDouble(1e-12, 1.0)
        return base.copy(
            test = test,
            effect = random.nextDouble(-1.0, 1.0),
            standardError = random.nextDouble(),
            statistic = random.nextDouble(0.0, 40.0),
            numeratorDf = df,
            denominatorDf = 87.0,
            p = p,
            log10P = log10(p),
        )
    }
}
