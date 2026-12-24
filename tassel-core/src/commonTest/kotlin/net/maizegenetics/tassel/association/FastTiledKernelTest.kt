package net.maizegenetics.tassel.association

import kotlinx.coroutines.test.runTest
import net.maizegenetics.tassel.genotype.InMemoryGenotypeTable
import net.maizegenetics.tassel.genotype.Nucleotide
import net.maizegenetics.tassel.join.JoinType
import net.maizegenetics.tassel.join.alignGenotypePhenotype
import net.maizegenetics.tassel.phenotype.AttributeType
import net.maizegenetics.tassel.phenotype.FactorAttribute
import net.maizegenetics.tassel.phenotype.NumericAttribute
import net.maizegenetics.tassel.phenotype.PhenotypeTable
import net.maizegenetics.tassel.position.Chromosome
import net.maizegenetics.tassel.position.Position
import net.maizegenetics.tassel.position.PositionList
import net.maizegenetics.tassel.taxa.TaxaList
import kotlin.test.Test
import kotlin.test.assertEquals
import kotlin.time.Duration.Companion.minutes

/**
 * [FastKernel.Tiled] gives [FastKernel.Reference]'s records bit for bit under both marker models (tassel-6#284,
 * tassel-6#286), a stronger promise than the tolerances [FastAssociationParityTest] holds every kernel to. It is why the
 * tiled scan has no borderline pairs to recheck: a last-bit difference anywhere in `r2` fails here, whether or not a
 * threshold is near.
 */
class FastTiledKernelTest {
    private companion object {
        val ENCODINGS = listOf(MarkerEncoding.additive, MarkerEncoding.additiveDominance)
    }

    /** Compares the kernels under both marker models, and returns the tiled scan under the second, with dominance. */
    private suspend fun assertSameBits(
        input: FastAssociationData,
        maxP: Double,
        workers: Int,
        blockSize: Int = MarkerSource.DEFAULT_MARKER_BLOCK_SIZE,
    ): FastScan = ENCODINGS.map { encoding ->
        val options = FastAssociationOptions(maxP, encoding, blockSize = blockSize)
        val case = "${input.traits.size} traits, ${input.data.genotypes.numberOfSites} markers, $options, $workers"
        val reference = fastScan(input, options, FastKernel.Reference, workers)
        val tiled = fastScan(input, options, FastKernel.Tiled, workers)
        // Records are data classes, whose equality compares doubles by their bits, NaN included.
        assertEquals(reference.records, tiled.records, case)
        assertEquals(reference.summary.invariantMarkers, tiled.summary.invariantMarkers, case)
        assertEquals(reference.summary.oneDfMarkers, tiled.summary.oneDfMarkers, case)
        assertEquals(reference.summary.constantTraits, tiled.summary.constantTraits, case)
        tiled
    }.last()

    /** Every number of traits left over from passes of four, with an odd marker left over from pairs. */
    @Test
    fun everyPassWidthHasTheReferencesBits() = runTest(timeout = 5.minutes) {
        for (traits in 1..9) {
            val input = FastDesign(seed = 100 + traits, traits = traits).input(JoinType.union)
            assertEquals(traits, fastScan(input, FastAssociationOptions(1.0)).records.map { it.trait }.toSet().size)
            for (maxP in listOf(1.0, 0.05)) assertSameBits(input, maxP, workers = 1)
        }
    }

    /** Tiles that are full, one marker short or over, single markers, and tiles with no marker left to test. */
    @Test
    fun everyTileSizeHasTheReferencesBits() = runTest(timeout = 5.minutes) {
        for (markers in listOf(1, 2, TILE_MARKERS - 1, TILE_MARKERS, TILE_MARKERS + 1, 2 * TILE_MARKERS + 5)) {
            val input = FastDesign(seed = 200 + markers, markers = markers, traits = 6).input(JoinType.intersect)
            assertSameBits(input, 1.0, workers = 1)
            assertSameBits(input, 1.0, workers = 3)
        }
        val input = FastDesign(seed = 300, traits = 6).input(JoinType.intersect)
        for (tile in 1..9) {
            // A block, and so a tile, of this many markers. FastDesign has five untestable markers in a row, so some of
            // the smaller tiles have none left to test, and under the dominance model two 1-df markers in a row and a
            // third after two of 2 df, so tiles have only the one kind, only the other, or both in any proportion.
            assertSameBits(input, 1.0, workers = 1, blockSize = tile)
        }
    }

    /**
     * Why a marker has 1 df or is not tested under the dominance model, one tile of a marker each. Besides the reasons
     * the genotype classes give, the base model can hold a column: `hetsAreAFactorLevel` has all three classes, but its
     * heterozygotes are the taxa of one level of the factor, and in `dosageIsAFactor` that is the dosage.
     */
    @Test
    fun aTileHasEveryRankTheDominanceModelCanHave() = runTest {
        val sites = listOf(
            "threeClasses" to "AA AC CC AA CC AC AA AA CC AC CC AA",
            "hetsAreAFactorLevel" to "AC AC AC AC AA CC AA CC CC AA AA CC",
            "noHets" to "AA CC CC AA AA CC AA CC AA AA CC AA",
            "noMinorHomozygote" to "AA AC AA AA AC AC AA AA AC AA AA AA",
            "noMajorHomozygote" to "CC AC AC AC AC CC AC AC CC AC AC AC",
            "halfCalls" to "AA AN CC NC CC AC NN AA CC AN CC AA",
            "dosageIsAFactor" to "AA AA AA AA CC CC CC CC CC CC CC CC",
            "monomorphic" to "CC CC CC NN CC CC CC CC CC NN CC CC",
            "hetsOnly" to "AC AC NN AC AC AC AC AC NN AC AC AC",
            "noCalls" to "NN NN NN NN NN NN NN NN NN NN NN NN",
        )
        val taxa = List(12) { "t$it" }
        val positions = PositionList(sites.mapIndexed { i, (name, _) -> Position(Chromosome.of(1), i + 1, name) })
        val calls = sites.map { (_, calls) -> calls.split(" ") }
        val genotypes = InMemoryGenotypeTable.of(TaxaList.of(taxa), positions) { taxon, site ->
            Nucleotide.genotype(calls[site][taxon])
        }
        val traits = List(5) { t ->
            val y = FloatArray(12) { ((it * 7 + t * 5) % 11 + it % (t + 2)).toFloat() }
            NumericAttribute("y$t", AttributeType.data, y)
        }
        val level = FactorAttribute("f", IntArray(12) { it / 4 }, listOf("a", "b", "c"))
        val phenotype = PhenotypeTable(listOf(PhenotypeTable.taxa(taxa)) + traits + level)
        val input = FastAssociationData.of(alignGenotypePhenotype(genotypes, phenotype))
        val scan = assertSameBits(input, 1.0, workers = 1)

        val df = scan.records.groupBy({ it.marker }, { it.numeratorDf.toInt() })
        val expected = mapOf(
            "threeClasses" to 2,
            "hetsAreAFactorLevel" to 1,
            "noHets" to 1,
            "noMinorHomozygote" to 1,
            "noMajorHomozygote" to 1,
            "halfCalls" to 2,
        )
        assertEquals(expected.mapValues { (_, d) -> List(5) { d } }, df)
        assertEquals(4, scan.summary.oneDfMarkers)
        assertEquals(4, scan.summary.invariantMarkers)
    }
}
