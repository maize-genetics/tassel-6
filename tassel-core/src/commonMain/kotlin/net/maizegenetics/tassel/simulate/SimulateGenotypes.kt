package net.maizegenetics.tassel.simulate

import net.maizegenetics.tassel.genotype.Allele
import net.maizegenetics.tassel.genotype.Genotype
import net.maizegenetics.tassel.genotype.GenotypeTable
import net.maizegenetics.tassel.genotype.InMemoryGenotypeTable
import net.maizegenetics.tassel.phenotype.FactorAttribute
import net.maizegenetics.tassel.phenotype.PhenotypeTable
import net.maizegenetics.tassel.position.Chromosome
import net.maizegenetics.tassel.position.Position
import net.maizegenetics.tassel.position.PositionList
import net.maizegenetics.tassel.taxa.TaxaList
import kotlin.random.Random

/** Base pairs between simulated sites, so a 100,000-site table spans 100 Mb of chromosome 1. */
const val SIMULATED_SITE_SPACING: Int = 1_000

/** Simulated taxa are `taxon_0001`, with enough digits for the count. */
private const val TAXON_PREFIX = "taxon_"

/** Simulated subpopulations are `P1`, `P2`, ..., with enough digits for the count. */
private const val SUBPOPULATION_PREFIX = "P"

/** The factor [simulatedSubpopulations] writes. */
const val SUBPOPULATION_FACTOR: String = "Subpopulation"

/**
 * A genotype table drawn from [seed]. Each site gets a minor allele frequency `p` drawn uniformly from
 * `[minMaf, maxMaf]` and two distinct nucleotides; each genotype is then two independent alleles
 * (Hardy-Weinberg), or unknown with probability [missingRate].
 *
 * With more than one of [subpopulations], the taxa are split into that many contiguous blocks of near-equal size
 * ([subpopulationOf]), and each block draws its own frequency of the minor nucleotide from the Balding-Nichols
 * distribution `Beta(p (1 - F) / F, (1 - p) (1 - F) / F)` with `F` = [fst]. The ancestral `p` is the drawn minor
 * allele frequency, so the sample's minor allele can differ from it. PCs and kinship then separate the blocks. With
 * one subpopulation, or with `fst = 0`, no extra draws are made and the table is the unstructured one.
 *
 * Every draw comes from `kotlin.random.Random(seed)`, used in one fixed order: site by site, then within a site the
 * subpopulation frequencies, then taxon by taxon. The output depends only on the arguments and is the same on every
 * target, because the generator and the Beta draws ([RandomDraws]) use only integer and IEEE arithmetic.
 */
fun simulateGenotypes(
    taxa: Int,
    sites: Int,
    minMaf: Double = 0.05,
    maxMaf: Double = 0.5,
    missingRate: Double = 0.0,
    seed: Long = 0L,
    subpopulations: Int = 1,
    fst: Double = 0.0,
): GenotypeTable {
    require(taxa > 0 && sites > 0) { "taxa and sites must be positive: $taxa x $sites" }
    require(minMaf in 0.0..0.5 && maxMaf in 0.0..0.5) { "allele frequencies must be in [0, 0.5]" }
    require(minMaf <= maxMaf) { "minMaf ($minMaf) is above maxMaf ($maxMaf)" }
    require(missingRate in 0.0..1.0) { "missingRate must be in [0, 1]: $missingRate" }
    require(sites.toLong() * taxa <= Int.MAX_VALUE) { "$taxa taxa x $sites sites is too large to hold in memory" }
    require(subpopulations in 1..taxa) {
        "subpopulations must be between 1 and the number of taxa ($taxa): $subpopulations"
    }
    require(fst >= 0.0 && fst < 1.0) { "fst must be in [0, 1): $fst" }

    val random = Random(seed)
    val draws = RandomDraws(random)
    val structured = subpopulations > 1 && fst > 0.0
    val subpopulation = IntArray(taxa) { subpopulationOf(it, taxa, subpopulations) }
    val frequencies = DoubleArray(subpopulations)
    val chromosome = Chromosome.of(1)
    val nucleotides = byteArrayOf(Allele.A, Allele.C, Allele.G, Allele.T)
    val positions = ArrayList<Position>(sites)
    val genotypes = ByteArray(sites * taxa)
    for (site in 0 until sites) {
        val maf = if (minMaf == maxMaf) minMaf else minMaf + random.nextDouble() * (maxMaf - minMaf)
        val major = nucleotides[random.nextInt(nucleotides.size)]
        var minor = nucleotides[random.nextInt(nucleotides.size)]
        while (minor == major) minor = nucleotides[random.nextInt(nucleotides.size)]
        positions += Position(chromosome, (site + 1) * SIMULATED_SITE_SPACING)
        if (structured) {
            for (k in 0 until subpopulations) frequencies[k] = draws.baldingNichols(maf, fst)
        }
        val offset = site * taxa
        for (taxon in 0 until taxa) {
            val p = if (structured) frequencies[subpopulation[taxon]] else maf
            genotypes[offset + taxon] = if (random.nextDouble() < missingRate) {
                Genotype.UNKNOWN
            } else {
                val first = if (random.nextDouble() < p) minor else major
                val second = if (random.nextDouble() < p) minor else major
                Genotype.of(first, second)
            }
        }
    }
    return InMemoryGenotypeTable.of(TaxaList.of(simulatedTaxa(taxa)), PositionList(positions), genotypes)
}

/** The taxon names [simulateGenotypes] gives [taxa] taxa: `taxon_1` to `taxon_9`, or `taxon_01` and up for 10 or more. */
fun simulatedTaxa(taxa: Int): List<String> = List(taxa) { TAXON_PREFIX + padded(it + 1, taxa) }

/**
 * The 0-based subpopulation of [taxon] when [taxa] taxa are split into [subpopulations] contiguous blocks, the larger
 * blocks first: `floor(taxon * subpopulations / taxa)`.
 */
fun subpopulationOf(taxon: Int, taxa: Int, subpopulations: Int): Int {
    require(taxon in 0 until taxa) { "taxon $taxon is outside 0 until $taxa" }
    require(subpopulations in 1..taxa) { "subpopulations must be between 1 and $taxa: $subpopulations" }
    return (taxon.toLong() * subpopulations / taxa).toInt()
}

/**
 * Which subpopulation each of [simulateGenotypes]'s taxa belongs to: a `<Phenotype>` table of the taxa and one factor,
 * [SUBPOPULATION_FACTOR], whose levels are `P1` to `P<subpopulations>` (padded like the taxa).
 */
fun simulatedSubpopulations(taxa: Int, subpopulations: Int): PhenotypeTable {
    val labels = List(taxa) {
        SUBPOPULATION_PREFIX +
            padded(subpopulationOf(it, taxa, subpopulations) + 1, subpopulations)
    }
    return PhenotypeTable(
        listOf(PhenotypeTable.taxa(simulatedTaxa(taxa)), FactorAttribute.of(SUBPOPULATION_FACTOR, labels)),
    )
}

/** [number] zero-padded to as many digits as [count] has, so names sort in numeric order. */
internal fun padded(number: Int, count: Int): String = number.toString().padStart(count.toString().length, '0')
