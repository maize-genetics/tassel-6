package net.maizegenetics.tassel.simulate

import net.maizegenetics.tassel.association.AnalysisProvenance
import net.maizegenetics.tassel.association.appendLine
import net.maizegenetics.tassel.genotype.Allele
import net.maizegenetics.tassel.genotype.Genotype
import net.maizegenetics.tassel.genotype.GenotypeTable
import net.maizegenetics.tassel.genotype.Nucleotide
import net.maizegenetics.tassel.phenotype.AttributeType
import net.maizegenetics.tassel.phenotype.FactorAttribute
import net.maizegenetics.tassel.phenotype.NumericAttribute
import net.maizegenetics.tassel.phenotype.PhenotypeAttribute
import net.maizegenetics.tassel.phenotype.PhenotypeTable
import net.maizegenetics.tassel.phenotype.TaxaAttribute
import net.maizegenetics.tassel.position.Position
import net.maizegenetics.tassel.table.doubleToString
import kotlin.math.sqrt
import kotlin.random.Random

/** The factor that names each observation's environment when there is more than one. */
const val ENVIRONMENT_FACTOR: String = "Env"

/** The first line of the file [SimulatedPhenotypes.writeTruth] writes. */
const val TRUTH_SCHEMA: String = "#schema=simulation-truth/1"

/** Mixed into the seed so the phenotype draws are not the genotype draws of the same seed. */
/** The 64-bit golden ratio, `0x9E3779B97F4A7C15`. */
private const val PHENOTYPE_STREAM: Long = -0x61C8864680B583EBL

/** The truth file's columns, named as the modern association report (ADR-0027) names them, so the two join. */
internal val TRUTH_COLUMNS = listOf(
    "trait", "marker_index", "marker", "chr", "pos", "effect_allele", "comparison_allele", "allele_frequency", "effect",
)

/**
 * What [simulatePhenotypes] draws.
 *
 * @property traits Number of traits, each with its own causal markers, effects, and residuals.
 * @property heritability The target `h2 = Vg / (Vg + Ve)` of one observation (not of a taxon mean), in `[0, 1]`. A
 *   trait with heritability 0 has no causal markers and residual variance 1.
 * @property causalMarkers Causal markers per trait, chosen among the polymorphic sites.
 * @property effectSd Standard deviation of the normal distribution each causal marker's effect is drawn from.
 * @property replicates Observations of each taxon in each environment.
 * @property environments Environments; with more than one, each adds an effect to all of its observations and the
 *   table gains an [ENVIRONMENT_FACTOR] factor.
 */
data class PhenotypeSimulation(
    val traits: Int = 1,
    val heritability: Double = 0.5,
    val causalMarkers: Int = 10,
    val effectSd: Double = 1.0,
    val replicates: Int = 1,
    val environments: Int = 1,
) {
    init {
        require(traits >= 1) { "traits must be at least 1: $traits" }
        require(heritability in 0.0..1.0) { "heritability must be in [0, 1]: $heritability" }
        require(causalMarkers >= 1) { "causal markers must be at least 1: $causalMarkers" }
        require(effectSd > 0.0 && effectSd.isFinite()) { "effect SD must be positive: $effectSd" }
        require(replicates >= 1) { "replicates must be at least 1: $replicates" }
        require(environments >= 1) { "environments must be at least 1: $environments" }
    }

    /** These options as provenance parameters, under the names the CLI gives them without the dashes. */
    internal fun parameters(): Map<String, String> = linkedMapOf(
        "traits" to traits.toString(),
        "h2" to doubleToString(heritability),
        "causal" to causalMarkers.toString(),
        "effectSd" to doubleToString(effectSd),
        "replicates" to replicates.toString(),
        "environments" to environments.toString(),
    )
}

/**
 * One causal marker of one trait. The genetic value of a taxon is the sum, over its trait's causal markers, of
 * [effect] times the copies (0, 1, or 2) of [effectAllele] the taxon carries.
 *
 * @property site The marker's index in the genotype table.
 * @property effectAllele The minor allele of the site over all taxa: the second most frequent, ties broken by allele
 *   code, as [net.maizegenetics.tassel.genotype.AlleleStats.minorAllele].
 * @property comparisonAllele The major allele.
 * @property alleleFrequency The frequency of [effectAllele] among the site's known alleles.
 * @property effect The effect of one copy of [effectAllele].
 */
class CausalMarker(
    val site: Int,
    val position: Position,
    val effectAllele: Byte,
    val comparisonAllele: Byte,
    val alleleFrequency: Double,
    val effect: Double,
)

/**
 * The truth behind one simulated trait.
 *
 * @property heritability The target.
 * @property realizedHeritability `v(G) / (v(G) + v(E))` over the observations, where `v` is the sample variance, `G`
 *   the genetic values, and `E` the residuals actually drawn (before the values are stored as `Float`).
 * @property geneticVariance The sample variance of the taxa's genetic values.
 * @property residualVariance The variance residuals were drawn with: `geneticVariance (1 - h2) / h2`.
 * @property environmentEffects One effect per environment level, in level order; empty with one environment.
 */
class SimulatedTrait(
    val name: String,
    val heritability: Double,
    val realizedHeritability: Double,
    val geneticVariance: Double,
    val residualVariance: Double,
    val causalMarkers: List<CausalMarker>,
    val environmentEffects: List<Double>,
    geneticValues: DoubleArray,
) {
    private val geneticValues = geneticValues.copyOf()

    /** The genetic value of genotype taxon [taxon]: the sum of its causal markers' effects. */
    fun geneticValue(taxon: Int): Double = geneticValues[taxon]
}

/**
 * Simulated traits and the truth behind them.
 *
 * @property phenotype The `<Phenotype>` table: the taxa, the [ENVIRONMENT_FACTOR] when there are several
 *   environments, and one data attribute per trait.
 * @property traits The truth for each trait, in the table's order.
 * @property environments The environment levels, empty with one environment.
 */
class SimulatedPhenotypes(
    val phenotype: PhenotypeTable,
    val traits: List<SimulatedTrait>,
    val environments: List<String>,
    val options: PhenotypeSimulation,
    val seed: Long,
) {
    /**
     * Writes the truth as a tab-separated file: [TRUTH_SCHEMA]; provenance `##key=value` lines (ADR-0027) with
     * [parameters] (the rest of the run's, such as the genotype simulation's) before this simulation's own and the
     * seed; per trait, `##trait.<name>.heritability`, `realized_heritability`, `genetic_variance`, `residual_variance`,
     * and `environment.<level>` lines; then one row per causal marker in [TRUTH_COLUMNS], by trait and then by site.
     * Numbers are written as Java's `Double.toString`.
     */
    fun writeTruth(out: Appendable, parameters: Map<String, String> = emptyMap()) {
        val provenance = AnalysisProvenance(
            operation = "simulate",
            parameters = parameters + options.parameters(),
            seed = seed,
        )
        out.append(TRUTH_SCHEMA).append('\n')
        provenance.headerLines().forEach { out.append(it).append('\n') }
        for (trait in traits) {
            val key = "##trait.${trait.name}"
            out.append("$key.heritability=${doubleToString(trait.heritability)}\n")
            out.append("$key.realized_heritability=${doubleToString(trait.realizedHeritability)}\n")
            out.append("$key.genetic_variance=${doubleToString(trait.geneticVariance)}\n")
            out.append("$key.residual_variance=${doubleToString(trait.residualVariance)}\n")
            trait.environmentEffects.forEachIndexed { level, effect ->
                out.append("$key.environment.${environments[level]}=${doubleToString(effect)}\n")
            }
        }
        out.appendLine(TRUTH_COLUMNS, '\t')
        for (trait in traits) {
            for (marker in trait.causalMarkers) {
                out.appendLine(
                    listOf(
                        trait.name, marker.site.toString(), marker.position.name, marker.position.chromosome.name,
                        marker.position.position.toString(), Nucleotide.alleleString(marker.effectAllele),
                        Nucleotide.alleleString(marker.comparisonAllele), doubleToString(marker.alleleFrequency),
                        doubleToString(marker.effect),
                    ),
                    '\t',
                )
            }
        }
    }

    /** [writeTruth] into a string. */
    fun truthText(parameters: Map<String, String> = emptyMap()): String = buildString { writeTruth(this, parameters) }
}

/**
 * Simulates [PhenotypeSimulation.traits] quantitative traits for the taxa of [genotypes], with known causal markers,
 * effects, and heritability. Any genotype table works, not only [simulateGenotypes]'s.
 *
 * Each trait, in turn:
 * 1. picks [PhenotypeSimulation.causalMarkers] distinct polymorphic sites at random (a partial Fisher-Yates shuffle of
 *    the site indices that skips monomorphic sites) and sorts them;
 * 2. draws each one's effect from `N(0, effectSd^2)`, in site order, for one copy of the site's minor allele;
 * 3. sums each taxon's genetic value `G`; a genotype with an unknown allele counts as the site's mean dosage;
 * 4. sets the residual variance from the sample variance of `G` over the taxa, `Ve = Vg (1 - h2) / h2`, as GCTA's
 *    `--simu-qt` does, so the realized heritability is near the target in every sample;
 * 5. with several environments, draws each environment's effect from `N(0, Vg + Ve)`;
 * 6. draws one residual from `N(0, Ve)` per observation, and stores `G + environment + residual` as a `Float`.
 *
 * Observations are ordered by environment, then replicate, then taxon in table order. There is no replicate factor:
 * replicates are repeated taxa, as ADR-0023 models them.
 *
 * Draws come from `kotlin.random.Random` seeded from [seed] (mixed with a constant, so they are not the genotype draws
 * of the same seed), through [RandomDraws], so a seed gives the same bits on every target. A trait's draws come after
 * those of the traits before it, so the first traits are the same whatever the number of traits.
 */
fun simulatePhenotypes(
    genotypes: GenotypeTable,
    options: PhenotypeSimulation = PhenotypeSimulation(),
    seed: Long = 0L,
): SimulatedPhenotypes {
    val taxa = genotypes.numberOfTaxa
    require(taxa >= 2) { "simulating a trait needs at least 2 taxa, found $taxa" }
    if (options.heritability > 0.0) {
        require(options.causalMarkers <= genotypes.numberOfSites) {
            "${options.causalMarkers} causal markers asked for, but the genotypes have ${genotypes.numberOfSites} sites"
        }
    }
    val random = Random(seed xor PHENOTYPE_STREAM)
    val draws = RandomDraws(random)
    val environments = if (options.environments > 1) {
        List(options.environments) { "E" + padded(it + 1, options.environments) }
    } else {
        emptyList()
    }
    val perEnvironment = options.replicates * taxa
    val observations = options.environments.toLong() * perEnvironment
    require(observations <= Int.MAX_VALUE) { "$observations observations are too many to hold in memory" }
    val taxonOf = IntArray(observations.toInt()) { it % taxa }

    val traits = List(options.traits) { index ->
        simulateTrait(
            "trait" + padded(index + 1, options.traits),
            genotypes,
            options,
            taxonOf,
            perEnvironment,
            random,
            draws,
        )
    }
    val attributes = ArrayList<PhenotypeAttribute>(traits.size + 2)
    val names = genotypes.taxa.names
    attributes += TaxaAttribute(PhenotypeTable.TAXA, taxonOf.map { names[it] })
    if (environments.isNotEmpty()) {
        attributes += FactorAttribute.of(ENVIRONMENT_FACTOR, taxonOf.indices.map { environments[it / perEnvironment] })
    }
    traits.forEach { attributes += it.second }
    return SimulatedPhenotypes(PhenotypeTable(attributes), traits.map { it.first }, environments, options, seed)
}

private fun simulateTrait(
    name: String,
    genotypes: GenotypeTable,
    options: PhenotypeSimulation,
    taxonOf: IntArray,
    perEnvironment: Int,
    random: Random,
    draws: RandomDraws,
): Pair<SimulatedTrait, NumericAttribute> {
    val h2 = options.heritability
    val genetic = DoubleArray(genotypes.numberOfTaxa)
    val markers = if (h2 > 0.0) causalMarkers(genotypes, options, random, draws, genetic) else emptyList()
    val geneticVariance = if (h2 > 0.0) sampleVariance(genetic.size) { genetic[it] } else 0.0
    require(h2 == 0.0 || geneticVariance > 0.0) {
        "trait $name: every taxon has the same genetic value, so no heritability can be reached"
    }
    val residualVariance = when {
        h2 == 0.0 -> 1.0
        h2 == 1.0 -> 0.0
        else -> geneticVariance * (1.0 - h2) / h2
    }
    val environmentEffects = if (options.environments > 1) {
        val sd = sqrt(geneticVariance + residualVariance)
        List(options.environments) { sd * draws.normal() }
    } else {
        emptyList()
    }
    val residualSd = sqrt(residualVariance)
    val residuals = DoubleArray(taxonOf.size)
    val values = FloatArray(taxonOf.size)
    for (observation in taxonOf.indices) {
        residuals[observation] = residualSd * draws.normal()
        val environment = environmentEffects.getOrElse(observation / perEnvironment) { 0.0 }
        values[observation] = (genetic[taxonOf[observation]] + environment + residuals[observation]).toFloat()
    }
    val vg = sampleVariance(taxonOf.size) { genetic[taxonOf[it]] }
    val ve = sampleVariance(taxonOf.size) { residuals[it] }
    val trait = SimulatedTrait(
        name,
        h2,
        vg / (vg + ve),
        geneticVariance,
        residualVariance,
        markers,
        environmentEffects,
        genetic,
    )
    return trait to NumericAttribute(name, AttributeType.data, values)
}

/** Picks and draws the causal markers of one trait and adds their contributions to [genetic]. */
private fun causalMarkers(
    genotypes: GenotypeTable,
    options: PhenotypeSimulation,
    random: Random,
    draws: RandomDraws,
    genetic: DoubleArray,
): List<CausalMarker> {
    val sites = pickPolymorphicSites(genotypes, options.causalMarkers, random)
    return sites.map { site ->
        val calls = genotypes.siteGenotypes(site)
        val stats = genotypes.siteStats(site)
        val allele = stats.minorAllele
        val frequency = stats.minorAlleleFrequency
        val effect = options.effectSd * draws.normal()
        for (taxon in calls.indices) genetic[taxon] += effect * dosage(calls[taxon], allele, frequency)
        CausalMarker(site, genotypes.positions[site], allele, stats.majorAllele, frequency, effect)
    }
}

/**
 * [count] distinct polymorphic sites, in increasing order: a partial Fisher-Yates shuffle of the site indices,
 * skipping sites with fewer than two alleles.
 */
private fun pickPolymorphicSites(genotypes: GenotypeTable, count: Int, random: Random): IntArray {
    val sites = genotypes.numberOfSites
    val order = IntArray(sites) { it }
    val picked = IntArray(count)
    var found = 0
    var next = 0
    while (found < count && next < sites) {
        val swap = random.nextInt(next, sites)
        val site = order[swap]
        order[swap] = order[next]
        order[next] = site
        next++
        if (genotypes.siteStats(site).alleles.size >= 2) picked[found++] = site
    }
    require(found == count) {
        "only $found of the $sites sites are polymorphic, fewer than the $count causal markers asked for"
    }
    picked.sort()
    return picked
}

/** Copies of [allele] in [genotype], or the mean dosage `2 * frequency` when either allele is unknown. */
private fun dosage(genotype: Byte, allele: Byte, frequency: Double): Double {
    val first = Genotype.firstAllele(genotype)
    val second = Genotype.secondAllele(genotype)
    if (first >= Allele.NUCLEOTIDE_STATES || second >= Allele.NUCLEOTIDE_STATES) return 2.0 * frequency
    return ((if (first == allele) 1 else 0) + (if (second == allele) 1 else 0)).toDouble()
}

/** The sample variance (divisor `n - 1`) of `value(0)` to `value(n - 1)`, in two passes. */
private inline fun sampleVariance(n: Int, value: (Int) -> Double): Double {
    if (n < 2) return 0.0
    var sum = 0.0
    for (i in 0 until n) sum += value(i)
    val mean = sum / n
    var squares = 0.0
    for (i in 0 until n) {
        val d = value(i) - mean
        squares += d * d
    }
    return squares / (n - 1)
}
