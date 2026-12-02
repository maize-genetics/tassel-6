package net.maizegenetics.tassel.stats.mixed

import net.maizegenetics.tassel.distance.DistanceMatrix

/**
 * The random effect of a mixed model (ADR-0026, ADR-0028): a kinship `K` over the taxa that have observations, and
 * the incidence `Z` that maps each observation to its taxon, so the genetic covariance of the observations is
 * `sigma_g^2 Z K Z'`.
 *
 * [kinship] is the source matrix subset to the observed taxa by name, in order of first appearance among the
 * observations (ADR-0026). Without replicated taxa every observation is its own taxon in that same order, so `Z` is
 * the identity and `Z K Z'` is [kinship] itself; `Z` is never formed in either case. Values stay as the kinship file
 * stored them (`Float`, ADR-0020) and are widened to `Double` when read.
 *
 * @see net.maizegenetics.analysis.association.CompressedMLMusingDoubleMatrix
 */
class KinshipIncidence private constructor(
    /** The kinship over the observed taxa, rows in order of first appearance. */
    val kinship: DistanceMatrix,
    private val taxon: IntArray,
) {
    /** Number of observations, the rows of `Z`. */
    val observations: Int get() = taxon.size

    /** Number of distinct taxa, the columns of `Z` and the order of [kinship]. */
    val taxa: Int get() = kinship.numberOfTaxa

    /** True when some taxon has more than one observation, so `Z` is not the identity. */
    val isReplicated: Boolean get() = taxa < observations

    /** The row of [kinship] that observation [observation] belongs to. */
    fun taxonOf(observation: Int): Int {
        require(observation in taxon.indices) { "observation $observation is outside 0 until $observations" }
        return taxon[observation]
    }

    /** Element ([row], [column]) of `Z K Z'`: the kinship between the taxa of two observations. */
    fun covariance(row: Int, column: Int): Double = kinship.distance(taxon[row], taxon[column]).toDouble()

    /** `trace(K) / taxa`, the scale `sigma_g^2` and `h^2` are relative to (ADR-0028). */
    val meanDiagonal: Double
        get() {
            var sum = 0.0
            for (t in 0 until taxa) sum += kinship.distance(t, t).toDouble()
            return sum / taxa
        }

    /** `trace(Z K Z') / observations`; equal to [meanDiagonal] without replicated taxa. */
    val observationMeanDiagonal: Double
        get() {
            var sum = 0.0
            for (t in taxon) sum += kinship.distance(t, t).toDouble()
            return sum / observations
        }

    companion object {
        /**
         * The incidence of observations whose taxa are [observationTaxa], one name per observation, against
         * [kinship]. Names match exactly, case included (ADR-0024).
         *
         * @throws IllegalArgumentException when there are no observations or a name is not in [kinship]; the message
         *   names the missing taxa. Leaving such observations out, and counting them, is the caller's job (ADR-0026).
         */
        fun of(kinship: DistanceMatrix, observationTaxa: List<String>): KinshipIncidence {
            require(observationTaxa.isNotEmpty()) { "a mixed model needs at least one observation" }
            val order = LinkedHashMap<String, Int>()
            val taxon = IntArray(observationTaxa.size) { order.getOrPut(observationTaxa[it]) { order.size } }
            val subset = kinship.subset(order.keys.toList())
            return KinshipIncidence(subset.matrix, taxon)
        }
    }
}
