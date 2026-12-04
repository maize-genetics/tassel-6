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
 * A compressed incidence ([compress], TASSEL 5's compressed MLM) maps each observation to the group of its taxon
 * instead, and the random effect is over the groups: `Z` has one column per group and `K` is the group kinship, the
 * mean of [kinship] over the member pairs of two groups. The random effect's columns are its *levels*: the taxa, or the
 * groups when compressed.
 *
 * @see net.maizegenetics.analysis.association.CompressedMLMusingDoubleMatrix
 * @see net.maizegenetics.analysis.association.CompressedDoubleMatrix
 */
class KinshipIncidence private constructor(
    /** The kinship over the observed taxa, rows in order of first appearance. */
    val kinship: DistanceMatrix,
    private val taxon: IntArray,
    /** The group of each taxon, or null when not compressed. */
    private val groupOfTaxon: IntArray? = null,
    /** The lower triangle of the group kinship, row by row, or null when not compressed. */
    private val groupKinship: DoubleArray? = null,
) {
    /** Number of observations, the rows of `Z`. */
    val observations: Int get() = taxon.size

    /** Number of distinct taxa, the order of [kinship]. */
    val taxa: Int get() = kinship.numberOfTaxa

    /** True when some taxon has more than one observation. */
    val isReplicated: Boolean get() = taxa < observations

    /** True when the taxa are clustered into groups ([compress]). */
    val isCompressed: Boolean get() = groupOfTaxon != null

    /** Number of groups when compressed, else 0. */
    val groups: Int = groupOfTaxon?.let { (it.maxOrNull() ?: -1) + 1 } ?: 0

    /** The columns of `Z`: the groups when compressed, else the taxa. */
    val levels: Int get() = if (isCompressed) groups else taxa

    /** True when `Z` is the identity, so `Z K Z'` is the kinship over the levels itself. */
    val isIdentity: Boolean get() = !isCompressed && !isReplicated

    /** The row of [kinship] that observation [observation] belongs to. */
    fun taxonOf(observation: Int): Int {
        require(observation in taxon.indices) { "observation $observation is outside 0 until $observations" }
        return taxon[observation]
    }

    /** The level (the column of `Z`) that observation [observation] belongs to: its group, or its taxon. */
    fun levelOf(observation: Int): Int {
        val t = taxonOf(observation)
        return groupOfTaxon?.get(t) ?: t
    }

    /** Element ([row], [column]) of the kinship over the levels: the group kinship when compressed, else [kinship]. */
    fun level(row: Int, column: Int): Double {
        val values = groupKinship ?: return kinship.distance(row, column).toDouble()
        if (row !in 0 until groups) throw IndexOutOfBoundsException("Row $row of $groups groups")
        if (column !in 0 until groups) throw IndexOutOfBoundsException("Column $column of $groups groups")
        val lower = maxOf(row, column)
        return values[lower * (lower + 1) / 2 + minOf(row, column)]
    }

    /** Element ([row], [column]) of `Z K Z'`: the kinship between the levels of two observations. */
    fun covariance(row: Int, column: Int): Double {
        val values = groupKinship ?: return kinship.distance(taxon[row], taxon[column]).toDouble()
        val groups = groupOfTaxon!!
        val a = groups[taxon[row]]
        val b = groups[taxon[column]]
        val lower = maxOf(a, b)
        return values[lower * (lower + 1) / 2 + minOf(a, b)]
    }

    /** `trace(K) / levels` for the kinship over the levels, the scale `sigma_g^2` and `h^2` are relative to (ADR-0028). */
    val meanDiagonal: Double
        get() {
            var sum = 0.0
            for (t in 0 until levels) sum += level(t, t)
            return sum / levels
        }

    /** `trace(Z K Z') / observations`; equal to [meanDiagonal] when `Z` is the identity. */
    val observationMeanDiagonal: Double
        get() {
            var sum = 0.0
            for (i in 0 until observations) sum += covariance(i, i)
            return sum / observations
        }

    /**
     * This incidence with the taxa clustered: taxon `t` of [kinship] joins group [groupOfTaxon]`[t]`, and the random
     * effect is over the groups. The group kinship is TASSEL 5's `avg`: for groups `a` and `b`, the mean of
     * [kinship] over every pair of a member of `a` and a member of `b`, self-pairs included, summed in row order as
     * `CompressedDoubleMatrix.getCompressedMatrix` sums it.
     *
     * @throws IllegalArgumentException when [groupOfTaxon] does not give one group in `0 until g` to every taxon with
     *   every group used, or when this incidence is already compressed
     */
    fun compress(groupOfTaxon: IntArray): KinshipIncidence {
        require(!isCompressed) { "the incidence is already compressed" }
        require(groupOfTaxon.size == taxa) { "${groupOfTaxon.size} groups given for $taxa taxa" }
        val count = (groupOfTaxon.maxOrNull() ?: -1) + 1
        val members = Array(count) { ArrayList<Int>() }
        for ((t, g) in groupOfTaxon.withIndex()) {
            require(g >= 0) { "taxon $t has the negative group $g" }
            members[g] += t
        }
        require(members.all { it.isNotEmpty() }) { "every group in 0 until $count needs a member" }
        val values = DoubleArray(count * (count + 1) / 2)
        for (a in 0 until count) {
            for (b in a until count) {
                var total = 0.0
                for (t1 in members[a]) {
                    for (t2 in members[b]) total += kinship.distance(t1, t2).toDouble()
                }
                values[b * (b + 1) / 2 + a] = total / (members[a].size.toDouble() * members[b].size)
            }
        }
        return KinshipIncidence(kinship, taxon, groupOfTaxon.copyOf(), values)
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
