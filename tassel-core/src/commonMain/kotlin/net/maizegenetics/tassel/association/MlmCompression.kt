package net.maizegenetics.tassel.association

import net.maizegenetics.tassel.ops.ProgressReporter
import net.maizegenetics.tassel.ops.report
import net.maizegenetics.tassel.stats.mixed.KinshipIncidence
import net.maizegenetics.tassel.stats.mixed.NullMixedModel
import net.maizegenetics.tassel.stats.mixed.NullModelFit
import net.maizegenetics.tassel.stats.mixed.NullModelOptions
import net.maizegenetics.tassel.stats.mixed.UpgmaTree
import net.maizegenetics.tassel.stats.model.DesignMatrix
import kotlin.math.pow
import kotlin.math.roundToInt

/**
 * TASSEL 5's kinship compression for MLM (`-mlmCompressionLevel`, tassel-6#199): the taxa are clustered by UPGMA on
 * the kinship ([UpgmaTree]) and the random effect is over groups of taxa, with the group kinship the mean over member
 * pairs ([KinshipIncidence.compress]).
 */
internal sealed interface MlmCompression {
    /** The random effect is over the taxa: TASSEL 5's code default, and TASSEL 6's (plan decision Q5). */
    data object None : MlmCompression

    /**
     * The level whose null model has the best REML likelihood, among the uncompressed model and `g = n` then
     * `floor(n * 0.98^e)` groups for `e = 2, 3, ...` while `g > 3` (`n` taxa), keeping a level only when it is strictly
     * better than every earlier one.
     */
    data object Optimum : MlmCompression

    /**
     * `round(n / taxaPerGroup)` groups; [taxaPerGroup] is TASSEL 5's `-mlmCustomCompression`. A value that leaves one
     * group (or none, which TASSEL 5's tree cut fails on) is refused: one group's random effect is the intercept's, so
     * REML cannot separate the variance components.
     */
    data class Custom(val taxaPerGroup: Double) : MlmCompression {
        init {
            // TASSEL 5 accepts a value below 1 and then asks for more groups than taxa, which fails in its tree cut.
            require(taxaPerGroup >= 1.0 && taxaPerGroup.isFinite()) {
                "custom compression is taxa per group and must be finite and at least 1, not $taxaPerGroup"
            }
        }
    }
}

/**
 * One level [MlmCompression.Optimum] tried: a row of TASSEL 5's compression report.
 *
 * @property groups the number of groups asked for, TASSEL 5's `# groups`
 * @property actualGroups the groups the tree's cut gave, fewer than [groups] when merge heights tie at the cut
 * @property compression `taxa / groups`
 * @property logLikelihood the REML log-likelihood of the level's null model, with every constant
 * @property tassel5MinusTwoLogLikelihood TASSEL 5's `-2LnLk`
 */
internal class CompressionLevel(
    val groups: Int,
    val actualGroups: Int,
    val compression: Double,
    val logLikelihood: Double,
    val tassel5MinusTwoLogLikelihood: Double,
    val geneticVariance: Double,
    val residualVariance: Double,
)

/**
 * A trait's null model after compression: the random effect it uses ([incidence], compressed or not), its [fit], the
 * levels [MlmCompression.Optimum] tried in order, and how many of them could not be fit (no row, as in TASSEL 5).
 */
internal class CompressedNullModel(
    val incidence: KinshipIncidence,
    val fit: NullModelFit,
    val levels: List<CompressionLevel>,
    val failedLevels: Int,
)

/**
 * The null model of [design] with the random effect [incidence] compressed as [compression] says, as TASSEL 5's
 * `CompressedMLMusingDoubleMatrix.computeZKZ` and the null-model fit after it.
 *
 * The uncompressed model is fit first; if it fails, nothing is compressed and that failure is the trait's. Under
 * [MlmCompression.Optimum] each level is fit by [NullMixedModel.fit] like any null model and the strictly best REML
 * likelihood wins, the uncompressed model holding the start (TASSEL 5's `g = n` level is the same model, so it never
 * wins). A level whose fit fails has no row and is counted; TASSEL 5 prints `Compression failed` for a level its
 * eigendecomposition does not converge on and has no row for it either. Under [MlmCompression.Custom] a failed fit is
 * the trait's failure.
 *
 * A compressed fit costs `O(g^3)` for `g` groups, not the `O(n^3)` of a decomposition of `Z K Z'`
 * ([net.maizegenetics.tassel.stats.mixed.GroupedSpectrum]), and only the kept model's `n x n` eigenbasis, which the
 * marker tests use, is formed, with [progress].
 *
 * @throws IllegalArgumentException when [MlmCompression.Custom] leaves fewer than 2 groups of [incidence]'s taxa
 *
 * Taxa are clustered in [clusterOrder]'s order of their names when given (UPGMA ties depend on it), else in the order
 * of [incidence]'s kinship, which is their first appearance among the observations. TASSEL 5 clusters them in the
 * iteration order of a `HashSet`, so a tie can resolve differently there (ADR-0029).
 */
internal suspend fun compressedNullModel(
    design: DesignMatrix,
    incidence: KinshipIncidence,
    compression: MlmCompression,
    options: NullModelOptions,
    progress: ProgressReporter = ProgressReporter.None,
    clusterOrder: ((List<String>) -> List<String>)? = null,
): CompressedNullModel {
    val uncompressed = NullMixedModel.fit(design, incidence, options, progress)
    val taxa = incidence.taxa
    if (compression == MlmCompression.None || uncompressed !is NullModelFit.Success) {
        return CompressedNullModel(incidence, uncompressed, emptyList(), 0)
    }
    val tree by lazy { clusterTree(incidence, clusterOrder) }

    if (compression is MlmCompression.Custom) {
        val count = (taxa / compression.taxaPerGroup).roundToInt()
        if (count >= taxa) return CompressedNullModel(incidence, uncompressed, emptyList(), 0)
        require(count >= 2) {
            "custom compression ${compression.taxaPerGroup} leaves $count group(s) of $taxa taxa; one group is " +
                "confounded with the mean, so at most ${taxa / 1.5} taxa per group are usable"
        }
        val compressed = incidence.compress(tree.groups(count))
        val fit = NullMixedModel.fit(design, compressed, options, progress)
        if (fit is NullModelFit.Success) fit.model.prepareRotation(progress)
        return CompressedNullModel(compressed, fit, emptyList(), 0)
    }

    var best: NullModelFit.Success = uncompressed
    var bestIncidence = incidence
    val levels = ArrayList<CompressionLevel>()
    var failed = 0
    val counts = optimumLevels(taxa)
    for (count in counts) {
        progress.report(levels.size + failed, counts.size, "Compressing kinship: $count groups")
        val (fit, used) = if (count == taxa) {
            uncompressed to incidence
        } else {
            val compressed = incidence.compress(tree.groups(count))
            NullMixedModel.fit(design, compressed, options, progress) to compressed
        }
        if (fit is NullModelFit.Success) {
            val model = fit.model
            levels += CompressionLevel(
                groups = count,
                actualGroups = used.levels,
                compression = taxa.toDouble() / count,
                logLikelihood = model.logLikelihood,
                tassel5MinusTwoLogLikelihood = model.tassel5MinusTwoLogLikelihood,
                geneticVariance = model.geneticVariance,
                residualVariance = model.residualVariance,
            )
            if (model.logLikelihood > best.model.logLikelihood) {
                best = fit
                bestIncidence = used
            }
        } else {
            failed++
        }
    }
    progress.report(counts.size, counts.size, "Compressing kinship")
    best.model.prepareRotation(progress)
    return CompressedNullModel(bestIncidence, best, levels, failed)
}

/** TASSEL 5's ratio between successive [MlmCompression.Optimum] levels. */
private const val OPTIMUM_BASE = 0.98

/**
 * The numbers of groups [MlmCompression.Optimum] tries for [taxa] taxa, in order: `taxa`, then `floor(taxa * 0.98^e)`
 * for `e = 2, 3, ...`, each value once, while above 3. Empty for 3 taxa or fewer.
 */
internal fun optimumLevels(taxa: Int): List<Int> {
    val levels = ArrayList<Int>()
    var exponent = 1
    var count = taxa
    while (count > 3) {
        levels += count
        val previous = count
        while (count == previous) count = (taxa * OPTIMUM_BASE.pow(++exponent)).toInt()
    }
    return levels
}

/** The UPGMA tree of [incidence]'s kinship, its taxa in [order]'s order when given, indexed as the kinship is. */
private fun clusterTree(incidence: KinshipIncidence, order: ((List<String>) -> List<String>)?): ClusterTree {
    val kinship = incidence.kinship
    if (order == null) return ClusterTree(UpgmaTree.ofKinship(kinship), null)
    val names = kinship.taxa.names
    val ordered = order(names)
    require(ordered.size == names.size && ordered.toSet() == names.toSet()) {
        "the cluster order must list every taxon once"
    }
    val position = IntArray(ordered.size) { kinship.taxa.indexOf(ordered[it]) }
    val permuted = kinship.subset(ordered).matrix
    return ClusterTree(UpgmaTree.ofKinship(permuted), position)
}

/** A [UpgmaTree] over the kinship's taxa, or over them permuted so that its leaf `i` is taxon [position]`[i]`. */
private class ClusterTree(private val tree: UpgmaTree, private val position: IntArray?) {
    fun groups(count: Int): IntArray {
        val groups = tree.groups(count)
        val map = position ?: return groups
        val result = IntArray(groups.size)
        for (i in groups.indices) result[map[i]] = groups[i]
        return result
    }
}
