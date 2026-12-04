package net.maizegenetics.tassel.stats.mixed

import net.maizegenetics.tassel.distance.DistanceMatrix
import kotlin.math.max

/**
 * TASSEL 5's UPGMA tree of a distance matrix and its cut into groups, as compressed MLM clusters taxa (tassel-6#199).
 *
 * The tree is PAL's `UPGMATree`: repeatedly join the closest pair of clusters, the first such pair in row-major order of
 * the clusters (each cluster takes the position of its first taxon, so ties go to the pair whose taxa come first), and
 * give the joined cluster the size-weighted average of its parts' distances to every other cluster. The last two
 * clusters are the root's children. Branch lengths are `d / 2` minus the child's merge height, and node heights are
 * PAL's `lengths2Heights`: the root's is its longest path to a leaf, and every other node's is its parent's height
 * less its branch length. Heights are computed exactly that way, with the same rounding, because [groups] compares them.
 *
 * Each step finds the closest pair from per-row minima kept up to date instead of PAL's full `O(n^2)` scan; a row's
 * minimum is its first smallest entry, and the first row holding the smallest minimum gives the pair, which is the pair
 * PAL's scan finds. A tie, and so the tree, depends on the order of the taxa.
 *
 * @see net.maizegenetics.taxa.tree.UPGMATree
 * @see net.maizegenetics.taxa.tree.TreeClusters
 * @see net.maizegenetics.taxa.tree.NodeUtils.lengths2Heights
 */
internal class UpgmaTree private constructor(
    /** Number of leaves; nodes `0 until taxa` are the leaves, the rest internal nodes in the order they were made. */
    val taxa: Int,
    /** The parent of every node, `-1` for the root (the last node). */
    private val parent: IntArray,
    /** The height of every node. */
    private val height: DoubleArray,
    /** The two children of each internal node `taxa + i`, at `2 i` and `2 i + 1`. */
    private val children: IntArray,
) {
    /** The heights of the `taxa - 1` internal nodes, ascending. */
    private val sortedHeights: DoubleArray = height.copyOfRange(taxa, height.size).also { it.sort() }

    /** The leaves from left to right, which is the order of PAL's external nodes (a postorder walk). */
    private val leafOrder: IntArray = IntArray(taxa).also { order ->
        var count = 0
        forEachLeaf(height.size - 1) { order[count++] = it }
    }

    /**
     * The group of every taxon when the tree is cut into [count] groups, as TASSEL 5's `TreeClusters.getGroups`: one
     * group for 1, every taxon its own for [taxa], and otherwise every node no higher than the `count`-th highest
     * internal node joins its parent's group, so ties in height can leave fewer than [count] groups. Leaves are visited
     * in PAL's order; groups are numbered in that order, without the gap TASSEL 5 leaves when rounding makes a node lower
     * than its child and a later leaf takes over an earlier one's group.
     *
     * @throws IllegalArgumentException when [count] is not in `1..taxa`
     */
    fun groups(count: Int): IntArray {
        require(count in 1..taxa) { "the tree of $taxa taxa cannot be cut into $count groups" }
        if (count == 1) return IntArray(taxa)
        if (count == taxa) return IntArray(taxa) { it }
        val limit = sortedHeights[taxa - 1 - count]
        val group = IntArray(taxa) { -1 }
        var next = 0
        for (t in leafOrder) {
            if (group[t] >= 0) continue
            var top = t
            while (parent[top] >= 0 && height[parent[top]] <= limit) top = parent[top]
            val label = next++
            forEachLeaf(top) { group[it] = label }
        }
        val compact = IntArray(next) { -1 }
        var used = 0
        for (t in leafOrder) {
            if (compact[group[t]] < 0) compact[group[t]] = used++
        }
        return IntArray(taxa) { compact[group[it]] }
    }

    /** Calls [action] on every leaf below [node], left to right. */
    private inline fun forEachLeaf(node: Int, action: (Int) -> Unit) {
        val stack = ArrayList<Int>()
        stack += node
        while (stack.isNotEmpty()) {
            val x = stack.removeAt(stack.size - 1)
            if (x < taxa) {
                action(x)
            } else {
                stack += children[2 * (x - taxa) + 1]
                stack += children[2 * (x - taxa)]
            }
        }
    }

    companion object {
        /**
         * The tree TASSEL 5's compressed MLM builds from a kinship: UPGMA on the distance `c - K`, where `c` is the
         * largest diagonal element if it is above 2, else 2 if it is above 1, else 1, each distance stored as a `Float`
         * as TASSEL 5's distance matrix stores it.
         *
         * @see net.maizegenetics.analysis.association.CompressedMLMusingDoubleMatrix.calculateDistanceFromKin
         */
        fun ofKinship(kinship: DistanceMatrix): UpgmaTree {
            val n = kinship.numberOfTaxa
            var largest = kinship.distance(0, 0).toDouble()
            for (i in 0 until n) largest = max(largest, kinship.distance(i, i).toDouble())
            val c = when {
                largest > 2.0 -> largest
                largest > 1.0 -> 2.0
                else -> 1.0
            }
            return of(n) { row, column -> (c - kinship.distance(row, column).toDouble()).toFloat().toDouble() }
        }

        /**
         * The UPGMA tree of the [size] by [size] symmetric distances [distance], which is read for `row > column` only.
         *
         * @throws IllegalArgumentException when [size] is below 2 or a distance is not finite
         */
        fun of(size: Int, distance: (row: Int, column: Int) -> Double): UpgmaTree {
            require(size >= 2) { "a UPGMA tree needs at least 2 taxa, not $size" }
            val n = size
            // Lower triangle by cluster: a cluster is named by its first taxon, which is also its position.
            val d = DoubleArray(n * (n - 1) / 2)
            for (row in 1 until n) {
                for (column in 0 until row) {
                    val value = distance(row, column)
                    require(value.isFinite()) { "the distance between taxa $row and $column is $value" }
                    d[row * (row - 1) / 2 + column] = value
                }
            }
            fun index(a: Int, b: Int) = if (a > b) a * (a - 1) / 2 + b else b * (b - 1) / 2 + a

            val nodes = 2 * n - 1
            val parent = IntArray(nodes) { -1 }
            val branch = DoubleArray(nodes)
            val children = IntArray(2 * (n - 1))
            val node = IntArray(n) { it }
            val clusterHeight = DoubleArray(n)
            val clusterSize = IntArray(n) { 1 }
            // Active clusters as a linked list in position order.
            val next = IntArray(n) { if (it + 1 < n) it + 1 else -1 }
            val previous = IntArray(n) { it - 1 }
            val rowMin = DoubleArray(n)
            val rowArg = IntArray(n)

            fun scanRow(a: Int) {
                var j = next[a]
                if (j < 0) {
                    rowArg[a] = -1
                    return
                }
                var best = d[index(a, j)]
                var arg = j
                j = next[j]
                while (j >= 0) {
                    val value = d[index(a, j)]
                    if (value < best) {
                        best = value
                        arg = j
                    }
                    j = next[j]
                }
                rowMin[a] = best
                rowArg[a] = arg
            }
            for (a in 0 until n) scanRow(a)

            var first = 0
            var clusters = n
            var made = n
            while (true) {
                var a = -1
                var best = 0.0
                var i = first
                while (i >= 0) {
                    if (rowArg[i] >= 0 && (a < 0 || rowMin[i] < best)) {
                        a = i
                        best = rowMin[i]
                    }
                    i = next[i]
                }
                val b = rowArg[a]
                val dab = d[index(a, b)]
                branch[node[a]] = dab / 2.0 - clusterHeight[a]
                branch[node[b]] = dab / 2.0 - clusterHeight[b]
                val joined = made++
                parent[node[a]] = joined
                parent[node[b]] = joined
                children[2 * (joined - n)] = node[a]
                children[2 * (joined - n) + 1] = node[b]
                if (clusters == 2) break

                val sum = (clusterSize[a] + clusterSize[b]).toDouble()
                val wa = clusterSize[a] / sum
                val wb = clusterSize[b] / sum
                var k = first
                while (k >= 0) {
                    if (k != a && k != b) d[index(k, a)] = wa * d[index(k, a)] + wb * d[index(k, b)]
                    k = next[k]
                }
                clusterHeight[a] = dab / 2.0
                clusterSize[a] += clusterSize[b]
                node[a] = joined
                // Cluster b leaves the list.
                if (previous[b] >= 0) next[previous[b]] = next[b] else first = next[b]
                if (next[b] >= 0) previous[next[b]] = previous[b]
                clusters--

                k = first
                while (k >= 0) {
                    when {
                        k < a ->
                            if (rowArg[k] == a || rowArg[k] == b) {
                                scanRow(k)
                            } else {
                                val value = d[index(k, a)]
                                if (value < rowMin[k] || (value == rowMin[k] && a < rowArg[k])) {
                                    rowMin[k] = value
                                    rowArg[k] = a
                                }
                            }
                        k == a -> scanRow(a)
                        k < b -> if (rowArg[k] == b) scanRow(k)
                        else -> break
                    }
                    k = next[k]
                }
            }

            // PAL's lengths2Heights: the root's height is its longest path to a leaf; each node's is its parent's less
            // its branch. Children are made before their parents, so one pass up and one pass down suffice.
            val path = DoubleArray(nodes)
            for (x in n until nodes) {
                var longest = Double.NEGATIVE_INFINITY
                for (c in 0..1) {
                    val child = children[2 * (x - n) + c]
                    longest = max(branch[child] + path[child], longest)
                }
                path[x] = longest
            }
            val height = DoubleArray(nodes)
            height[nodes - 1] = path[nodes - 1]
            for (x in nodes - 2 downTo 0) height[x] = height[parent[x]] - branch[x]
            return UpgmaTree(n, parent, height, children)
        }
    }
}
