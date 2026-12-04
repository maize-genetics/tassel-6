package net.maizegenetics.tassel.association

/**
 * The order TASSEL 5's compressed MLM clusters a trait's taxa in: `updateMissingWithKinship` collects the observed taxa
 * into a `java.util.HashSet` (default capacity, load factor 0.75) and builds the kinship subset in that set's iteration
 * order. A `Taxon` hashes as its name, so the order is reproducible: by bucket, `(h ^ (h >>> 16)) & (capacity - 1)`
 * for the name's `String.hashCode` `h`, and within a bucket by insertion, where [insertionOrder] is the order TASSEL 5
 * adds them (its observations' order, as its residuals report lists them).
 *
 * A bucket of 8 or more names would be a tree whose iteration order this does not model, so that fails.
 *
 * @see net.maizegenetics.analysis.association.CompressedMLMusingDoubleMatrix.updateMissingWithKinship
 */
internal fun tassel5HashSetOrder(insertionOrder: List<String>): List<String> {
    val names = insertionOrder.distinct()
    var capacity = 16
    while (names.size > capacity / 4 * 3) capacity *= 2
    fun bucket(name: String): Int {
        var h = 0
        for (c in name) h = 31 * h + c.code
        return (h xor (h ushr 16)) and (capacity - 1)
    }
    val buckets = names.groupBy(::bucket)
    check(buckets.values.all { it.size < 8 }) { "a HashSet bucket of 8 or more names is a tree; not modelled" }
    return names.withIndex().sortedWith(compareBy({ bucket(it.value) }, { it.index })).map { it.value }
}

/**
 * A cluster order ([MlmTuning.clusterOrder]) that puts a trait's taxa in TASSEL 5's `HashSet` order, inserting them in
 * the order [observationOrder] gives (each trait's observations as TASSEL 5 lists them; taxa it does not list keep
 * their place after the listed ones).
 */
internal fun tassel5ClusterOrder(observationOrder: List<String>): (List<String>) -> List<String> = { taxa ->
    val present = taxa.toSet()
    val listed = observationOrder.filter { it in present }.distinct()
    tassel5HashSetOrder(listed + taxa.filter { it !in listed.toSet() })
}
