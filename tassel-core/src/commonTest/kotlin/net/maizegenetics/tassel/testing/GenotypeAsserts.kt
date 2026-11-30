package net.maizegenetics.tassel.testing

import net.maizegenetics.tassel.genotype.GenotypeTable
import kotlin.test.assertContentEquals
import kotlin.test.assertEquals

/** Asserts that [actual] has the taxa, positions, and genotypes of [expected], site by site. */
fun assertSameGenotypes(expected: GenotypeTable, actual: GenotypeTable, message: String = "") {
    val prefix = if (message.isEmpty()) "" else "$message: "
    assertEquals(expected.taxa.names, actual.taxa.names, "${prefix}taxa")
    assertEquals(expected.positions.toList(), actual.positions.toList(), "${prefix}positions")
    for (site in 0 until expected.numberOfSites) {
        assertContentEquals(expected.siteGenotypes(site), actual.siteGenotypes(site), "${prefix}site $site")
    }
}
