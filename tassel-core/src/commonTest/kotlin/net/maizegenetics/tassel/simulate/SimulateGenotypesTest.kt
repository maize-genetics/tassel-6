package net.maizegenetics.tassel.simulate

import kotlinx.coroutines.test.runTest
import kotlinx.io.Buffer
import kotlinx.io.readByteArray
import net.maizegenetics.tassel.genotype.Genotype
import net.maizegenetics.tassel.genotype.GenotypeTable
import net.maizegenetics.tassel.io.HapMap
import net.maizegenetics.tassel.phenotype.FactorAttribute
import net.maizegenetics.tassel.testing.sha256
import kotlin.test.Test
import kotlin.test.assertEquals
import kotlin.test.assertFailsWith
import kotlin.test.assertNotEquals
import kotlin.test.assertTrue

class SimulateGenotypesTest {
    private suspend fun hapMapSha256(table: GenotypeTable): String =
        sha256(Buffer().also { HapMap.write(table, it) }.readByteArray())

    @Test
    fun theMoveKeepsEveryByteOnEveryTarget() = runTest {
        // SHA-256 of `tassel dev simulate` output from tassel-cli before the simulator moved into tassel-core (#203).
        // jvmTest, wasmJsNodeTest, and linuxX64Test all run this, so a seed gives the same file everywhere.
        assertEquals(
            "e8aff69e309ad9ebc4f3ae7681a167ac76336cde22867f82d457387e2422cb3c",
            hapMapSha256(simulateGenotypes(taxa = 25, sites = 200, seed = 1)),
        )
        assertEquals(
            "e31ae4c27544ff8b4e99c18ca0da8205f6fa2cffe298944eee7e78b9821285a4",
            hapMapSha256(simulateGenotypes(taxa = 25, sites = 200, missingRate = 0.1, seed = 1)),
        )
        assertEquals(
            "703debde8bb1248af717b87a4b46beae13bede2713fc63fe496371b833077ecd",
            hapMapSha256(simulateGenotypes(taxa = 7, sites = 13, minMaf = 0.2, maxMaf = 0.2, seed = 5)),
        )
    }

    @Test
    fun structuredGenotypesArePinnedOnEveryTarget() = runTest {
        // From the JVM. The Beta draws go through PortableMath, so every target must give these bytes.
        val table = simulateGenotypes(taxa = 30, sites = 120, seed = 9, subpopulations = 3, fst = 0.15)
        assertEquals(PINNED_STRUCTURED, hapMapSha256(table))
    }

    @Test
    fun oneSubpopulationOrNoDivergenceIsTheUnstructuredTable() = runTest {
        val plain = hapMapSha256(simulateGenotypes(taxa = 25, sites = 200, seed = 1))
        assertEquals(
            plain,
            hapMapSha256(simulateGenotypes(taxa = 25, sites = 200, seed = 1, subpopulations = 1, fst = 0.3)),
        )
        assertEquals(
            plain,
            hapMapSha256(simulateGenotypes(taxa = 25, sites = 200, seed = 1, subpopulations = 4, fst = 0.0)),
        )
        assertNotEquals(
            plain,
            hapMapSha256(simulateGenotypes(taxa = 25, sites = 200, seed = 1, subpopulations = 4, fst = 0.1)),
        )
    }

    @Test
    fun subpopulationFrequenciesDivergeByTheRequestedFst() {
        // Hudson's estimator, sum (p1 - p2)^2 / sum (p1 (1 - p2) + p2 (1 - p1)), is unbiased for F under Balding-Nichols
        // up to sampling of 500 taxa per block (about +0.001 here). 2,000 sites give a standard error near 0.007.
        for (fst in listOf(0.05, 0.2)) {
            val table =
                simulateGenotypes(taxa = 1_000, sites = 2_000, minMaf = 0.1, seed = 17, subpopulations = 2, fst = fst)
            var between = 0.0
            var total = 0.0
            for (site in 0 until table.numberOfSites) {
                val calls = table.siteGenotypes(site)
                val minor = table.siteStats(site).minorAllele
                val p1 = frequency(calls, 0, 500, minor)
                val p2 = frequency(calls, 500, 1_000, minor)
                between += (p1 - p2) * (p1 - p2)
                total += p1 * (1 - p2) + p2 * (1 - p1)
            }
            val estimate = between / total
            assertTrue(estimate in fst - 0.03..fst + 0.03, "Fst $fst estimated as $estimate")
        }
    }

    @Test
    fun taxaFallIntoContiguousNearEqualBlocks() {
        assertEquals(listOf(0, 0, 0, 0, 1, 1, 1, 2, 2, 2), List(10) { subpopulationOf(it, 10, 3) })
        assertEquals(List(5) { 0 }, List(5) { subpopulationOf(it, 5, 1) })
        assertEquals(List(5) { it }, List(5) { subpopulationOf(it, 5, 5) })
        assertFailsWith<IllegalArgumentException> { subpopulationOf(0, 5, 6) }

        val table = simulatedSubpopulations(taxa = 12, subpopulations = 10)
        assertEquals(simulatedTaxa(12), table.taxaAttribute.names)
        val factor = table.attribute(SUBPOPULATION_FACTOR) as FactorAttribute
        assertEquals((1..10).map { "P" + it.toString().padStart(2, '0') }, factor.levels)
        assertEquals("P01", factor.level(0))
        assertEquals("P10", factor.level(11))
    }

    @Test
    fun impossibleArgumentsAreRefused() {
        assertFailsWith<IllegalArgumentException> { simulateGenotypes(taxa = 4, sites = 4, subpopulations = 5) }
        assertFailsWith<IllegalArgumentException> {
            simulateGenotypes(taxa = 4, sites = 4, subpopulations = 2, fst = 1.0)
        }
        assertFailsWith<IllegalArgumentException> { simulateGenotypes(taxa = 4, sites = 4, fst = -0.1) }
        assertFailsWith<IllegalArgumentException> { simulateGenotypes(taxa = 4, sites = 4, minMaf = 0.4, maxMaf = 0.1) }
    }

    private fun frequency(calls: ByteArray, from: Int, until: Int, allele: Byte): Double {
        var copies = 0
        var alleles = 0
        for (taxon in from until until) {
            val call = calls[taxon]
            if (call == Genotype.UNKNOWN) continue
            if (Genotype.firstAllele(call) == allele) copies++
            if (Genotype.secondAllele(call) == allele) copies++
            alleles += 2
        }
        return copies.toDouble() / alleles
    }

    private companion object {
        const val PINNED_STRUCTURED = "f20b39016dbcc3ab45b4c61ed439c24f8d0d65e5df619b78494c537c27165561"
    }
}
