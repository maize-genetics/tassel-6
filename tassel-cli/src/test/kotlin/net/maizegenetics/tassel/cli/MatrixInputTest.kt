package net.maizegenetics.tassel.cli

import kotlinx.coroutines.runBlocking
import net.maizegenetics.tassel.distance.DistanceMatrix
import kotlin.io.path.writeText
import kotlin.test.Test
import kotlin.test.assertEquals
import kotlin.test.assertIs

/** A square matrix such as a kinship among the `--input` files: told apart by its content, never read as genotypes. */
class MatrixInputTest {
    private val directory = tempDirectory("tassel-matrix-sniff")

    private fun file(name: String, text: String): String = directory.resolve(name).also {
        it.writeText(text)
    }.toString()

    @Test
    fun tassel5sKinshipFilesAreMatrices() {
        // TASSEL 5's tutorial kinship: the count line trails tabs and there is no annotation.
        assertEquals(InputKind.Matrix, sniffInput(testDataPath("tutorial/mdp_kinship.txt")))
        // TASSEL 5's own export, with ## annotations first, as `tassel kinship` writes it too.
        assertEquals(InputKind.Matrix, sniffInput(testDataPath("golden/kinship/centered_ibs.txt")))
    }

    @Test
    fun genotypesAndPhenotypesAreNotMatrices() {
        assertEquals(InputKind.Genotype, sniffInput(testDataPath("tutorial/mdp_genotype.hmp.txt")))
        // A VCF also starts with ## lines; the #CHROM line after them is not a count.
        assertEquals(InputKind.Genotype, sniffInput(testDataPath("tutorial/mdp_genotype_w_depth.vcf")))
        assertEquals(InputKind.Phenotype, sniffInput(testDataPath("tutorial/mdp_traits.txt")))
        assertEquals(InputKind.Phenotype, sniffInput(testDataPath("tutorial/mdp_population_structure.txt")))
    }

    @Test
    fun aMatrixWhoseFirstRowRunsPastTheSniffedBytesIsStillAMatrix() {
        val taxa = 600
        val text = buildString {
            append("##Matrix_Type=Centered_IBS\n").append(taxa).append('\n')
            for (row in 0 until taxa) {
                append("taxon_").append(row)
                for (column in 0 until taxa) append('\t').append(if (row == column) "1.0123456" else "-0.0123456")
                append('\n')
            }
        }
        val path = file("wide.txt", text)
        assertEquals(InputKind.Matrix, sniffInput(path))
        val read = runBlocking { readDataSet(listOf(path)) }
        assertIs<DistanceMatrix>(read.items.single())
        assertEquals(taxa, read.distanceMatrices().single().numberOfTaxa)
    }

    @Test
    fun theLayoutDecides() {
        assertEquals(InputKind.Matrix, sniffInput(file("a.txt", "\n##note=x\n\n2\nA 1 0.5\nB 0.5 1\n")))
        assertEquals(InputKind.Matrix, sniffInput(file("b.txt", "1\n811\tNaN\n")))
        assertEquals(InputKind.Matrix, sniffInput(file("c.txt", "0\n")))
        // A count with its rows missing is a matrix the reader then reports, naming the line.
        assertEquals(InputKind.Matrix, sniffInput(file("d.txt", "3\n")))
        // Not a count: a word, a negative number, a number with a second cell, a single-# comment before it.
        assertEquals(InputKind.Genotype, sniffInput(file("e.txt", "taxa\nA 1\n")))
        assertEquals(InputKind.Genotype, sniffInput(file("f.txt", "-2\nA 1 0\nB 0 1\n")))
        assertEquals(InputKind.Genotype, sniffInput(file("g.txt", "2 2\nA 1 0\nB 0 1\n")))
        assertEquals(InputKind.Genotype, sniffInput(file("h.txt", "#CHROM\n2\nA 1 0\nB 0 1\n")))
        // A count followed by a row that is not a name and numbers.
        assertEquals(InputKind.Genotype, sniffInput(file("i.txt", "2\nA one zero\nB 0 1\n")))
        assertEquals(InputKind.Genotype, sniffInput(file("j.txt", "2\nA\nB 0 1\n")))
    }

    @Test
    fun aMalformedMatrixIsReportedByTheMatrixReader() {
        val path = file("short.txt", "2\nA 1 0.5\nB 0.5\n")
        val failure = runCatching { runBlocking { readDataSet(listOf(path)) } }.exceptionOrNull()
        assertIs<IllegalArgumentException>(failure)
        assertEquals("$path: Line 3: expected a name and 2 values, found 1 values after 'B'", failure.message)
    }

    @Test
    fun aDataSetKeepsTheMatrixInInputOrder() = runBlocking {
        val kinship = testDataPath("golden/kinship/centered_ibs.txt")
        val traits = testDataPath("tutorial/mdp_traits.txt")
        val read = readDataSet(listOf(kinship, traits))
        assertEquals(listOf("DistanceMatrix", "PhenotypeTable"), read.items.map { it::class.simpleName })
        assertEquals(281, read.distanceMatrices().single().numberOfTaxa)
    }

    @Test
    fun partsWithDifferentExtensionsShareOneBase() {
        val both = setOf(TEXT_EXTENSION, ".tsv")
        assertEquals("run.glm_stats.txt", outputPath("run.txt", "glm_stats", TEXT_EXTENSION, both))
        assertEquals("run.association.tsv", outputPath("run.txt", "association", ".tsv", both))
        assertEquals("run.glm_stats.txt", outputPath("run.tsv", "glm_stats", TEXT_EXTENSION, both))
        assertEquals("run.association.tsv", outputPath("run", "association", ".tsv", both))
        // Without sibling extensions nothing changes.
        assertEquals("run.txt.association.tsv", outputPath("run.txt", "association", ".tsv"))
    }
}
