package net.maizegenetics.tassel.app.state

import kotlinx.coroutines.test.runTest
import net.maizegenetics.tassel.app.data.readGenotypes
import net.maizegenetics.tassel.app.data.readKinship
import net.maizegenetics.tassel.app.data.readPhenotype
import net.maizegenetics.tassel.app.testing.SMALL_HAPMAP
import net.maizegenetics.tassel.app.testing.TextGenotypeFile
import net.maizegenetics.tassel.app.testing.kinshipText
import net.maizegenetics.tassel.app.testing.phenotypeText
import net.maizegenetics.tassel.dataset.DataSet
import net.maizegenetics.tassel.join.joinGenotypePhenotypeOperation
import net.maizegenetics.tassel.ops.TasselOperations
import kotlin.test.Test
import kotlin.test.assertEquals
import kotlin.test.assertFalse
import kotlin.test.assertTrue

/**
 * Which operations a selection offers, and what a multi-selection hands the engine (#201). Every rule matches on a
 * descriptor's input type, so nothing here depends on which operations the registry holds beyond `glm` and `mlm`
 * being `DataSet` operations.
 */
class SelectionTest {
    private val operations = TasselOperations.registry.operations.map { it.descriptor }

    private fun offered(vararg selection: Dataset) = operationsFor(operations, selection.toList()).map { it.id }

    private fun ofType(type: String) = operations.filter { it.inputType == type }.map { it.id }

    private suspend fun datasets(): Datasets {
        val genotypes = TextGenotypeFile("g.hmp.txt", SMALL_HAPMAP).readGenotypes()
        val phenotype = TextGenotypeFile(
            "p.txt",
            phenotypeText(mapOf("EarHT" to listOf("1", "2", "3"))),
        ).readPhenotype()
        val kinship = TextGenotypeFile("k.txt", kinshipText()).readKinship()
        val joined = joinGenotypePhenotypeOperation.run(
            DataSet.of(genotypes, phenotype),
            joinGenotypePhenotypeOperation.bind(emptyMap()),
        )
        return Datasets(
            Dataset(1, "g.hmp.txt", DatasetData.Genotypes(genotypes)),
            Dataset(2, "p.txt", DatasetData.Phenotypes(phenotype)),
            Dataset(3, "k.txt", DatasetData.Kinship(kinship)),
            Dataset(4, "g + join", DatasetData.GenotypePhenotype(joined)),
        )
    }

    private class Datasets(val genotypes: Dataset, val phenotype: Dataset, val kinship: Dataset, val joined: Dataset)

    @Test
    fun oneDatasetOffersTheOperationsOfItsType() = runTest {
        val all = datasets()

        assertEquals(ofType("GenotypeTable"), offered(all.genotypes))
        assertEquals(ofType("PhenotypeTable"), offered(all.phenotype))
        // A kinship alone is an input, not something to analyze: it offers what takes a DistanceMatrix, and no
        // association runs on it without genotypes and phenotypes.
        assertEquals(ofType("DistanceMatrix"), offered(all.kinship))
        for (dataset in listOf(all.genotypes, all.phenotype, all.kinship)) {
            assertFalse("glm" in offered(dataset), dataset.name)
            assertFalse("mlm" in offered(dataset), dataset.name)
        }
    }

    @Test
    fun aJoinedGenotypeAndPhenotypeOffersTheAssociationsOnItsOwn() = runTest {
        val joined = datasets().joined

        // TASSEL 5 runs FixedEffectLMPlugin and MLMPlugin on a joined data set, so a lone pairing offers them.
        assertEquals(ofType("GenotypePhenotype") + ofType(DATASET_INPUT_TYPE), offered(joined))
        assertTrue("glm" in offered(joined))
        assertTrue("mlm" in offered(joined))
    }

    @Test
    fun severalDatasetsOfferTheDataSetOperations() = runTest {
        val all = datasets()

        assertEquals(ofType(DATASET_INPUT_TYPE), offered(all.genotypes, all.phenotype))
        assertEquals(ofType(DATASET_INPUT_TYPE), offered(all.genotypes, all.phenotype, all.kinship))
        assertTrue("mlm" in offered(all.genotypes, all.phenotype, all.kinship))
        assertEquals(emptyList(), offered())
    }

    @Test
    fun aMultiSelectionIsADataSetOfTheCoreValuesInTickOrder() = runTest {
        val all = datasets()

        val dataSet = dataSetOf(listOf(all.kinship, all.genotypes, all.phenotype))

        assertEquals(
            listOf(all.kinship.data.value, all.genotypes.data.value, all.phenotype.data.value),
            dataSet.items,
        )
    }
}
