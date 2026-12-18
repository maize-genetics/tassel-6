package net.maizegenetics.tassel.stats.mixed

import kotlinx.io.Buffer
import net.maizegenetics.tassel.association.AssociationData
import net.maizegenetics.tassel.association.AssociationSpec
import net.maizegenetics.tassel.dataset.DataSet
import net.maizegenetics.tassel.distance.DistanceMatrices
import net.maizegenetics.tassel.distance.DistanceMatrix
import net.maizegenetics.tassel.genotype.GenotypeTable
import net.maizegenetics.tassel.io.HapMap
import net.maizegenetics.tassel.phenotype.PhenotypeFiles
import net.maizegenetics.tassel.phenotype.PhenotypeTable
import net.maizegenetics.tassel.stats.model.DesignMatrix
import net.maizegenetics.tassel.testing.SuspendLazy
import net.maizegenetics.tassel.testing.TestData

/**
 * The inputs of TASSEL 5's MLM goldens (#195) and the null-model setup of `CompressedMLMusingDoubleMatrix`: per trait,
 * the observations with the trait, every covariate and factor, a genotype row, and a kinship row (TASSEL 5's
 * `updateMissingWithKinship`), the base design in TASSEL 5's order, and the kinship incidence.
 */
internal object MixedModelInputs {
    /**
     * TASSEL 5's tutorial kinship is indefinite on every tutorial observation set (smallest eigenvalue about -0.3% to
     * -0.5% of the largest), so reproducing TASSEL 5 on it takes the explicit opt-in (#196).
     */
    const val TUTORIAL_KINSHIP_TOLERANCE = 1e-2

    val chr9and10 = SuspendLazy { hapmap("tutorial/mdp_genotype_chr9_10.hmp.txt") }
    val synthetic = SuspendLazy { hapmap("association/glm_synthetic.hmp.txt") }
    val traits = SuspendLazy { phenotype("tutorial/mdp_traits.txt") }
    val structure = SuspendLazy { phenotype("tutorial/mdp_population_structure.txt") }
    val replicates = SuspendLazy { phenotype("phenotype/earht_with_rep.txt") }
    val syntheticTraits = SuspendLazy { phenotype("association/mlm_synthetic_traits.txt") }
    val tutorialKinship = SuspendLazy { kinship("tutorial/mdp_kinship.txt") }
    val centeredIbs = SuspendLazy { kinship("golden/kinship/centered_ibs.txt") }
    val syntheticKinship = SuspendLazy { kinship("association/mlm_synthetic_kinship.txt") }
    val syntheticSingular = SuspendLazy { kinship("association/mlm_synthetic_kinship_singular.txt") }

    /** `-excludeLastTrait` on the population structure file drops Q3, since Q1 + Q2 + Q3 = 1. */
    val tutorialSpec = AssociationSpec(covariates = listOf("Q1", "Q2"))

    suspend fun hapmap(path: String): GenotypeTable = HapMap.read(Buffer().also { it.write(TestData.readBytes(path)) })

    suspend fun phenotype(path: String): PhenotypeTable =
        PhenotypeFiles.read(Buffer().also { it.write(TestData.readBytes(path)) }).table

    suspend fun kinship(path: String): DistanceMatrix =
        DistanceMatrices.read(Buffer().also { it.write(TestData.readBytes(path)) })

    /** One trait's null-model inputs. */
    class TraitInputs(val trait: String, val design: DesignMatrix, val incidence: KinshipIncidence)

    /** Every trait of [dataSet] under [spec], against [kinship]. */
    suspend fun traits(
        dataSet: DataSet,
        kinship: DistanceMatrix,
        spec: AssociationSpec = AssociationSpec(),
    ): List<TraitInputs> {
        val data = AssociationData.of(dataSet, spec)
        val phenotype = data.data.phenotype
        return data.traits.indices.map { trait ->
            val observations = data.observations(trait).filter { kinship.taxa.indexOf(phenotype.taxon(it)) >= 0 }
                .toIntArray()
            val design = DesignMatrix.build(data.baseSpec(trait), phenotype, observations)
            val incidence = KinshipIncidence.of(kinship, observations.map { phenotype.taxon(it) })
            TraitInputs(data.traits[trait], design, incidence)
        }
    }
}
