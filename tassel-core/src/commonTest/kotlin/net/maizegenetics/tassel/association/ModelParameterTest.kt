package net.maizegenetics.tassel.association

import kotlinx.coroutines.test.runTest
import net.maizegenetics.tassel.dataset.DataSet
import net.maizegenetics.tassel.ops.InvalidParametersException
import net.maizegenetics.tassel.ops.ParameterProblem
import net.maizegenetics.tassel.stats.mixed.MixedModelInputs
import kotlin.test.Test
import kotlin.test.assertContains
import kotlin.test.assertEquals
import kotlin.test.assertFailsWith
import kotlin.test.fail
import kotlin.time.Duration.Companion.minutes

/**
 * The `model` parameter of `glm` and `mlm` (tassel-6#208): a formula in place of `traits`, `covariates`, and `factors`,
 * giving the same analysis as the lists it stands for, and never merged with them.
 */
class ModelParameterTest {
    private suspend fun glmInput() = DataSet.of(
        MixedModelInputs.synthetic(),
        MixedModelInputs.phenotype("association/glm_synthetic_traits.txt"),
    )

    private suspend fun mlmInput() = DataSet.of(
        MixedModelInputs.synthetic(),
        MixedModelInputs.syntheticTraits(),
        MixedModelInputs.syntheticKinship(),
    )

    private suspend fun glm(input: DataSet, vararg values: Pair<String, Any?>): AssociationTable =
        glmOperation.run(input, glmOperation.bind(mapOf(*values)))

    private suspend fun mlm(input: DataSet, vararg values: Pair<String, Any?>): AssociationTable =
        mlmOperation.run(input, mlmOperation.bind(mapOf(*values)))

    private fun AssociationTable.rows() =
        records.map { it.toString() }.toList() to effects.map { it.toString() }.toList()

    /** The problems [block] is refused with; `assertFailsWith` cannot run a suspending block. */
    private suspend fun problems(block: suspend () -> Unit): List<ParameterProblem> {
        try {
            block()
        } catch (e: InvalidParametersException) {
            return e.problems
        }
        fail("expected an InvalidParametersException")
    }

    @Test
    fun glmWithAModelEqualsGlmWithTheListsItStandsFor() = runTest(timeout = 5.minutes) {
        val input = glmInput()
        // The formula's order is not TASSEL 5's (factors, then covariates, then the marker); the tests do not change.
        val byModel = glm(input, "model" to "y1 ~ c2 + Marker + grp + c1")
        val byLists = glm(
            input,
            "traits" to listOf("y1"),
            "covariates" to listOf("c2", "c1"),
            "factors" to listOf("grp"),
        )
        assertEquals(byLists.rows(), byModel.rows())
        assertEquals(setOf("y1"), byModel.records.map { it.trait }.toSet())
        assertEquals(byLists.provenance.model, byModel.provenance.model)
        assertEquals("y1 ~ c2 + Marker + grp + c1", byModel.provenance.parameters["model"])

        // With only the marker, no default covariate or factor sneaks in.
        val alone = glm(input, "model" to "y2 ~ Marker")
        val none = emptyList<String>()
        val listed = glm(input, "traits" to listOf("y2"), "covariates" to none, "factors" to none)
        assertEquals(listed.rows(), alone.rows())
    }

    @Test
    fun mlmWithAModelEqualsMlmWithTheListsItStandsFor() = runTest(timeout = 5.minutes) {
        val input = mlmInput()
        val byModel = mlm(input, "model" to "y_lower ~ Marker + c1")
        val byLists = mlm(
            input,
            "traits" to listOf("y_lower"),
            "covariates" to listOf("c1"),
            "factors" to emptyList<String>(),
        )
        assertEquals(byLists.rows(), byModel.rows())
        fun AssociationTable.nullModels() = mixedModels.map {
            listOf(it.trait, it.observations, it.rank, it.delta, it.logLikelihood, it.residuals.toList())
        }
        assertEquals(byLists.nullModels(), byModel.nullModels())
        assertEquals(listOf("y_lower"), byModel.mixedModels.map { it.trait })
    }

    @Test
    fun aModelIsNeverMergedWithTheLists() = runTest {
        val input = glmInput()
        val found = problems {
            glm(input, "model" to "y1 ~ Marker + c1", "traits" to listOf("y1"), "factors" to emptyList<String>())
        }
        assertEquals(listOf("traits", "factors"), found.map { it.parameter })
        assertContains(found[0].message, "give either model or traits, not both")
        assertContains(found[1].message, "already names the factors")

        val mlmFound = problems {
            mlm(mlmInput(), "model" to "y_lower ~ Marker", "covariates" to listOf("c1"))
        }
        assertEquals(listOf("covariates"), mlmFound.map { it.parameter })
    }

    @Test
    fun theModelMustTestTheMarkerAndKeepTheIntercept() = runTest {
        val input = glmInput()
        val noMarker = problems { glm(input, "model" to "y1 ~ c1") }.single()
        assertEquals("model", noMarker.parameter)
        assertContains(noMarker.message, "glm tests a marker in every model, so the formula needs Marker")
        assertContains(noMarker.message, "'y1 ~ c1 + Marker'")

        val noIntercept = problems { mlm(mlmInput(), "model" to "y_lower ~ Marker + c1 - 1") }.single()
        assertEquals("model", noIntercept.parameter)
        assertContains(noIntercept.message, "mlm fits an intercept in every model")
        assertContains(noIntercept.message, "(column 23)")

        // Every problem at once: the list given with the model, and both of the formula's.
        val both = problems { glm(input, "model" to "y1 ~ 0 + c1", "covariates" to listOf("c1")) }
        assertEquals(listOf("covariates", "model", "model"), both.map { it.parameter })
    }

    @Test
    fun formulaErrorsAreProblemsOfTheModelParameter() = runTest {
        val input = glmInput()
        val syntax = problems { glm(input, "model" to "y1 ~ Marker + grp:c1") }.single()
        assertEquals("model", syntax.parameter)
        assertContains(syntax.message, "The interaction 'grp:c1' at column 18 is not supported yet")

        // A name is checked against the phenotype joined with the genotypes, after the syntax.
        val unknown = problems { glm(input, "model" to "y1 ~ Marker + c3") }.single()
        assertEquals("model", unknown.parameter)
        assertContains(unknown.message, "'c3' at column 15 is not an attribute of")
        assertContains(unknown.message, "its numeric attributes are y2, c1, c2, and its factor attributes are grp")

        val factorTrait = problems { glm(input, "model" to "grp ~ Marker") }.single()
        assertContains(factorTrait.message, "The trait 'grp' at column 1 must be numeric, not factor")
    }

    @Test
    fun theSpecHelperChecksBeforeAnyData() {
        val lists = associationSpec("glm", null, listOf("a"), null, emptyList())
        assertEquals(AssociationSpec(listOf("a"), null, emptyList()), lists)
        val spec = associationSpec("glm", "y ~ Marker + x", null, null, null)
        assertEquals("y", spec.model?.response)
        assertFailsWith<IllegalArgumentException> { AssociationSpec(traits = listOf("y"), model = spec.model) }
        val error = assertFailsWith<InvalidParametersException> { associationSpec("mlm", "y ~", null, null, null) }
        assertEquals("mlm", error.operationId)
        assertContains(error.problems.single().message, "Expected a term at the end of the formula")
    }
}
