package net.maizegenetics.tassel.stats.model

import net.maizegenetics.tassel.phenotype.AttributeType
import net.maizegenetics.tassel.phenotype.FactorAttribute
import net.maizegenetics.tassel.phenotype.NumericAttribute
import net.maizegenetics.tassel.phenotype.PhenotypeAttribute
import net.maizegenetics.tassel.phenotype.PhenotypeTable
import kotlin.random.Random
import kotlin.test.Test
import kotlin.test.assertContains
import kotlin.test.assertEquals
import kotlin.test.assertFailsWith
import kotlin.test.assertFalse
import kotlin.test.assertNull
import kotlin.test.assertTrue

/**
 * [ModelFormula]: the formula front end for [ModelSpec] (tassel-6#208). A formula parses to the spec the phenotype
 * gives its names, a spec formats to a formula that parses back to it, and every error names its column and, for a
 * name, the name.
 */
class ModelFormulaTest {
    private val numeric = listOf("Height", "PC1", "PC2", "plant height", "Marker", "a`b\\c", "1st", "Höhe", "x.y_z")
    private val factors = listOf("Env", "Rep", "field \"B\"")
    private val phenotype = PhenotypeTable(
        buildList<PhenotypeAttribute> {
            add(PhenotypeTable.taxa(listOf("t1", "t2", "t3")))
            numeric.forEachIndexed { i, name ->
                add(NumericAttribute(name, if (i == 0) AttributeType.data else AttributeType.covariate, FloatArray(3)))
            }
            factors.forEach { add(FactorAttribute.of(it, listOf("a", "b", "a"))) }
        },
        name = "formula test",
    )

    private fun spec(text: String): ModelSpec = ModelFormula.parse(text).toModelSpec(phenotype)

    private fun failure(text: String): ModelFormulaException =
        assertFailsWith<ModelFormulaException>(text) { spec(text) }

    /** The 1-based column of the [nth] occurrence of [fragment] in [text]. */
    private fun column(text: String, fragment: String, nth: Int = 1): Int {
        var index = -1
        repeat(nth) { index = text.indexOf(fragment, index + 1) }
        check(index >= 0) { "'$fragment' does not occur $nth times in '$text'" }
        return index + 1
    }

    /** [text] fails at the column of [at] (its [nth] occurrence), with a message that says so and contains [says]. */
    private fun assertFailsAt(text: String, at: String, says: String, nth: Int = 1) {
        val error = failure(text)
        val expected = column(text, at, nth)
        assertEquals(expected, error.column, "column of '$at' in '$text': ${error.message}")
        assertEquals(text, error.formula)
        assertContains(error.message!!, "column $expected")
        assertContains(error.message!!, says)
    }

    @Test
    fun theIssueExampleParsesToTheTypedSpec() {
        val expected = ModelSpec(
            "Height",
            ModelTerm.Intercept,
            ModelTerm.MarkerTerm(),
            ModelTerm.Covariate("PC1"),
            ModelTerm.Covariate("PC2"),
            ModelTerm.Factor("Env", Contrast.treatment),
        )
        assertEquals(expected, spec("Height ~ Marker + PC1 + PC2 + Env"))
        assertEquals(expected, spec("Height~Marker+PC1+PC2+Env"))
        assertEquals(expected, spec("  Height\t~\n  Marker +\n  PC1 + PC2 + Env  "))

        val formula = ModelFormula.parse("Height ~ Marker + PC1 + PC2 + Env")
        assertEquals("Height", formula.response)
        assertEquals(1, formula.responseColumn)
        assertTrue(formula.hasMarker)
        assertTrue(formula.intercept)
        assertNull(formula.interceptColumn)
        assertEquals(
            listOf(
                FormulaTerm.Marker(10),
                FormulaTerm.Attribute("PC1", 19),
                FormulaTerm.Attribute("PC2", 25),
                FormulaTerm.Attribute("Env", 31),
            ),
            formula.terms,
        )
    }

    @Test
    fun oneKeepsTheInterceptAndZeroOrMinusOneRemovesIt() {
        val pc1 = ModelTerm.Covariate("PC1")
        assertEquals(ModelSpec("Height", ModelTerm.Intercept), spec("Height ~ 1"))
        assertEquals(ModelSpec("Height", ModelTerm.Intercept, pc1), spec("Height ~ 1 + PC1"))
        assertEquals(ModelSpec("Height", ModelTerm.Intercept, pc1), spec("Height ~ PC1 + 1"))
        for (text in listOf("Height ~ PC1 - 1", "Height ~ -1 + PC1", "Height ~ 0 + PC1", "Height ~ PC1 + 0")) {
            assertEquals(ModelSpec("Height", pc1), spec(text), text)
        }
        val removed = ModelFormula.parse("Height ~ PC1 - 1")
        assertFalse(removed.intercept)
        assertEquals(column("Height ~ PC1 - 1", "-"), removed.interceptColumn)
        assertEquals(column("Height ~ PC1 + 0", "0"), ModelFormula.parse("Height ~ PC1 + 0").interceptColumn)
        assertFalse(ModelFormula.parse("Height ~ PC1").hasMarker)
    }

    @Test
    fun numericAttributesAreCovariatesAndFactorAttributesAreFactors() {
        // An attribute of any numeric type may be a covariate, a data attribute included.
        assertEquals(
            ModelSpec("PC1", ModelTerm.Intercept, ModelTerm.Covariate("Height"), ModelTerm.Factor("Rep")),
            spec("PC1 ~ Height + Rep"),
        )
    }

    @Test
    fun quotedNamesReachAnyAttribute() {
        assertEquals(
            ModelSpec(
                "plant height",
                ModelTerm.Intercept,
                ModelTerm.Covariate("Marker"),
                ModelTerm.Factor("field \"B\""),
                ModelTerm.Covariate("a`b\\c"),
                ModelTerm.Covariate("1st"),
                ModelTerm.Covariate("Höhe"),
                ModelTerm.Covariate("x.y_z"),
            ),
            spec("`plant height` ~ \"Marker\" + `field \"B\"` + `a\\`b\\\\c` + `1st` + Höhe + x.y_z"),
        )
        // Double quotes work the same way, and an unquoted word that starts with a digit is still a name.
        assertEquals(spec("Height ~ `a\\`b\\\\c` + 1st"), spec("\"Height\" ~ \"a`b\\\\c\" + 1st"))
        // Quoted, Marker is the attribute of that name; bare, it is the marker term.
        assertEquals(ModelSpec("Height", ModelTerm.Intercept, ModelTerm.Covariate("Marker")), spec("Height ~ `Marker`"))
        assertEquals(ModelSpec("Height", ModelTerm.Intercept, ModelTerm.MarkerTerm()), spec("Height ~ Marker"))
    }

    /** Spec to formula to spec, for every spec this test builds: by hand, and 500 at random from a fixed seed. */
    @Test
    fun everySpecRoundTripsThroughItsFormula() {
        val byHand = listOf(
            ModelSpec("Height", ModelTerm.Intercept),
            ModelSpec("Height", ModelTerm.Intercept, ModelTerm.MarkerTerm()),
            ModelSpec("Height", ModelTerm.MarkerTerm()),
            ModelSpec("Height", ModelTerm.Covariate("PC1"), ModelTerm.Factor("Env")),
            ModelSpec(
                "Height",
                ModelTerm.Intercept,
                ModelTerm.MarkerTerm(),
                ModelTerm.Covariate("PC1"),
                ModelTerm.Covariate("PC2"),
                ModelTerm.Factor("Env"),
            ),
            ModelSpec(
                "plant height",
                ModelTerm.Intercept,
                ModelTerm.Covariate("Marker"),
                ModelTerm.Factor("field \"B\""),
            ),
            ModelSpec("a`b\\c", ModelTerm.Covariate("1st"), ModelTerm.MarkerTerm(), ModelTerm.Covariate("Höhe")),
        )
        val random = Random(208)
        val generated = List(500) {
            val response = numeric.random(random)
            val pool = (numeric - response).map { ModelTerm.Covariate(it) } + factors.map { ModelTerm.Factor(it) }
            val terms = pool.shuffled(random).take(random.nextInt(pool.size + 1)).toMutableList<ModelTerm>()
            // The marker term and the attribute Marker share a label, which a spec cannot repeat.
            if (random.nextBoolean() && terms.none { it.label == ModelFormula.MARKER }) {
                terms.add(random.nextInt(terms.size + 1), ModelTerm.MarkerTerm())
            }
            if (terms.isEmpty() || random.nextBoolean()) terms.add(0, ModelTerm.Intercept)
            ModelSpec(response, terms)
        }
        for (expected in byHand + generated) {
            val text = expected.toFormula()
            assertEquals(expected, spec(text), text)
            assertEquals(text, ModelFormula.format(spec(text)), "the formula of a parsed formula is the same text")
        }
    }

    @Test
    fun formattedFormulasAreCanonical() {
        assertEquals("Height ~ Marker + PC1 + Env", spec("Height~Marker+PC1+Env").toFormula())
        assertEquals("Height ~ 1", spec("Height ~ 1").toFormula())
        assertEquals("Height ~ PC1 - 1", spec("Height ~ 0 + PC1").toFormula())
        assertEquals("Height ~ PC1", spec("Height ~ 1 + PC1").toFormula())
        assertEquals(
            "`plant height` ~ `Marker` + `a\\`b\\\\c` + `1st` + `field \"B\"`",
            spec("\"plant height\" ~ \"Marker\" + \"a`b\\\\c\" + `1st` + \"field \\\"B\\\"\"").toFormula(),
        )
        assertEquals("Höhe", ModelFormula.formatName("Höhe"))
        assertEquals("_x.1", ModelFormula.formatName("_x.1"))
        for (name in listOf("1", "0", "1.5", ".x", "Marker", "a b", "a-b", "a:b", "a~b", "a+b")) {
            assertEquals("`$name`", ModelFormula.formatName(name), name)
        }
    }

    @Test
    fun formatRefusesSpecsAFormulaCannotWrite() {
        val refused = listOf(
            ModelSpec("Height", ModelTerm.Covariate("PC1"), ModelTerm.Intercept) to "intercept first",
            ModelSpec("Height", ModelTerm.Intercept, ModelTerm.Factor("Env", Contrast.sum)) to "treatment",
            ModelSpec("Height", ModelTerm.Intercept, ModelTerm.RandomEffect("kinship")) to "random effect",
            ModelSpec("Height", ModelTerm.Intercept, ModelTerm.MarkerTerm("block")) to "marker term",
        )
        for ((spec, says) in refused) {
            val error = assertFailsWith<IllegalArgumentException>(spec.toString()) { spec.toFormula() }
            assertContains(error.message!!, says)
        }
    }

    @Test
    fun syntaxErrorsNameTheirColumn() {
        assertEquals(1, failure("").column)
        assertContains(failure("   ").message!!, "empty")
        val noTilde = failure("Height")
        assertEquals(7, noTilde.column)
        assertContains(noTilde.message!!, "no '~'")

        assertFailsAt("~ Marker", "~", "Expected the trait before '~'")
        assertFailsAt("Height + EarHT ~ Marker", "EarHT", "A model has one trait, and 'EarHT'")
        assertFailsAt("Height ~ Marker ~ PC1", "~", "A formula has one '~'", nth = 2)
        assertFailsAt("Marker ~ PC1", "Marker", "is the marker term, which cannot be the trait")
        assertFailsAt("1 ~ PC1", "1", "Expected the trait at column 1, found '1'")
        assertFailsAt("Height ~ PC1 PC2", "PC2", "Expected '+' or '-'")
        assertFailsAt("Height ~ PC1 + + PC2", "+", "Expected a term", nth = 2)
        assertFailsAt("Height ~ PC1 + PC1", "PC1", "'PC1' at column 16 is already in the model at column 10", nth = 2)
        assertFailsAt("Height ~ Marker + PC1 + Marker", "Marker", "Marker at column 25 is already in the", nth = 2)
        assertFailsAt("Height ~ Marker + Height", "Height", "is the trait, and cannot also be a term", nth = 2)
        assertFailsAt("Height ~ Marker + `Marker`", "`", "has the name of the marker term")
        assertFailsAt("Height ~ `Marker` + Marker", "Marker", "has the name of the attribute 'Marker'", nth = 2)

        assertFailsAt("Height ~ Env:Marker", ":", "The interaction 'Env:Marker' at column 13 is not supported yet")
        assertFailsAt("Height ~ PC1 + Env * Marker", "*", "The interaction 'Env * Marker'")
        assertFailsAt("Height ~ Env:Rep:Marker", ":", "The interaction 'Env:Rep:Marker'")
        val dangling = failure("Height ~ Env:")
        assertEquals(14, dangling.column)
        assertContains(dangling.message!!, "Expected a term after ':' at column 13, found the end of the formula")

        assertFailsAt("Height ~ PC1 - PC2", "-", "removes 'PC2', but only the intercept can be removed")
        assertFailsAt("Height ~ - Marker", "-", "removes Marker")
        assertFailsAt("Height ~ PC1 + 2", "2", "'2' at column 16 is not a term")
        assertFailsAt("Height ~ PC1 - 1.5", "-", "'-1.5' at column 14 is not a term")
        assertFailsAt("Height ~ PC1 - 0", "-", "'-0' at column 14 is not a term")
        assertFailsAt("Height ~ 1 + PC1 - 1", "-", "The intercept is set at column 10 and again at column 18")
        assertFailsAt("Height ~ -1", "-", "The model has no terms")
        assertFailsAt("Height ~ 0", "0", "The model has no terms")

        assertFailsAt("Height ~ PC1 + (1 | Env)", "(", "random effects are not written in a formula")
        assertFailsAt("Height ~ 'PC1'", "'", "quote a name with backticks or double quotes")
        assertFailsAt("Height ~ PC1 / Env", "/", "Unexpected '/'")
        assertFailsAt("Height ~ `PC1 + PC2", "`", "has no closing `")
        assertFailsAt("Height ~ \"\"", "\"", "is empty")
        assertFailsAt("Height ~ `PC1\\`", "`", "has no closing `")

        val atTheEnd = failure("Height ~ Marker +")
        assertEquals(18, atTheEnd.column)
        assertContains(atTheEnd.message!!, "Expected a term at the end of the formula")
        assertEquals(9, failure("Height ~").column)
    }

    @Test
    fun unknownAttributesAreNamedWithTheirColumn() {
        assertFailsAt(
            "Height ~ Marker + PC3",
            "PC3",
            "'PC3' at column 19 is not an attribute of 'formula test'; its numeric attributes are PC1, PC2, " +
                "plant height, Marker, a`b\\c, 1st, Höhe, x.y_z, and its factor attributes are Env, Rep, field \"B\"",
        )
        assertFailsAt("Hieght ~ Marker", "Hieght", "The trait 'Hieght' at column 1 is not an attribute of 'formula")
        assertFailsAt("Height ~ pc1", "pc1", "did you mean 'PC1'?")
        assertFailsAt("Height ~ marker", "marker", "the marker term is written Marker")
        assertFailsAt("height ~ Marker", "height", "did you mean 'Height'?")
        assertFailsAt("Env ~ Marker", "Env", "The trait 'Env' at column 1 must be numeric, not factor")
        assertFailsAt("Taxa ~ Marker", "Taxa", "must be numeric, not taxa")
        assertFailsAt("Height ~ PC1 + Taxa", "Taxa", "'Taxa' at column 16 is the taxa attribute of 'formula test'")

        val bare = PhenotypeTable(
            listOf(PhenotypeTable.taxa(listOf("t1")), NumericAttribute("y", AttributeType.data, FloatArray(1))),
        )
        val error = assertFailsWith<ModelFormulaException> { ModelFormula.parse("y ~ x").toModelSpec(bare) }
        assertContains(error.message!!, "it has no numeric attribute, and it has no factor attribute")
    }
}
