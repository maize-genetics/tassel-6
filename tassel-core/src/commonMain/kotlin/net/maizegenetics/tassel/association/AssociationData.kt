package net.maizegenetics.tassel.association

import kotlinx.coroutines.currentCoroutineContext
import net.maizegenetics.tassel.dataset.DataSet
import net.maizegenetics.tassel.join.GenotypePhenotype
import net.maizegenetics.tassel.join.JoinOptions
import net.maizegenetics.tassel.join.JoinType
import net.maizegenetics.tassel.join.alignGenotypePhenotype
import net.maizegenetics.tassel.join.joinPhenotypes
import net.maizegenetics.tassel.ops.InvalidParametersException
import net.maizegenetics.tassel.ops.ParameterProblem
import net.maizegenetics.tassel.ops.ProgressReporter
import net.maizegenetics.tassel.phenotype.AttributeType
import net.maizegenetics.tassel.phenotype.FactorAttribute
import net.maizegenetics.tassel.phenotype.NumericAttribute
import net.maizegenetics.tassel.phenotype.PhenotypeTable
import net.maizegenetics.tassel.stats.model.Contrast
import net.maizegenetics.tassel.stats.model.ModelFormula
import net.maizegenetics.tassel.stats.model.ModelFormulaException
import net.maizegenetics.tassel.stats.model.ModelSpec
import net.maizegenetics.tassel.stats.model.ModelTerm

/**
 * Which attributes of the phenotype an association analysis uses. A null list takes TASSEL 5's default: every `data`
 * attribute is a trait, every `covariate` attribute and every `factor` attribute is a fixed effect
 * (`AbstractFixedEffectLM` builds the model from `attributeListOfType`).
 *
 * A named list may also pick a numeric attribute of any type as a covariate, or a factor attribute as a factor. An empty
 * list means none.
 *
 * A [model] formula is the other way to say the same thing (tassel-6#208): its trait, and its numeric and factor
 * attributes as covariates and factors, each in formula order. The three lists are then `null`; [associationSpec]
 * refuses a mix rather than merge them.
 */
internal data class AssociationSpec(
    val traits: List<String>? = null,
    val covariates: List<String>? = null,
    val factors: List<String>? = null,
    val model: ModelFormula? = null,
) {
    init {
        require(model == null || (traits == null && covariates == null && factors == null)) {
            "A model formula sets the trait, covariates, and factors; the lists must be null"
        }
    }
}

/**
 * The [AssociationSpec] of `glm` or `mlm` from their `model`, `traits`, `covariates`, and `factors` parameters
 * (tassel-6#208).
 *
 * A `model` takes the place of the three lists, so giving any of them with it is an error on that list: the two are
 * never merged. The formula must contain `Marker`, since both analyses test a marker in every model, and keep the
 * intercept, which both always fit. Whatever the formula's order, the model is fitted in TASSEL 5's order (the mean,
 * the factors, the covariates, then the marker), and the marker test does not depend on it. The names are checked
 * against the phenotype later, by [resolveRoles].
 *
 * @throws InvalidParametersException listing every problem, each against its parameter.
 */
internal fun associationSpec(
    operation: String,
    model: String?,
    traits: List<String>?,
    covariates: List<String>?,
    factors: List<String>?,
): AssociationSpec {
    if (model == null) return AssociationSpec(traits, covariates, factors)
    val problems = ArrayList<ParameterProblem>()
    for ((parameter, value, what) in listOf(
        Triple("traits", traits, "trait"),
        Triple("covariates", covariates, "covariates"),
        Triple("factors", factors, "factors"),
    )) {
        if (value != null) {
            problems += ParameterProblem(
                parameter,
                "The model formula already names the $what; give either model or $parameter, not both",
            )
        }
    }
    val formula = try {
        ModelFormula.parse(model)
    } catch (e: ModelFormulaException) {
        problems += ParameterProblem("model", e.message!!)
        null
    }
    if (formula != null && !formula.hasMarker) {
        problems += ParameterProblem(
            "model",
            "$operation tests a marker in every model, so the formula needs ${ModelFormula.MARKER}, as in " +
                "'${formula.text.trim()} + ${ModelFormula.MARKER}'",
        )
    }
    if (formula != null && !formula.intercept) {
        problems += ParameterProblem(
            "model",
            "$operation fits an intercept in every model, as TASSEL 5 does, so the formula cannot remove it " +
                "(column ${formula.interceptColumn})",
        )
    }
    if (problems.isNotEmpty()) throw InvalidParametersException(operation, problems)
    return AssociationSpec(model = formula)
}

/**
 * What a GLM or MLM run needs from its inputs (ADR-0026): the genotypes aligned with the phenotype by taxon name, the
 * traits and fixed effects, and for each trait the base observation set, which is the observations where the trait,
 * every covariate, and every factor are present (and that have a genotype row).
 *
 * Genotypes are never copied. A marker's own missing calls are not handled here: they drop observations from that
 * marker's test only, in the [MarkerSource].
 *
 * @property data The aligned genotypes and phenotype; observations are its phenotype rows.
 * @property traits Trait names, in the order results follow.
 * @property covariates Covariate names, in model order.
 * @property factors Factor names, in model order.
 * @property excludedObservations For each trait, the observations left out of its base set, by reason: `trait`,
 * `covariate`, `factor` (the first missing value found, in that order), or `genotype` (no genotype row).
 * @see net.maizegenetics.analysis.association.AbstractFixedEffectLM
 */
internal class AssociationData private constructor(
    val data: GenotypePhenotype,
    val traits: List<String>,
    val covariates: List<String>,
    val factors: List<String>,
    private val sets: List<IntArray>,
    val excludedObservations: List<Map<String, Int>>,
) {
    /** The base observation set of each trait: observation indices, ascending. The arrays are shared; do not change them. */
    val observationSets: List<IntArray> get() = sets

    /** Base observations of the trait at [trait]. */
    fun observations(trait: Int): IntArray = sets[trait]

    /** The taxon of every observation as an id: observations of one taxon (replicates) share it. */
    val taxonIds: IntArray by lazy {
        val ids = HashMap<String, Int>()
        IntArray(data.numberOfObservations) { ids.getOrPut(data.phenotype.taxon(it)) { ids.size } }
    }

    /** Whether some taxon has more than one observation in the base set of [trait] (replicated taxa). */
    fun hasReplicates(trait: Int): Boolean {
        val seen = HashSet<Int>()
        return sets[trait].any { !seen.add(taxonIds[it]) }
    }

    /**
     * The fixed-effect model of [trait] without a marker, in TASSEL 5's order: the mean, then factors (the last level
     * present is the zero reference), then covariates.
     */
    fun baseSpec(trait: Int): ModelSpec = ModelSpec(
        traits[trait],
        buildList {
            add(ModelTerm.Intercept)
            factors.forEach { add(ModelTerm.Factor(it, Contrast.treatment)) }
            covariates.forEach { add(ModelTerm.Covariate(it)) }
        },
    )

    /** Total observations in the aligned phenotype, before any exclusion. */
    val numberOfObservations: Int get() = data.numberOfObservations

    companion object {
        /**
         * Reads [dataSet] and selects traits and fixed effects by [spec].
         *
         * The data set holds one `GenotypePhenotype`, or one genotype table and at least one phenotype table, which
         * are joined and aligned with intersect rules (`join-genotype-phenotype`). Anything else is an error that
         * names what was found.
         *
         * @param operation The operation the attribute names were given to, named by [resolveRoles]'s exception.
         * @throws IllegalArgumentException for an unusable data set; [InvalidParametersException] for an unknown or
         *   wrongly typed attribute, an attribute named twice, or no trait.
         */
        suspend fun of(
            dataSet: DataSet,
            spec: AssociationSpec = AssociationSpec(),
            progress: ProgressReporter = ProgressReporter.None,
            operation: String = "association",
        ): AssociationData = currentCoroutineContext()[AssociationProfile].stage(AssociationStage.Align) {
            of(align(dataSet, progress), spec, operation)
        }

        /** As [of] for data that is already aligned. */
        fun of(
            data: GenotypePhenotype,
            spec: AssociationSpec = AssociationSpec(),
            operation: String = "association",
        ): AssociationData {
            val phenotype = data.phenotype
            val (traits, covariates, factors) = resolveRoles(phenotype, spec, operation)

            val covariateColumns = covariates.map { phenotype.attribute(it) as NumericAttribute }
            val factorColumns = factors.map { phenotype.attribute(it) as FactorAttribute }
            val sets = ArrayList<IntArray>(traits.size)
            val excluded = ArrayList<Map<String, Int>>(traits.size)
            for (name in traits) {
                val trait = phenotype.attribute(name) as NumericAttribute
                val kept = ArrayList<Int>()
                val reasons = LinkedHashMap<String, Int>()
                fun exclude(reason: String) {
                    reasons[reason] = (reasons[reason] ?: 0) + 1
                }
                for (observation in 0 until data.numberOfObservations) {
                    when {
                        trait.isMissing(observation) -> exclude("trait")
                        covariateColumns.any { it.isMissing(observation) } -> exclude("covariate")
                        factorColumns.any { it.isMissing(observation) } -> exclude("factor")
                        data.genotypeRow(observation) < 0 -> exclude("genotype")
                        else -> kept.add(observation)
                    }
                }
                sets.add(kept.toIntArray())
                excluded.add(reasons)
            }
            return AssociationData(data, traits, covariates, factors, sets, excluded)
        }

        /** The one `GenotypePhenotype` of [dataSet], or its genotype table and phenotypes aligned with intersect rules. */
        internal suspend fun align(dataSet: DataSet, progress: ProgressReporter): GenotypePhenotype {
            val pairs = dataSet.genotypePhenotypes()
            val genotypes = dataSet.genotypes()
            val phenotypes = dataSet.phenotypes()
            val others = dataSet.size - pairs.size - genotypes.size - phenotypes.size
            if (pairs.size == 1 && genotypes.isEmpty() && phenotypes.isEmpty() && others == 0) return pairs[0]
            require(pairs.isEmpty() && genotypes.size == 1 && phenotypes.isNotEmpty() && others == 0) {
                "An association analysis needs one genotype-phenotype pairing, or one genotype table and at " +
                    "least one phenotype table, and nothing else; got ${pairs.size} pairings, " +
                    "${genotypes.size} genotype tables, ${phenotypes.size} phenotype tables, and $others other items"
            }
            val phenotype = if (phenotypes.size == 1) {
                phenotypes[0]
            } else {
                joinPhenotypes(phenotypes, JoinOptions(type = JoinType.intersect), progress)
            }
            return alignGenotypePhenotype(genotypes[0], phenotype, JoinType.intersect)
        }
    }
}

/** The traits, covariates, and factors an analysis uses, in model order. */
internal data class AssociationRoles(val traits: List<String>, val covariates: List<String>, val factors: List<String>)

/**
 * Resolves [spec] against [phenotype]: a null list takes TASSEL 5's default for its role, and every name is checked
 * to exist, to have the type its role needs, and to be used once.
 *
 * Every problem is reported at once, each against the parameter that holds the name (`traits`, `covariates`, or
 * `factors`, as `glm`, `mlm`, and `blues` all call them), so a front end shows it on that field (tassel-6#201). A name
 * that is not in the phenotype is answered with the names that would do.
 *
 * @param operation The operation the names were given to, for the exception's message.
 * @throws InvalidParametersException for an unknown or wrongly typed attribute, an attribute named twice, or no trait.
 */
internal fun resolveRoles(
    phenotype: PhenotypeTable,
    spec: AssociationSpec,
    operation: String = "association",
): AssociationRoles {
    spec.model?.let { return resolveModel(phenotype, it, operation) }
    fun names(type: AttributeType) = phenotype.attributes(type).map { it.name }
    val traits = spec.traits ?: names(AttributeType.data)
    val covariates = spec.covariates ?: names(AttributeType.covariate)
    val factors = spec.factors ?: names(AttributeType.factor)
    val problems = ArrayList<ParameterProblem>()
    if (traits.isEmpty()) {
        problems += ParameterProblem("traits", "There is no trait to analyze: the phenotype has no 'data' attribute")
    }

    val numeric = phenotype.attributes.filterIsInstance<NumericAttribute>().map { it.name }
    val categorical = phenotype.attributes.filterIsInstance<FactorAttribute>().map { it.name }
    fun check(
        parameter: String,
        role: String,
        names: List<String>,
        candidates: List<String>,
        kind: String,
        type: String,
    ) {
        val used = HashSet<String>()
        for (name in names) {
            val attribute = phenotype.indexOf(name).takeIf { it >= 0 }?.let { phenotype.attributes[it] }
            val problem = when {
                !used.add(name) -> "The $role '$name' is listed twice"
                attribute == null ->
                    "The $role '$name' is not an attribute of '${phenotype.name}'; " +
                        if (candidates.isEmpty()) {
                            "it has no $kind attribute"
                        } else {
                            "its $kind attributes are " + candidates.joinToString(", ")
                        }
                name !in candidates -> "The $role '$name' must be $type, not ${attribute.type}"
                role == "covariate" && name in traits -> "'$name' cannot be both a trait and a covariate"
                else -> null
            }
            if (problem != null) problems += ParameterProblem(parameter, problem)
        }
    }
    check("traits", "trait", traits, numeric, "numeric", "numeric")
    check("covariates", "covariate", covariates, numeric, "numeric", "numeric")
    check("factors", "factor", factors, categorical, "factor", "a factor attribute")
    if (problems.isNotEmpty()) throw InvalidParametersException(operation, problems)
    return AssociationRoles(traits, covariates, factors)
}

/** The roles a model formula gives: its trait, and its covariates and factors in formula order. */
private fun resolveModel(phenotype: PhenotypeTable, model: ModelFormula, operation: String): AssociationRoles {
    val spec = try {
        model.toModelSpec(phenotype)
    } catch (e: ModelFormulaException) {
        throw InvalidParametersException(operation, listOf(ParameterProblem("model", e.message!!)))
    }
    return AssociationRoles(
        traits = listOf(spec.response),
        covariates = spec.terms.filterIsInstance<ModelTerm.Covariate>().map { it.name },
        factors = spec.terms.filterIsInstance<ModelTerm.Factor>().map { it.name },
    )
}
