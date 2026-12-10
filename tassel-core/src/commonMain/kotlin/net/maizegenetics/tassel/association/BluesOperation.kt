package net.maizegenetics.tassel.association

import net.maizegenetics.tassel.ops.operation
import net.maizegenetics.tassel.phenotype.PhenotypeTable

/**
 * `blues`: TASSEL 5's phenotype-only fixed-effect model (`-FixedEffectLMPlugin -phenoOnly true`). For each trait of a
 * phenotype it gives the best linear unbiased estimate (BLUE) of every taxon and the ANOVA test of the taxa, from the
 * #193 kernel [phenotypeLm].
 *
 * In TASSEL 5 this is a mode of `FixedEffectLMPlugin`, whose other mode is [glmOperation]. That operation returns an
 * [AssociationTable] (ADR-0027), which has no place for a phenotype, so the BLUEs are an operation of their own. It
 * declares no `legacyPlugin`, because the registry maps `FixedEffectLMPlugin` to `glm`. That operation keeps
 * `phenoOnly`, `bluesFile`, and `anovaFile` under their TASSEL 5 names and refuses them with a pointer here.
 *
 * A front end writes the result as TASSEL 5's two data sets, `BLUEs_…` ([PhenotypeLmResult.blues]) and
 * `Phenotype_ANOVA_…` ([PhenotypeLmResult.writeAnova]). TASSEL 5's `bluesFile` and `anovaFile` name those two files
 * when it saves them itself, so they are not declared here.
 *
 * @see net.maizegenetics.analysis.association.FixedEffectLMPlugin
 * @see net.maizegenetics.analysis.association.PhenotypeLM
 */
internal val bluesOperation = operation<PhenotypeTable, PhenotypeLmResult>(
    id = "blues",
    help = "BLUEs of every taxon and the test of the taxa for each trait of a phenotype (TASSEL 5's GLM phenoOnly)",
) {
    val traits by stringList(
        help = "The traits to analyze; by default every `data` attribute of the phenotype",
    )
    val covariates by stringList(
        help = "Numeric fixed effects; by default every `covariate` attribute of the phenotype",
    )
    val factors by stringList(
        help = "Categorical fixed effects; by default every `factor` attribute of the phenotype",
    )
    val atCovariateMeans by boolean(
        default = false,
        help = "Evaluate each BLUE at the mean of every covariate. By default the covariates contribute nothing to a " +
            "BLUE, as in TASSEL 5",
    )

    run { input, _ ->
        phenotypeLm(
            input,
            AssociationSpec(traits(), covariates(), factors()),
            PhenotypeLmOptions(atCovariateMeans()),
            operation = "blues",
        )
    }
}
