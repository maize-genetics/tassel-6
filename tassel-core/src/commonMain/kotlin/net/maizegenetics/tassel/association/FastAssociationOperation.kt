package net.maizegenetics.tassel.association

import net.maizegenetics.tassel.dataset.DataSet
import net.maizegenetics.tassel.io.systemFileSystemAvailable
import net.maizegenetics.tassel.ops.FileKind
import net.maizegenetics.tassel.ops.operation

/**
 * `fast-association`: TASSEL 5's FastAssociation ([fastAssociation], tassel-6#245), registered in `TasselOperations`
 * (tassel-6#246). It fits the covariates and factors once for every trait and then tests the major-allele dosage of
 * every marker against every trait with one degree of freedom, which is what makes many traits at once, such as an
 * expression panel, affordable.
 *
 * - **`encoding`** chooses the marker model (tassel-6#248). `additive`, the default, is the test above, TASSEL 5's
 *   `FastMultithreadedAssociationPlugin`. `additiveDominance` is its `EqtlAssociationPlugin` default: the dosage and a
 *   heterozygote indicator tested together with 2 df, or 1 where the indicator is aliased, and the report's `df` says
 *   which (TASSEL 5 writes 1 on every row). `genotype` and `dosage` are `glm`'s, and are refused.
 *
 * - **Inputs** are `glm`'s: one genotype table and one or more phenotypes, joined and then aligned with intersect
 *   rules, or one genotype-phenotype pairing. `traits`, `covariates`, and `factors` choose the attributes by name, and
 *   by default take every attribute of that type. Each chosen attribute must have a value for every observation
 *   tested, as in TASSEL 5; an incomplete one is refused with TASSEL 5's message.
 * - **Replicated taxa** are refused, because the test counts every observation as independent; the message points to
 *   `blues`, `glm`, and `mlm`. TASSEL 5 tests replicates as independent observations ([FastAssociationData]).
 * - **A trait with no variation** once the covariates and factors are fitted is not tested, with a warning
 *   ([AssociationTable.warnings]), and the run is refused if no trait is left. TASSEL 5 hangs on such a trait.
 * - **Missing genotypes.** `missingGenotypes` is `imputeMean`, the only policy (ADR-0026): a missing call is coded at the
 *   marker's major-allele frequency, or under `additiveDominance` at the mean dosage of the tested observations and as
 *   not heterozygous, as each TASSEL 5 plugin does. `drop` is refused with a pointer to `glm` with
 *   `encoding = additive`.
 * - **`maxP`** (TASSEL 5's `MaxPValue`, default 0.001) keeps the pairs whose p-value is at most `maxP`; 1 keeps every
 *   tested pair. A marker that fits a trait exactly is a perfect fit, `r2 = 1` and `p = 0`, and is always kept, where
 *   TASSEL 5 computes its p from rounding and can print `NaN` (tassel-6#321, [exactFitTolerance]).
 * - **Output.** The result is TASSEL 5's compact report, `Trait Marker Chr Pos df r2 p` ([writeFastAssociation]),
 *   written rounded as `-export` writes it. With `writeToFile`, the report goes to `outputFile` at full precision while
 *   the scan runs ([FastAssociationReportStream]), and the result keeps none of its rows, as TASSEL 5's `writeToFile`
 *   keeps none. Without `writeToFile`, `outputFile` is ignored, as in TASSEL 5, with a warning
 *   ([AssociationTable.warnings]).
 * - **`maxThreads`** limits the workers ([associationWorkerCount]). The results do not depend on it.
 *
 * TASSEL 5 also declares `genotypeComponent` and never reads it, so it is not declared here. `EqtlAssociationPlugin`
 * names the model `addOnly`, a boolean, which `encoding` replaces.
 *
 * @see net.maizegenetics.analysis.association.FastMultithreadedAssociationPlugin
 * @see net.maizegenetics.analysis.association.EqtlAssociationPlugin
 */
internal val fastAssociationOperation = operation<DataSet, AssociationTable>(
    id = FAST_ASSOCIATION,
    legacyPlugin = "FastMultithreadedAssociationPlugin",
    help = "Fast association of many traits with every marker: each marker's major-allele dosage tested against " +
        "every trait after the covariates and factors, as TASSEL 5's FastAssociation does, or with " +
        "encoding = additiveDominance the dosage and a heterozygote indicator, as its EqtlAssociationPlugin does",
) {
    val traits by stringList(
        help = "The traits to analyze; by default every `data` attribute of the phenotype. Each must have a value " +
            "for every observation. A trait with no variation once the covariates and factors are fitted is not " +
            "tested, with a warning",
    )
    val covariates by stringList(
        help = "Numeric fixed effects, fitted once for every trait; by default every `covariate` attribute of the " +
            "phenotype. Each must have a value for every observation",
    )
    val factors by stringList(
        help = "Categorical fixed effects, fitted once for every trait; by default every `factor` attribute of the " +
            "phenotype. Each must have a value for every observation",
    )
    val encoding by enum(
        MarkerEncoding.additive,
        help = "The marker model: additive, the major-allele dosage with one df, as TASSEL 5's FastAssociation; or " +
            "additiveDominance, the dosage and a heterozygote indicator tested together with 2 df (1 where the " +
            "indicator adds nothing; df says which), as TASSEL 5's EqtlAssociationPlugin. genotype and dosage are " +
            "glm's",
    )
    val missingGenotypes by enum(
        MissingGenotypes.imputeMean,
        help = "imputeMean, the only policy: a missing call is coded at the marker's major-allele frequency, or " +
            "under additiveDominance at the mean dosage of the tested observations and as not heterozygous, as in " +
            "TASSEL 5. The traits are adjusted once for every marker, so a marker's missing calls cannot be dropped; " +
            "for drop, use glm with encoding = additive",
    )
    val maxP by double(
        default = FastAssociationOptions.DEFAULT_MAX_P,
        range = 0.0..1.0,
        legacy = "MaxPValue",
        help = "The maximum p-value that will be output by the analysis; 1 reports every tested pair.",
    )
    val writeToFile by boolean(
        default = false,
        legacy = "writeToFile",
        help = "Write the results to outputFile as the markers are analyzed, at full precision, instead of " +
            "keeping them in memory; the result then holds none of them. Needs a file system, so not in a web " +
            "browser.",
    )
    val outputFile by file(
        kind = FileKind.Output,
        legacy = "outputFile",
        help = "The name of the file to which the results are saved, with .txt added unless it ends with it. " +
            "Needs writeToFile.",
    )
    val maxThreads by int(
        range = 1..Int.MAX_VALUE,
        legacy = "maxThreads",
        help = "The maximum number of workers the analysis uses; by default one per processor. The results do not " +
            "depend on it.",
    )

    run { input, progress ->
        require(!writeToFile() || outputFile() != null) {
            "$FAST_ASSOCIATION: writeToFile writes the results to outputFile; give it"
        }
        require(!writeToFile() || systemFileSystemAvailable()) { streamingNeedsFiles("$FAST_ASSOCIATION: writeToFile") }
        val requested =
            FastAssociationOptions(maxP = maxP(), encoding = encoding(), missingGenotypes = missingGenotypes())
        val data = FastAssociationData.of(
            input,
            associationSpec(FAST_ASSOCIATION, model = null, traits(), covariates(), factors()),
            progress,
        )
        val work = fastWorkPerMarker(data.observations.size, data.traits.size, requested.encoding)
        val options = requested.copy(blockSize = associationBlockSize(work))
        val parameters = provenanceParameters(values.toMap())
        val processors = associationWorkerCount()
        val workers = maxThreads()?.let { minOf(it, processors) } ?: processors
        val files = outputFile()?.takeIf { writeToFile() }?.let { FastAssociationFiles(it) }
        fastAssociationTable(data, options, parameters, progress, workers, files)
    }
}
