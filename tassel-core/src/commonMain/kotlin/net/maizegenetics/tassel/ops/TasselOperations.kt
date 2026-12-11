package net.maizegenetics.tassel.ops

import net.maizegenetics.tassel.analysis.phenotypeSummaryOperation
import net.maizegenetics.tassel.analysis.transformPhenotypeOperation
import net.maizegenetics.tassel.association.bluesOperation
import net.maizegenetics.tassel.association.fastAssociationOperation
import net.maizegenetics.tassel.association.glmOperation
import net.maizegenetics.tassel.association.mlmOperation
import net.maizegenetics.tassel.distance.kinshipOperation
import net.maizegenetics.tassel.filter.filterPhenotypeOperation
import net.maizegenetics.tassel.filter.filterSitesOperation
import net.maizegenetics.tassel.filter.filterTaxaOperation
import net.maizegenetics.tassel.join.joinGenotypePhenotypeOperation
import net.maizegenetics.tassel.join.joinPhenotypesOperation

/**
 * Every operation TASSEL 6 ships. The CLI, the app, the MCP tools, and the legacy translator are
 * all built from [registry] (ADR-0002 and ADR-0006); none of them should assemble its own.
 *
 * Adding an operation is one line in [registry], so the parallel porting PRs conflict on that line
 * and nothing else. Keep the list in the order front ends should present the operations.
 */
object TasselOperations {
    /** The operations, in presentation order. */
    val registry: OperationRegistry =
        OperationRegistry(
            summaryOperation, // #15 GenotypeSummaryPlugin
            filterSitesOperation, // #16 FilterSiteBuilderPlugin
            filterTaxaOperation, // #16 FilterTaxaBuilderPlugin
            kinshipOperation, // #18 KinshipPlugin
            pcaOperation, // #19 PrincipalComponentsPlugin
            filterPhenotypeOperation, // #158 FilterTraitsPlugin
            phenotypeSummaryOperation, // #159
            transformPhenotypeOperation, // #160 TransformDataPlugin
            joinPhenotypesOperation, // #162 IntersectionAlignmentPlugin
            joinGenotypePhenotypeOperation, // #163
            glmOperation, // #191 FixedEffectLMPlugin, registered by #200
            bluesOperation, // #193, #236 FixedEffectLMPlugin phenoOnly (the registry maps the plugin to glm)
            mlmOperation, // #197 MLMPlugin, registered by #200
            fastAssociationOperation, // #245 FastMultithreadedAssociationPlugin, registered by #246
        )
}
