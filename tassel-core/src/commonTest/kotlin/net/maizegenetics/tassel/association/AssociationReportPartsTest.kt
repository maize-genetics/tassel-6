package net.maizegenetics.tassel.association

import kotlin.test.Test
import kotlin.test.assertEquals
import kotlin.test.assertFailsWith
import kotlin.test.assertFalse
import kotlin.test.assertTrue

/** [reportParts]: which reports a front end writes for a result, under what names, and what each holds (#200). */
class AssociationReportPartsTest {
    private val record = AssociationRecord(
        trait = "EarHT", markerIndex = 0, marker = "m1", chromosome = "9", position = 100,
        model = AssociationModel.Glm, test = AssociationTestKind.Genotype, encoding = MarkerEncoding.genotype,
        observations = 10, statistic = 2.5, numeratorDf = 2.0, denominatorDf = 7.0, p = 0.15,
    )
    private val effect = AssociationEffect("EarHT", 0, "m1", "9", 100, "A", 4, 1.25, Double.NaN)

    private fun table(
        operation: String,
        vararg parameters: Pair<String, String>,
        models: List<MixedModelSummary> = emptyList(),
    ) = AssociationTable.of(
        listOf(record),
        listOf(effect),
        AnalysisProvenance(operation, version = "6.0.0-test", parameters = linkedMapOf(*parameters)),
        mixedModels = models,
    )

    private fun AssociationTable.names() = reportParts().map { it.name + it.extension }

    private fun AssociationReportPart.text() = buildString { write(this) }

    private fun model(trait: String) = MixedModelSummary(
        trait = trait,
        observations = 2,
        taxa = 2,
        rank = 1,
        notInKinship = 0,
        residualTaxa = listOf("t1", "t2"),
        residuals = doubleArrayOf(0.5, -0.5),
    )

    @Test
    fun glmWritesTassel5sTwoReportsByDefault() {
        val table = table("glm")
        assertEquals(listOf("glm_stats.txt", "glm_genotypes.txt"), table.names())
        val (stats, genotypes) = table.reportParts()
        assertEquals(buildString { table.writeGlmStatistics(this) }, stats.text())
        assertEquals(buildString { table.writeGlmEffects(this) }, genotypes.text())
    }

    @Test
    fun theReportParameterChoosesTheReports() {
        assertEquals(listOf("glm_stats.txt", "glm_genotypes.txt"), table("glm", "report" to "legacy").names())
        assertEquals(listOf("association.tsv", "association_effects.tsv"), table("glm", "report" to "modern").names())
        assertEquals(
            listOf("glm_stats.txt", "glm_genotypes.txt", "association.tsv", "association_effects.tsv"),
            table("glm", "report" to "both").names(),
        )
        val modern = table("glm", "report" to "modern")
        val (statistics, effects) = modern.reportParts()
        assertEquals(buildString { modern.writeModernStatistics(this) }, statistics.text())
        assertEquals(buildString { modern.writeModernEffects(this) }, effects.text())
        assertTrue(statistics.text().startsWith(ASSOCIATION_SCHEMA + "\n##tassel_version=6.0.0-test\n##operation=glm"))
    }

    @Test
    fun glmsLayoutFollowsTheRunsParameters() {
        val dosage = table("glm", "genotypeComponent" to "ReferenceProbability")
        val (stats, genotypes) = dosage.reportParts()
        assertEquals(buildString { dosage.writeGlmStatistics(this, GlmLayout.ReferenceProbability) }, stats.text())
        assertEquals(buildString { dosage.writeGlmEffects(this, GlmLayout.ReferenceProbability) }, genotypes.text())
        assertFalse(stats.text().lineSequence().first().contains("add_F"))

        val addDom = table("glm", "appendAddDom" to "true").reportParts().first().text()
        assertTrue(addDom.lineSequence().first().endsWith("\taddEffect\tdomEffect"), addDom.lineSequence().first())
    }

    @Test
    fun aReportTheKernelStreamedIsNotWrittenAgain() {
        // TASSEL 5's saveToFile writes siteFile and alleleFile, and returns no data set (plan decision Q4, #209); the
        // modern reports go beside them, so they are not written again either.
        assertEquals(listOf("glm_genotypes.txt"), table("glm", "saveToFile" to "true", "siteFile" to "s.txt").names())
        assertEquals(listOf("glm_stats.txt"), table("glm", "saveToFile" to "true", "alleleFile" to "a.txt").names())
        assertEquals(
            listOf("glm_genotypes.txt", "association_effects.tsv"),
            table("glm", "report" to "both", "saveToFile" to "true", "siteFile" to "s").names(),
        )
        assertEquals(
            emptyList(),
            table("glm", "report" to "both", "saveToFile" to "true", "siteFile" to "s", "alleleFile" to "a").names(),
        )
        // siteFile and alleleFile only count with saveToFile, as in TASSEL 5.
        assertEquals(listOf("glm_stats.txt", "glm_genotypes.txt"), table("glm", "siteFile" to "s.txt").names())
        // -mlmOutputFile streams every MLM report.
        assertEquals(emptyList(), table("mlm", "outputFile" to "run", models = listOf(model("EarHT"))).names())
        assertEquals(
            emptyList(),
            table("mlm", "outputFile" to "run", "report" to "both", models = listOf(model("EarHT"))).names(),
        )
    }

    @Test
    fun aSiteOrAlleleFileWithoutSaveToFileIsAWarning() {
        val ignored = "only with saveToFile, as in TASSEL 5; nothing was written there"
        assertEquals(listOf("glm: siteFile is written $ignored"), table("glm", "siteFile" to "s").warnings)
        assertEquals(
            listOf("glm: siteFile and alleleFile are written $ignored"),
            table("glm", "siteFile" to "s", "alleleFile" to "a", "saveToFile" to "false").warnings,
        )
        assertEquals(emptyList(), table("glm", "siteFile" to "s", "saveToFile" to "true").warnings)
    }

    @Test
    fun mlmWritesStatisticsEffectsAndOneResidualPhenotypePerFittedTrait() {
        val failed = MixedModelSummary("dpoll", 2, 2, -1, 0, failure = "kinship")
        val table = table("mlm", models = listOf(model("EarHT"), failed, model("EarDia")))
        assertEquals(
            listOf("mlm_statistics.txt", "mlm_effects.txt", "residuals_EarHT.txt", "residuals_EarDia.txt"),
            table.names(),
        )
        val parts = table.reportParts()
        assertEquals(buildString { table.writeMlmStatistics(this) }, parts[0].text())
        assertEquals(buildString { table.writeMlmEffects(this) }, parts[1].text())
        assertEquals(table.mlmResiduals()[0].toDelimitedString(), parts[2].text())
        assertEquals(table.mlmResiduals()[1].toDelimitedString(), parts[3].text())
    }

    @Test
    fun mlmWritesTheCompressionReportOnlyWhenItCompresses() {
        val none = table("mlm", "compression" to "None", models = listOf(model("y")))
        assertEquals(listOf("mlm_statistics.txt", "mlm_effects.txt", "residuals_y.txt"), none.names())
        for (level in listOf("Optimum", "Custom")) {
            val compressed = table("mlm", "compression" to level, models = listOf(model("y")))
            assertEquals(
                listOf("mlm_statistics.txt", "mlm_effects.txt", "mlm_compression.txt", "residuals_y.txt"),
                compressed.names(),
            )
            assertEquals(buildString { compressed.writeMlmCompression(this) }, compressed.reportParts()[2].text())
        }
    }

    @Test
    fun aTraitNameIsMadeSafeAndUniqueInAFileName() {
        val table = table("mlm", models = listOf(model("ear height/cm"), model("ear_height_cm"), model("Ä.1-x")))
        assertEquals(
            listOf("residuals_ear_height_cm", "residuals_ear_height_cm_2", "residuals_Ä.1-x"),
            table.reportParts().drop(2).map { it.name },
        )
    }

    @Test
    fun aFailedNullModelOrTestIsAWarning() {
        val failed = MixedModelSummary("dpoll", 2, 2, -1, 0, failure = "null model failed: singular")
        assertEquals(
            listOf("mlm: dpoll: null model failed: singular"),
            table("mlm", models = listOf(model("EarHT"), failed)).warnings,
        )
        assertEquals(emptyList(), table("glm").warnings)
        val failedTest = record.copy(status = AssociationStatus.Failed, message = "singular")
        val glm = AssociationTable.of(
            listOf(failedTest),
            provenance = AnalysisProvenance("glm"),
            summary = AssociationSummary(records = 1, failed = 1),
        )
        assertEquals(
            listOf("glm: 1 tests failed; the modern report (report = modern or both) gives each reason"),
            glm.warnings,
        )
    }

    @Test
    fun onlyAnAssociationOperationHasTassel5Reports() {
        assertFailsWith<IllegalArgumentException> { table("pca").reportParts() }
        assertEquals(listOf("association.tsv", "association_effects.tsv"), table("pca", "report" to "modern").names())
    }
}
