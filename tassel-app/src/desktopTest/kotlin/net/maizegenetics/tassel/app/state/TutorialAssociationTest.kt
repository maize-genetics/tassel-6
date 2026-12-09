package net.maizegenetics.tassel.app.state

import kotlinx.coroutines.runBlocking
import kotlinx.coroutines.test.TestScope
import kotlinx.coroutines.test.runTest
import net.maizegenetics.tassel.app.analysis.AnalysisEngine
import net.maizegenetics.tassel.app.data.DesktopGenotypeFiles
import net.maizegenetics.tassel.app.data.TUTORIAL_FILE_NAME
import net.maizegenetics.tassel.app.data.TUTORIAL_KINSHIP_FILE_NAME
import net.maizegenetics.tassel.app.data.TUTORIAL_PHENOTYPE_FILE_NAMES
import net.maizegenetics.tassel.app.testing.RecordingResultFiles
import net.maizegenetics.tassel.app.testing.testEngine
import net.maizegenetics.tassel.app.testing.written
import net.maizegenetics.tassel.association.AssociationTable
import net.maizegenetics.tassel.association.PhenotypeLmResult
import net.maizegenetics.tassel.association.reportParts
import net.maizegenetics.tassel.dataset.DataSet
import net.maizegenetics.tassel.engine.DataHandle
import net.maizegenetics.tassel.engine.RunRequest
import net.maizegenetics.tassel.ops.Progress
import net.maizegenetics.tassel.ops.ProgressReporter
import kotlin.test.Test
import kotlin.test.assertEquals
import kotlin.test.assertIs
import kotlin.test.assertTrue
import kotlin.time.Duration.Companion.minutes

/**
 * The tutorial association workflow end to end, through the UI state on the bundled tutorial files (#201, #239): open
 * the tutorial (genotypes, traits, population structure, kinship), tick the inputs, fill the generated form, run, and
 * export each pane. Every export is compared byte for byte with what `tassel-cli` writes for the same run: the core
 * operation on the same inputs, written through `AssociationTable.reportParts` or `PhenotypeLmResult.reportParts`,
 * which are exactly the CLI's writers.
 */
class TutorialAssociationTest {
    @Test
    fun theTutorialOpensWithItsPhenotypesAndKinship() = runTest {
        val viewModel = tutorial()

        val datasets = viewModel.state.value.datasets
        assertEquals(
            listOf(TUTORIAL_FILE_NAME) + TUTORIAL_PHENOTYPE_FILE_NAMES + TUTORIAL_KINSHIP_FILE_NAME,
            datasets.map { it.name },
        )
        val kinship = assertIs<DatasetData.Kinship>(datasets.last().data)
        assertEquals(277, kinship.matrix.numberOfTaxa)
        assertEquals(Showing.Dataset(datasets.first().id), viewModel.state.value.showing)
    }

    @Test
    fun tutorialGlmExportsWhatTheCliWrites() = runTest(timeout = 5.minutes) {
        val saved = RecordingResultFiles()
        val engine = RecordingEngine(testEngine())
        val viewModel = tutorial(engine, saved)
        val (genotypes, traits, structure) = viewModel.state.value.datasets
        // -excludeLastTrait in TASSEL 5's recipe: Q1 + Q2 + Q3 = 1, so Q3 stays out.
        val parameters = mapOf("covariates" to "Q1,Q2")

        viewModel.pick(genotypes, traits, structure)
        viewModel.run("glm", parameters, this)

        val result = viewModel.state.value.results.single()
        assertEquals("glm", result.operationId)
        assertEquals(genotypes.id, result.datasetId)
        assertEquals(listOf("GLM Stats", "GLM Genotypes"), result.parts.map { it.title })
        assertTrue(engine.reports.size > 1, "glm reported ${engine.reports.size} times")
        assertExportsMatchTheCli(
            viewModel,
            saved,
            "glm",
            DataSet.of(genotypes.value, traits.value, structure.value),
            parameters,
        )
    }

    @Test
    fun tutorialMlmExportsWhatTheCliWrites() = runTest(timeout = 10.minutes) {
        val saved = RecordingResultFiles()
        val viewModel = tutorial(saved = saved)
        val (genotypes, traits, structure, kinship) = viewModel.state.value.datasets
        // The tutorial kinship is symmetric only to about 1e-2 (#196), so the strict default refuses it.
        val parameters = mapOf("covariates" to "Q1,Q2", "kinshipTolerance" to "0.01")

        viewModel.pick(genotypes, traits, structure, kinship)
        viewModel.run("mlm", parameters, this)

        val result = viewModel.state.value.results.single()
        assertEquals(
            listOf(
                "MLM Statistics",
                "MLM Effects",
                "Residuals for EarHT",
                "Residuals for dpoll",
                "Residuals for EarDia",
            ),
            result.parts.map { it.title },
        )
        assertExportsMatchTheCli(
            viewModel,
            saved,
            "mlm",
            DataSet.of(genotypes.value, traits.value, structure.value, kinship.value),
            parameters,
        )
    }

    @Test
    fun tutorialBluesExportWhatTheCliWritesAndFeedGlm() = runTest(timeout = 5.minutes) {
        val saved = RecordingResultFiles()
        val viewModel = tutorial(saved = saved)
        val (genotypes, traits, structure) = viewModel.state.value.datasets

        viewModel.pick(traits)
        viewModel.run("blues", emptyMap(), this)

        val result = viewModel.state.value.results.single()
        assertEquals(traits.id, result.datasetId)
        assertEquals(listOf("BLUEs", "Phenotype ANOVA"), result.parts.map { it.title })
        // One row per taxon of mdp_traits.txt, and one ANOVA row per trait.
        assertEquals(listOf(301, 3), result.parts.map { it.table.rowCount })
        assertExportsMatchTheCli(viewModel, saved, "blues", traits.value, emptyMap())

        // The BLUEs are a phenotype dataset (#239), an input to glm like the traits they came from.
        val blues = viewModel.state.value.datasets.last()
        assertEquals("mdp_traits.txt + blues", blues.name)
        assertEquals(listOf("Taxa", "EarHT", "dpoll", "EarDia"), blues.phenotype!!.attributes.map { it.name })
        viewModel.pick(genotypes, blues, structure)
        viewModel.run("glm", mapOf("covariates" to "Q1,Q2"), this)
        val glm = viewModel.state.value.results.last()
        assertEquals("glm", glm.operationId)
        assertEquals(genotypes.id, glm.datasetId)
        assertEquals(listOf("GLM Stats", "GLM Genotypes"), glm.parts.map { it.title })
        assertTrue(glm.parts[0].table.rowCount > 0)
    }

    @Test
    fun glmOnAJoinedDatasetIsGlmOnItsInputs() = runTest(timeout = 5.minutes) {
        val viewModel = tutorial()
        val (genotypes, traits) = viewModel.state.value.datasets
        viewModel.pick(genotypes, traits)
        viewModel.run("join-genotype-phenotype", emptyMap(), this)
        val joined = viewModel.state.value.datasets.last()
        assertIs<DatasetData.GenotypePhenotype>(joined.data)

        viewModel.pick(joined)
        viewModel.run("glm", emptyMap(), this)
        viewModel.pick(genotypes, traits)
        viewModel.run("glm", emptyMap(), this)

        val (onJoined, onInputs) = viewModel.state.value.results
        assertEquals(joined.id, onJoined.datasetId)
        onJoined.parts.zip(onInputs.parts).forEach { (left, right) ->
            assertEquals(right.table.rowCount, left.table.rowCount, left.title)
            assertEquals(written(right.write), written(left.write), left.title)
        }
    }

    @Test
    fun aTraitThatIsNotThereIsReportedOnItsFieldWithTheNamesThatAre() = runTest {
        val viewModel = tutorial()
        val (genotypes, traits) = viewModel.state.value.datasets
        viewModel.pick(genotypes, traits)

        viewModel.run("glm", mapOf("traits" to "EarHt,EarHT,EarHT", "covariates" to "Q1"), this)

        val state = viewModel.state.value
        assertEquals(Activity.Idle, state.activity)
        assertEquals(emptyList(), state.results)
        val form = state.form!!
        val traitProblem = form.problems.getValue("traits")
        // Both problems with the list are shown, the unknown name with the names that would do.
        assertTrue(traitProblem.contains("'EarHt'"), traitProblem)
        assertTrue(traitProblem.contains("EarHT, dpoll, EarDia"), traitProblem)
        assertTrue(traitProblem.lines().size == 2, traitProblem)
        // The population structure is not selected, so Q1 is not there either.
        assertTrue(form.problems.getValue("covariates").contains("'Q1'"), form.problems.toString())
    }

    @Test
    fun cancelStopsGlmBeforeTheNextSiteBlock() =
        cancelStopsBeforeTheNextSiteBlock("glm", mapOf("covariates" to "Q1,Q2"), withKinship = false)

    @Test
    fun cancelStopsMlmBeforeTheNextSiteBlock() = cancelStopsBeforeTheNextSiteBlock(
        "mlm",
        mapOf("covariates" to "Q1,Q2", "kinshipTolerance" to "0.01"),
        withKinship = true,
    )

    /**
     * Cancels [operation] from its first marker-scan report, the one a run makes as a site block finishes (or, for
     * `glm`, as the scan starts), and checks that no block after it is reported: the run stops within one block.
     */
    private fun cancelStopsBeforeTheNextSiteBlock(
        operation: String,
        parameters: Map<String, String>,
        withKinship: Boolean,
    ) = runTest(timeout = 10.minutes) {
        lateinit var viewModel: AppViewModel
        val engine = RecordingEngine(testEngine()) { progress ->
            if (progress.message == operation) viewModel.handle(AppEvent.Cancel)
        }
        viewModel = tutorial(engine)
        val datasets = viewModel.state.value.datasets
        viewModel.pick(*(if (withKinship) datasets else datasets.dropLast(1)).toTypedArray())

        viewModel.run(operation, parameters, this)

        val state = viewModel.state.value
        assertEquals(Activity.Idle, state.activity)
        assertEquals(emptyList(), state.results)
        val scanReports = engine.reports.filter { it.message == operation }
        assertEquals(1, scanReports.size, scanReports.toString())
        assertEquals(scanReports.single(), engine.reports.last())
    }

    private fun assertExportsMatchTheCli(
        viewModel: AppViewModel,
        saved: RecordingResultFiles,
        operation: String,
        input: Any,
        parameters: Map<String, String>,
    ) {
        val result = viewModel.state.value.results.single()
        result.parts.indices.forEach { part ->
            viewModel.handle(AppEvent.SelectResult(result.id, part))
            viewModel.handle(AppEvent.ExportResult)
        }
        // The same run as `tassel <operation> --input ... --output <stem>`.
        val cli = runBlocking {
            val engine = testEngine()
            val handle = engine.put(input)
            engine.result(engine.run(RunRequest(operation, handle, parameters), ProgressReporter.None))
        }
        val reports = when (cli) {
            is AssociationTable -> cli.reportParts()
            is PhenotypeLmResult -> cli.reportParts()
            else -> error("tassel-cli writes no reports for a ${cli::class.simpleName}")
        }
        assertEquals(reports.map { "${it.name}${it.extension}" }, saved.names.map { it.substringAfter(".$operation.") })
        reports.forEachIndexed { index, report ->
            assertEquals(buildString { report.write(this) }, saved.contents[index], report.name)
        }
    }

    private val Dataset.value: Any get() = data.value

    /** The tutorial opened through the desktop's bundled files. */
    private fun TestScope.tutorial(
        engine: AnalysisEngine = testEngine(),
        saved: RecordingResultFiles = RecordingResultFiles(),
    ): AppViewModel {
        val viewModel = AppViewModel(DesktopGenotypeFiles(), engine, saved, this)
        viewModel.handle(AppEvent.OpenTutorial)
        settle(viewModel)
        return viewModel
    }

    /** Shows the first of [datasets] and, when there are more, ticks them all in order. */
    private fun AppViewModel.pick(vararg datasets: Dataset) {
        handle(AppEvent.Select(datasets.first().id))
        if (datasets.size > 1) datasets.forEach { handle(AppEvent.ToggleChecked(it.id)) }
        assertEquals(datasets.map { it.id }, state.value.selection.map { it.id })
    }

    /** Opens [operation]'s form, types [parameters] into it, runs it, and waits until the run is over. */
    private fun AppViewModel.run(operation: String, parameters: Map<String, String>, scope: TestScope) {
        handle(AppEvent.ShowForm(operation))
        assertEquals(operation, state.value.form?.operationId)
        parameters.forEach { (name, value) -> handle(AppEvent.SetParameter(name, value)) }
        handle(AppEvent.Run)
        scope.settle(this)
        val activity = state.value.activity
        assertTrue(activity !is Activity.Failed, activity.toString())
    }

    /**
     * Waits until nothing is loading or running. An operation may compute on worker threads, so the test dispatcher
     * is drained until the view model is idle rather than once.
     */
    private fun TestScope.settle(viewModel: AppViewModel) {
        while (true) {
            testScheduler.advanceUntilIdle()
            val activity = viewModel.state.value.activity
            if (activity !is Activity.Running && activity !is Activity.Loading) return
            Thread.sleep(5)
        }
    }

    /** Records every report a run makes, and calls [onReport] with each before the app sees it. */
    private class RecordingEngine(
        private val delegate: AnalysisEngine,
        private val onReport: (Progress) -> Unit = {},
    ) : AnalysisEngine by delegate {
        val reports: MutableList<Progress> = mutableListOf()

        override suspend fun run(request: RunRequest, progress: ProgressReporter): DataHandle =
            delegate.run(request) { report ->
                reports += report
                onReport(report)
                progress.report(report)
            }
    }
}
