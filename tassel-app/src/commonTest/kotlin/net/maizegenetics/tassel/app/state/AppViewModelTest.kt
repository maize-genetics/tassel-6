package net.maizegenetics.tassel.app.state

import kotlinx.coroutines.CompletableDeferred
import kotlinx.coroutines.launch
import kotlinx.coroutines.test.TestScope
import kotlinx.coroutines.test.runTest
import net.maizegenetics.tassel.app.testing.FakeGenotypeFiles
import net.maizegenetics.tassel.app.testing.RecordingResultFiles
import net.maizegenetics.tassel.app.testing.ReleaseRecordingEngine
import net.maizegenetics.tassel.app.testing.SMALL_HAPMAP
import net.maizegenetics.tassel.app.testing.TextGenotypeFile
import net.maizegenetics.tassel.app.testing.hapMapText
import net.maizegenetics.tassel.app.testing.testEngine
import net.maizegenetics.tassel.ops.Progress
import kotlin.test.Test
import kotlin.test.assertEquals
import kotlin.test.assertIs
import kotlin.test.assertNull
import kotlin.test.assertTrue

/** The state machine behind the data tree: what the UI draws after each event. */
class AppViewModelTest {
    @Test
    fun theTreeStartsEmpty() = runTest {
        val state = AppViewModel(FakeGenotypeFiles(), testEngine(), RecordingResultFiles(), this).state.value

        assertEquals(emptyList(), state.datasets)
        assertEquals(Showing.Nothing, state.showing)
        assertNull(state.selected)
        assertEquals(Activity.Idle, state.activity)
    }

    @Test
    fun loadingTheTutorialDatasetAddsItAndSelectsIt() = runTest {
        val files = FakeGenotypeFiles(tutorial = TextGenotypeFile("mdp_genotype.hmp.txt", SMALL_HAPMAP))
        val viewModel = AppViewModel(files, testEngine(), RecordingResultFiles(), this)

        viewModel.handle(AppEvent.OpenTutorial)
        testScheduler.advanceUntilIdle()

        val state = viewModel.state.value
        assertEquals(1, files.tutorialRequests)
        assertEquals(Activity.Idle, state.activity)
        assertEquals("mdp_genotype.hmp.txt", state.selected?.name)
        assertEquals("3 taxa x 2 sites", state.selected?.dimensions)
        assertEquals(3, state.selected?.genotypes?.numberOfTaxa)
    }

    @Test
    fun loadingShowsProgressUntilTheReaderFinishes() = runTest {
        val gate = CompletableDeferred<Unit>()
        val file = TextGenotypeFile("big.hmp.txt", SMALL_HAPMAP) { gate.await() }
        val viewModel = AppViewModel(FakeGenotypeFiles(tutorial = file), testEngine(), RecordingResultFiles(), this)

        viewModel.handle(AppEvent.OpenTutorial)

        val loading = viewModel.state.value.activity
        assertIs<Activity.Loading>(loading)
        assertEquals("big.hmp.txt", loading.name)
        assertTrue(viewModel.state.value.datasets.isEmpty())

        gate.complete(Unit)
        testScheduler.advanceUntilIdle()
        assertEquals(Activity.Idle, viewModel.state.value.activity)
        assertEquals(1, viewModel.state.value.datasets.size)
    }

    @Test
    fun theLoadingBannerCarriesTheReadersProgress() = runTest {
        // The reports exist whether or not anyone draws them; this is the half an agent can check. That they
        // reach the screen on the browser's one thread is ADR-0019's yield, and the maintainer's eyes.
        val file = TextGenotypeFile("big.hmp.txt", hapMapText(listOf("a"), List(1000) { "A" }))
        val viewModel = AppViewModel(FakeGenotypeFiles(tutorial = file), testEngine(), RecordingResultFiles(), this)
        val seen = mutableListOf<Progress>()
        backgroundScope.launch {
            viewModel.state.collect { state -> (state.activity as? Activity.Loading)?.let { seen += it.progress } }
        }

        viewModel.handle(AppEvent.OpenTutorial)
        testScheduler.advanceUntilIdle()

        // A watcher sharing the reader's thread only gets a turn because the reader gives it one.
        assertTrue(seen.size > 1, "progress never changed while loading: $seen")
        assertEquals(1, viewModel.state.value.datasets.size)
    }

    @Test
    fun closingADatasetGivesItsDataBackToTheEngine() = runTest {
        val engine = ReleaseRecordingEngine()
        val files = FakeGenotypeFiles(tutorial = TextGenotypeFile("mdp_genotype.hmp.txt", SMALL_HAPMAP))
        val viewModel = AppViewModel(files, engine, RecordingResultFiles(), this)
        viewModel.handle(AppEvent.OpenTutorial)
        testScheduler.advanceUntilIdle()
        // Running once is what makes the engine hold the dataset: the handle is created on first use.
        viewModel.handle(AppEvent.ShowForm("summary"))
        viewModel.handle(AppEvent.Run)
        testScheduler.advanceUntilIdle()
        // The summary is a result node the app holds; the engine keeps only the dataset (tassel-6#242).
        assertEquals(1, viewModel.state.value.results.size)
        assertEquals(1, engine.held.size, "held handles: ${engine.held}")

        viewModel.handle(AppEvent.Close(viewModel.state.value.datasets.single().id))
        testScheduler.advanceUntilIdle()

        assertEquals(emptySet(), engine.held)
    }

    @Test
    fun aRunGivesItsResultBackToTheEngineSoClosingTheResultFreesIt() = runTest {
        val engine = ReleaseRecordingEngine()
        val files = FakeGenotypeFiles(tutorial = TextGenotypeFile("mdp_genotype.hmp.txt", SMALL_HAPMAP))
        val viewModel = AppViewModel(files, engine, RecordingResultFiles(), this)
        viewModel.handle(AppEvent.OpenTutorial)
        testScheduler.advanceUntilIdle()

        repeat(2) {
            viewModel.handle(AppEvent.ShowForm("summary"))
            viewModel.handle(AppEvent.Run)
            testScheduler.advanceUntilIdle()
        }

        // Two results in the tree, and the engine holds the dataset alone: each run's output handle was released
        // once the app had the output, so closing a result node leaves nothing behind in the engine.
        assertEquals(2, viewModel.state.value.results.size)
        assertEquals(1, engine.held.size, "held handles: ${engine.held}")
        assertEquals(2, engine.released.size, "released handles: ${engine.released}")
    }

    @Test
    fun cancellingTheChooserChangesNothing() = runTest {
        val files = FakeGenotypeFiles(chosen = null)
        val viewModel = AppViewModel(files, testEngine(), RecordingResultFiles(), this)

        viewModel.handle(AppEvent.OpenFile)
        testScheduler.advanceUntilIdle()

        assertEquals(1, files.chooseRequests)
        assertEquals(AppState(operations = viewModel.state.value.operations), viewModel.state.value)
    }

    @Test
    fun aFileThatCannotBeReadIsReportedAndDismissible() = runTest {
        val files = FakeGenotypeFiles(chosen = TextGenotypeFile("notes.txt", "not a genotype file\n"))
        val viewModel = AppViewModel(files, testEngine(), RecordingResultFiles(), this)

        viewModel.handle(AppEvent.OpenFile)
        testScheduler.advanceUntilIdle()

        val failed = viewModel.state.value.activity
        assertIs<Activity.Failed>(failed)
        assertEquals("notes.txt", failed.name)
        assertTrue(failed.message.isNotEmpty())
        assertTrue(viewModel.state.value.datasets.isEmpty())

        viewModel.handle(AppEvent.DismissFailure)
        assertEquals(Activity.Idle, viewModel.state.value.activity)
    }

    @Test
    fun aVcfThatIsNotVcfIsReportedWithTheReaderMessage() = runTest {
        val files = FakeGenotypeFiles(chosen = TextGenotypeFile("notes.vcf", "not a genotype file\n"))
        val viewModel = AppViewModel(files, testEngine(), RecordingResultFiles(), this)

        viewModel.handle(AppEvent.OpenFile)
        testScheduler.advanceUntilIdle()

        val failed = viewModel.state.value.activity
        assertIs<Activity.Failed>(failed)
        assertEquals("notes.vcf", failed.name)
        assertTrue(failed.message.contains("VCF"))
        assertTrue(viewModel.state.value.datasets.isEmpty())
    }

    @Test
    fun aSecondLoadCancelsTheFirst() = runTest {
        // The browser has one thread; two readers racing for it would make both of them slow.
        val gate = CompletableDeferred<Unit>()
        val slow = TextGenotypeFile("slow.hmp.txt", SMALL_HAPMAP) { gate.await() }
        val quick = TextGenotypeFile("quick.hmp.txt", hapMapText(listOf("a"), listOf("A")))
        val files = FakeGenotypeFiles(tutorial = slow, chosen = quick)
        val viewModel = AppViewModel(files, testEngine(), RecordingResultFiles(), this)

        viewModel.handle(AppEvent.OpenTutorial)
        viewModel.handle(AppEvent.OpenFile)
        testScheduler.advanceUntilIdle()

        assertEquals(listOf("quick.hmp.txt"), viewModel.state.value.datasets.map { it.name })
        assertEquals(0, slow.opened)
    }

    @Test
    fun selectingADatasetChangesWhichOneTheGridShows() = runTest {
        val viewModel = loadedTwice(this)

        viewModel.handle(AppEvent.Select(viewModel.state.value.datasets.first().id))

        assertEquals("first.hmp.txt", viewModel.state.value.selected?.name)
    }

    @Test
    fun closingTheSelectedDatasetFallsBackToTheLastOneLeft() = runTest {
        val viewModel = loadedTwice(this)
        val second = viewModel.state.value.datasets.last()

        viewModel.handle(AppEvent.Close(second.id))

        assertEquals(listOf("first.hmp.txt"), viewModel.state.value.datasets.map { it.name })
        assertEquals("first.hmp.txt", viewModel.state.value.selected?.name)
    }

    @Test
    fun closingTheLastDatasetLeavesNothingSelected() = runTest {
        val viewModel = loadedTwice(this)
        viewModel.state.value.datasets.forEach { viewModel.handle(AppEvent.Close(it.id)) }

        assertEquals(emptyList(), viewModel.state.value.datasets)
        assertNull(viewModel.state.value.selected)
        assertEquals(Showing.Nothing, viewModel.state.value.showing)
    }

    @Test
    fun closingAnUnselectedDatasetKeepsTheSelection() = runTest {
        val viewModel = loadedTwice(this)
        val first = viewModel.state.value.datasets.first()

        viewModel.handle(AppEvent.Close(first.id))

        assertEquals("second.hmp.txt", viewModel.state.value.selected?.name)
    }

    /** A view model with two datasets loaded, the second one selected. */
    private fun loadedTwice(scope: TestScope): AppViewModel {
        val first = TextGenotypeFile("first.hmp.txt", SMALL_HAPMAP)
        val second = TextGenotypeFile("second.hmp.txt", SMALL_HAPMAP)
        val files = FakeGenotypeFiles(tutorial = first, chosen = second)
        val viewModel = AppViewModel(files, testEngine(), RecordingResultFiles(), scope)
        viewModel.handle(AppEvent.OpenTutorial)
        scope.testScheduler.advanceUntilIdle()
        viewModel.handle(AppEvent.OpenFile)
        scope.testScheduler.advanceUntilIdle()
        return viewModel
    }
}
