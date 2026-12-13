package net.maizegenetics.tassel.app.ui

import androidx.compose.runtime.collectAsState
import androidx.compose.runtime.getValue
import androidx.compose.ui.ImageComposeScene
import androidx.compose.ui.unit.Density
import kotlinx.coroutines.test.TestScope
import kotlinx.coroutines.test.runTest
import net.maizegenetics.tassel.app.analysis.AnalysisEngine
import net.maizegenetics.tassel.app.data.DesktopGenotypeFiles
import net.maizegenetics.tassel.app.state.AppEvent
import net.maizegenetics.tassel.app.state.AppViewModel
import net.maizegenetics.tassel.app.testing.RecordingResultFiles
import net.maizegenetics.tassel.app.testing.testEngine
import net.maizegenetics.tassel.app.theme.TasselTheme
import net.maizegenetics.tassel.engine.DataHandle
import java.lang.ref.WeakReference
import kotlin.coroutines.ContinuationInterceptor
import kotlin.test.Test
import kotlin.test.assertEquals
import kotlin.time.Duration.Companion.minutes

/**
 * A closed result leaves memory (tassel-6#242): nothing in the engine, the view model, or the screen still reaches it.
 * The screen is drawn off screen, so the panes and the data tree compose as they do in the app, with their plots and
 * tables, and each result's output is watched through a weak reference.
 */
class ClosedResultMemoryTest {
    /** Keeps a weak reference to each output the app is given. */
    private class WatchingEngine(private val delegate: AnalysisEngine) : AnalysisEngine by delegate {
        val outputs = mutableListOf<WeakReference<Any>>()

        override suspend fun result(handle: DataHandle): Any =
            delegate.result(handle).also { outputs += WeakReference(it) }
    }

    @Test
    fun aClosedResultIsFreedWhileAnotherIsShown() = runTest(timeout = 5.minutes) {
        val engine = WatchingEngine(testEngine())
        val viewModel = AppViewModel(DesktopGenotypeFiles(), engine, RecordingResultFiles(), this)
        val screen = Screen(this, viewModel)
        viewModel.handle(AppEvent.OpenTutorial)
        screen.frames()
        val (genotypes, traits) = viewModel.state.value.datasets
        viewModel.handle(AppEvent.Select(genotypes.id))
        viewModel.handle(AppEvent.ToggleChecked(genotypes.id))
        viewModel.handle(AppEvent.ToggleChecked(traits.id))
        // Two glm results, each shown with its plots and table when it arrives.
        repeat(2) {
            viewModel.handle(AppEvent.ShowForm("glm"))
            screen.frames()
            viewModel.handle(AppEvent.Run)
            screen.frames(40)
        }
        assertEquals(2, viewModel.state.value.results.size)

        viewModel.handle(AppEvent.CloseResult(viewModel.state.value.results.first().id))
        screen.frames()
        assertEquals(listOf(false, true), engine.alive(), "the first result is closed, the second is shown")

        viewModel.handle(AppEvent.CloseResult(viewModel.state.value.results.single().id))
        screen.frames()
        assertEquals(listOf(false, false), engine.alive(), "both results are closed")
        screen.close()
    }

    /** Which outputs are still reachable, after collecting garbage. */
    private fun WatchingEngine.alive(): List<Boolean> {
        repeat(GC_ROUNDS) {
            System.gc()
            Thread.sleep(GC_PAUSE_MS)
        }
        return outputs.map { it.get() != null }
    }

    /** The app's screen drawn off screen, on the test's dispatcher, so effects run as frames are drawn. */
    private class Screen(private val scope: TestScope, viewModel: AppViewModel) {
        private val scene = ImageComposeScene(
            width = 1440,
            height = 900,
            density = Density(2f),
            coroutineContext = scope.coroutineContext[ContinuationInterceptor]!!,
        ) {
            val state by viewModel.state.collectAsState()
            TasselTheme { AppScreen(state, viewModel::handle) }
        }
        private var nanos = 0L

        fun frames(count: Int = 20) = repeat(count) {
            scope.testScheduler.advanceUntilIdle()
            nanos += FRAME_NANOS
            scene.render(nanos)
        }

        fun close() = scene.close()
    }

    private companion object {
        const val FRAME_NANOS = 16_000_000L
        const val GC_ROUNDS = 5
        const val GC_PAUSE_MS = 50L
    }
}
