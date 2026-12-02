package net.maizegenetics.tassel.stats.mixed

import kotlinx.coroutines.test.runTest
import net.maizegenetics.tassel.ops.Progress
import kotlin.coroutines.cancellation.CancellationException
import kotlin.test.Test
import kotlin.test.assertEquals
import kotlin.test.assertFailsWith
import kotlin.test.assertTrue
import kotlin.time.Duration.Companion.minutes

/** The `O(n^3)` step of a null model reports progress and stops when the reporter cancels (#196). */
class NullModelProgressTest {
    @Test
    fun aTwoThousandTaxonDecompositionReportsProgressAndCanBeCancelled() = runTest(timeout = 5.minutes) {
        val n = 2_000
        val fixtures = MixedModelFixtures
        val incidence = KinshipIncidence.of(fixtures.ar1Kinship(n, 0.5), fixtures.names(n))
        val reports = ArrayList<Progress>()
        val stopped = assertFailsWith<CancellationException> {
            NullMixedModel.fit(fixtures.gaussians(n, seed = 50), fixtures.design(n), incidence) { progress ->
                reports += progress
                val cancelNow = progress.message == DECOMPOSING && progress.completed >= STOP_AT
                if (cancelNow) throw CancellationException("stop")
            }
        }
        assertEquals("stop", stopped.message)
        assertEquals("Checking kinship matrix", reports.first().message)
        val decomposing = reports.filter { it.message == DECOMPOSING }
        assertTrue(decomposing.size >= 2, "decomposition reports: $decomposing")
        assertTrue(decomposing.zipWithNext().all { (a, b) -> a.completed <= b.completed }, "progress went backwards")
        assertEquals(STOP_AT, decomposing.last().completed)
        assertTrue(decomposing.last().fraction < 0.01, "cancelled at ${decomposing.last().fraction}, not early")
        assertTrue(reports.none { it.message == "Estimating variance components" }, "the search ran after cancelling")
    }

    private companion object {
        const val DECOMPOSING = "Decomposing kinship matrix"

        /** Thousandths of the decomposition; the reporter cancels at the first report this far in. */
        const val STOP_AT = 2L
    }
}
