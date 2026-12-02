package net.maizegenetics.tassel.association

import kotlinx.coroutines.Dispatchers
import kotlinx.coroutines.runBlocking
import kotlinx.coroutines.withContext
import kotlin.test.Test
import kotlin.test.assertEquals

/**
 * The MLM kernel on real threads: `commonTest` runs its workers one after another on a test dispatcher, so this runs
 * them on `Dispatchers.Default` (as the JVM engine does), with P3D and EachMarker and every dropped-row strategy, and
 * checks the bytes do not move.
 */
class MlmJvmTest {
    @Test
    fun workersOnTheDefaultDispatcherGiveTheBytesOfOneWorker() = runBlocking {
        val (data, kinship) = randomMlmDesign(seed = 23, taxa = 90, markers = 120, missingRate = 0.05)
        for (method in listOf(VarianceEstimation.P3d, VarianceEstimation.EachMarker)) {
            for (rows in MlmDroppedRows.entries) {
                suspend fun run(workers: Int) = withContext(Dispatchers.Default) {
                    val table = mlmTable(
                        data,
                        kinship,
                        GenotypeMarkerSource.of(data.data),
                        MlmOptions(varianceEstimation = method, blockSize = 64),
                        tuning = MlmTuning(droppedRows = rows),
                        workers = workers,
                    )
                    table.records.map { it.toString() }.toList() + table.effects.map { it.toString() }
                }
                val one = run(1)
                for (workers in listOf(3, maxOf(8, associationWorkerCount()))) {
                    // Twice each: a scheduling-dependent result would show up as a difference between runs.
                    repeat(2) { assertEquals(one, run(workers), "$method, $rows, $workers workers") }
                }
            }
        }
    }
}
