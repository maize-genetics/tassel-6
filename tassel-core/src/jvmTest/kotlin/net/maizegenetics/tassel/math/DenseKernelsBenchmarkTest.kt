package net.maizegenetics.tassel.math

import kotlinx.coroutines.Dispatchers
import kotlinx.coroutines.runBlocking
import net.maizegenetics.tassel.distance.kinshipWorkerCount
import kotlin.random.Random
import kotlin.test.Test
import kotlin.test.assertContentEquals
import kotlin.time.measureTime

/**
 * The `transposeA` product `U' M` that rotates MLM marker columns, before and after its panels:
 * [dotByDotTransposedGemm] (one `dot` per element) against [PureKotlinDenseKernels.gemm], on one worker and on every
 * core, at the tutorial's 281 taxa and at 1,000. The results are checked bit for bit before they are timed.
 *
 * Stays out of CI. Run with `TASSEL_BENCHMARK=1 ./gradlew :tassel-core:jvmTest --tests '*DenseKernelsBenchmarkTest*'
 * --rerun --no-configuration-cache -i`; `TASSEL_BENCHMARK_RUNS` sets the timed runs per row (default 3, after one
 * warm-up), and the median is reported.
 */
class DenseKernelsBenchmarkTest {
    @Test
    fun transposedGemm() {
        if (System.getenv("TASSEL_BENCHMARK") != "1") return
        val runs = System.getenv("TASSEL_BENCHMARK_RUNS")?.toInt() ?: 3
        runBlocking(Dispatchers.Default) {
            println("| Kernel | Workers | U | M columns | Median | GFLOP/s |")
            println("|---|---|---|---|---|---|")
            for ((n, columns) in listOf(281 to 2_000, 1_000 to 2_000)) {
                val random = Random(n)
                val u = DenseMatrix(n, n, DoubleArray(n * n) { random.nextDouble(-1.0, 1.0) })
                val markers = DenseMatrix(n, columns, DoubleArray(n * columns) { random.nextDouble(0.0, 2.0) })
                for (workers in listOf(1, kinshipWorkerCount()).distinct()) {
                    val panels = PureKotlinDenseKernels { workers }
                    val before = DenseMatrix(n, columns)
                    val after = DenseMatrix(n, columns)
                    dotByDotTransposedGemm(false, 1.0, u, markers, 0.0, before, workers)
                    panels.gemm(true, false, 1.0, u, markers, 0.0, after)
                    assertContentEquals(before.data.map { it.toRawBits() }, after.data.map { it.toRawBits() })
                    val flops = 2.0 * n * n * columns
                    val rows = listOf(
                        "one dot per element" to
                            suspend { dotByDotTransposedGemm(false, 1.0, u, markers, 0.0, before, workers) },
                        "panels" to suspend { panels.gemm(true, false, 1.0, u, markers, 0.0, after) },
                    )
                    for ((name, block) in rows) {
                        block()
                        val seconds = List(runs) { measureTime { block() }.inWholeNanoseconds / 1e9 }.sorted()[runs / 2]
                        val gflops = flops / seconds / 1e9
                        println("| $name | $workers | $n x $n | $columns | %.3f s | %.1f |".format(seconds, gflops))
                    }
                }
            }
        }
    }
}
