package net.maizegenetics.tassel.math

import kotlin.random.Random
import kotlin.test.Test
import kotlin.test.assertContentEquals
import kotlin.time.measureTime

/**
 * [HouseholderQr] before and after its reflectors went through [DenseKernels.reflect] several columns per pass:
 * [columnAtATimeQr] and [columnAtATimeApply] (one `dot` and one `axpy` per column) against [HouseholderQr.of],
 * [HouseholderQr.applyQt], and [HouseholderQr.applyQ], on one thread. The shapes are MLM's per-missingness-pattern
 * base at 1,000 taxa (about twenty dropped-row indicators and four fixed effects), the tutorial's 281 taxa, and the
 * right-hand sides the MLM and GLM kernels rotate. The results are checked bit for bit before they are timed.
 *
 * Stays out of CI. Run with `TASSEL_BENCHMARK=1 ./gradlew :tassel-core:jvmTest --tests '*HouseholderQrBenchmarkTest*'
 * --rerun --no-configuration-cache -i`; `TASSEL_BENCHMARK_RUNS` sets the timed runs per row (default 5, after one
 * warm-up), and the median is reported.
 */
class HouseholderQrBenchmarkTest {
    @Test
    fun householderQr() {
        if (System.getenv("TASSEL_BENCHMARK") != "1") return
        val runs = System.getenv("TASSEL_BENCHMARK_RUNS")?.toInt() ?: 5
        println("| Operation | Shape | Column at a time | Blocked | Speedup |")
        println("|---|---|---|---|---|")
        for ((rows, columns, pivot) in listOf(
            Triple(1_000, 24, false),
            Triple(1_000, 24, true),
            Triple(1_000, 64, false),
            Triple(281, 8, false),
        )) {
            val a = matrix(rows, columns, Random(rows + columns))
            val expected = columnAtATimeQr(a, pivot)
            val actual = HouseholderQr.of(a, pivot)
            assertContentEquals(expected.factor.map { it.toRawBits() }, actual.rawFactor().map { it.toRawBits() })
            val before = time(runs) { columnAtATimeQr(a, pivot) }
            val after = time(runs) { HouseholderQr.of(a, pivot) }
            row("factor (pivot=$pivot)", "$rows x $columns", before, after)
        }
        val base = HouseholderQr.of(matrix(1_000, 24, Random(1)), pivot = false)
        val factor = base.rawFactor()
        val tau = base.rawTau()
        for (count in listOf(1, 2, 8, 64)) {
            val b = matrix(1_000, count, Random(count))
            for (transpose in listOf(true, false)) {
                val expected = b.copy().also { columnAtATimeApply(factor, tau, 1_000, it, transpose) }
                val actual = b.copy().also { if (transpose) base.applyQt(it) else base.applyQ(it) }
                assertContentEquals(expected.data.map { it.toRawBits() }, actual.data.map { it.toRawBits() })
                val work = b.copy()
                val before = time(runs) { columnAtATimeApply(factor, tau, 1_000, work, transpose) }
                val after = time(runs) { if (transpose) base.applyQt(work) else base.applyQ(work) }
                row(if (transpose) "Q' B" else "Q B", "1,000 x 24 base, $count columns", before, after)
            }
        }
    }

    private fun row(operation: String, shape: String, before: Double, after: Double) {
        println(
            "| $operation | $shape | %.1f us | %.1f us | %.2f x |".format(before * 1e6, after * 1e6, before / after),
        )
    }

    /** Median seconds per call over [runs] timed batches, each long enough (about 0.2 s) to time reliably. */
    private fun time(runs: Int, block: () -> Unit): Double {
        var calls = 1
        while (measureTime { repeat(calls) { block() } }.inWholeMilliseconds < 200) calls *= 2
        return List(runs) { measureTime { repeat(calls) { block() } }.inWholeNanoseconds / 1e9 / calls }
            .sorted()[runs / 2]
    }

    private fun matrix(rows: Int, columns: Int, random: Random) =
        DenseMatrix(rows, columns, DoubleArray(rows * columns) { random.nextDouble(-1.0, 1.0) })
}
