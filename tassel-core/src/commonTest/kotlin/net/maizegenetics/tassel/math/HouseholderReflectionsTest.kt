package net.maizegenetics.tassel.math

import kotlin.math.abs
import kotlin.math.max
import kotlin.math.min
import kotlin.math.pow
import kotlin.math.sqrt
import kotlin.random.Random
import kotlin.test.Test
import kotlin.test.assertContentEquals
import kotlin.test.assertEquals
import kotlin.test.assertFailsWith
import kotlin.test.assertTrue

/**
 * [PureKotlinDenseKernels.reflect], which applies a Householder reflector to several columns per pass, and the
 * [HouseholderQr] built on it, against the column-at-a-time code they replaced ([columnAtATimeReflect],
 * [columnAtATimeQr]): every value is compared as raw bits. The data spans forty binary orders of magnitude with signed
 * zeros and all-zero columns, so a sum taken in any other order, or a zero `w` added instead of skipped, shows up; each
 * test also checks that a reversed summation order does give different bits on its data.
 */
class HouseholderReflectionsTest {
    private val kernels = PureKotlinDenseKernels { 1 }

    @Test
    fun reflectIsBitIdenticalToOneColumnAtATime() {
        val random = Random(230)
        var orderMatters = false
        repeat(300) { case ->
            val length = random.nextInt(1, 60)
            val count = if (case < 20) case else random.nextInt(0, 23)
            val stride = length + random.nextInt(0, 3)
            val tau = when (case % 7) {
                0 -> 0.0
                1 -> 2.0
                else -> random.nextDouble(0.5, 2.0)
            }
            val vOffset = random.nextInt(0, 3)
            val v = spread(vOffset + length - 1, random)
            val cOffset = random.nextInt(0, 3)
            val c = spread(cOffset + count * stride + 2, random)
            // Some columns entirely zero (signed), so w is zero and the column must be left exactly as it was.
            for (j in 0 until count) {
                if (random.nextInt(5) == 0) {
                    for (i in 0 until length) c[cOffset + j * stride + i] = if (random.nextBoolean()) 0.0 else -0.0
                }
            }
            val expected = c.copyOf().also { columnAtATimeReflect(length, tau, v, vOffset, it, cOffset, stride, count) }
            val actual = c.copyOf().also { kernels.reflect(length, tau, v, vOffset, it, cOffset, stride, count) }
            assertBitsEqual(expected, actual, "length=$length count=$count stride=$stride tau=$tau")
            val reversed = c.copyOf().also {
                columnAtATimeReflect(length, tau, v, vOffset, it, cOffset, stride, count, ::reversedDot)
            }
            if (!bitsEqual(expected, reversed)) orderMatters = true
        }
        assertTrue(orderMatters, "no case's sums depend on their order")
    }

    @Test
    fun factorizationIsBitIdenticalToOneColumnAtATime() {
        val random = Random(231)
        var orderMatters = false
        repeat(160) { case ->
            val rows = random.nextInt(1, 45)
            val columns = if (case < 26) case % 13 + 1 else random.nextInt(1, 20)
            val pivot = case % 2 == 0
            val a = DenseMatrix(rows, columns, spread(rows * columns, random))
            when (case % 5) {
                // A repeated column and a near copy: rank deficiency, and norm downdates that cancel and are
                // recomputed.
                1 -> if (columns >= 3) {
                    for (i in 0 until rows) {
                        a[i, columns - 1] = a[i, 0]
                        a[i, 1] = a[i, 2] * (1.0 + 1e-9 * random.nextDouble())
                    }
                }
                // An all-zero column, so a reflector has tau = 0 and w is zero on it.
                2 -> for (i in 0 until rows) a[i, columns / 2] = if (random.nextBoolean()) 0.0 else -0.0
            }
            val tolerance = if (case % 3 == 0) 0.0 else null
            val expected = columnAtATimeQr(a, pivot, tolerance)
            val actual = HouseholderQr.of(a, pivot, tolerance)
            val label = "$rows x $columns pivot=$pivot"
            assertBitsEqual(expected.factor, actual.rawFactor(), "factor $label")
            assertBitsEqual(expected.tau, actual.rawTau(), "tau $label")
            assertContentEquals(expected.permutation, actual.permutation(), "permutation $label")
            assertEquals(expected.rank, actual.rank, "rank $label")
            if (!bitsEqual(expected.factor, columnAtATimeQr(a, pivot, tolerance, ::reversedDot).factor)) {
                orderMatters = true
            }
        }
        assertTrue(orderMatters, "no factorization depends on the order of its sums")
    }

    @Test
    fun applyQtAndApplyQOnMatricesAreBitIdenticalToOneColumnAtATime() {
        val random = Random(232)
        var orderMatters = false
        repeat(60) { case ->
            val rows = random.nextInt(1, 50)
            val columns = random.nextInt(1, min(rows, 12) + 1)
            val qr = HouseholderQr.of(DenseMatrix(rows, columns, spread(rows * columns, random)), case % 2 == 0)
            val factor = qr.rawFactor()
            val tau = qr.rawTau()
            // Right-hand sides from none to past two of applyQt's panels, so every remainder is covered.
            val count = if (case < 20) case else random.nextInt(0, 30)
            val b = DenseMatrix(rows, count, spread(rows * count, random))
            for (j in 0 until count) if (random.nextInt(6) == 0) for (i in 0 until rows) b[i, j] = 0.0
            val label = "$rows x $columns, $count right-hand sides"

            val expectedQt = b.copy().also { columnAtATimeApply(factor, tau, rows, it, transpose = true) }
            val actualQt = b.copy().also { qr.applyQt(it) }
            assertBitsEqual(expectedQt.data, actualQt.data, "Q' $label")
            // The first few columns of a workspace alone: they get the same bits and the others stay as they were.
            val first = random.nextInt(0, count + 1)
            val partly = b.copy().also { qr.applyQt(it, first) }
            val expected = expectedQt.data.copyOf(first * rows) + b.data.copyOfRange(first * rows, count * rows)
            assertBitsEqual(expected, partly.data, "Q' of the first $first of $label")
            val expectedQ = b.copy().also { columnAtATimeApply(factor, tau, rows, it, transpose = false) }
            val actualQ = b.copy().also { qr.applyQ(it) }
            assertBitsEqual(expectedQ.data, actualQ.data, "Q $label")
            if (count > 0) {
                val vector = b.data.copyOf(rows)
                assertBitsEqual(expectedQt.data.copyOf(rows), vector.copyOf().also { qr.applyQt(it) }, "Q' b $label")
                assertBitsEqual(expectedQ.data.copyOf(rows), vector.copyOf().also { qr.applyQ(it) }, "Q b $label")
            }
            val reversed = b.copy().also { columnAtATimeApply(factor, tau, rows, it, true, ::reversedDot) }
            if (!bitsEqual(expectedQt.data, reversed.data)) orderMatters = true
        }
        assertTrue(orderMatters, "no rotation depends on the order of its sums")
    }

    @Test
    fun theFactorizationAndItsProductsReflectThroughTheHook() {
        val a = DenseMatrix(20, 6, spread(120, Random(233)))
        val reference = HouseholderQr.of(a, pivot = false)
        val b = DenseMatrix(20, 3, spread(60, Random(234)))
        val expected = b.copy().also { reference.applyQt(it) }
        val saved = denseKernels
        try {
            val counting = CountingReflections(PureKotlinDenseKernels { 3 })
            denseKernels = counting
            val qr = HouseholderQr.of(a, pivot = false)
            assertTrue(counting.reflections > 0, "the factorization must go through the hook")
            counting.reflections = 0
            val actual = b.copy().also { qr.applyQt(it) }
            assertEquals(6, counting.reflections, "one call per reflector for three right-hand sides")
            assertBitsEqual(expected.data, actual.data, "the hook's results")
        } finally {
            denseKernels = saved
        }
    }

    @Test
    fun reflectRejectsBadArguments() {
        val c = DoubleArray(8)
        assertFailsWith<IllegalArgumentException> { kernels.reflect(0, 1.0, c, 0, c, 0, 4, 1) }
        assertFailsWith<IllegalArgumentException> { kernels.reflect(2, 1.0, c, 0, c, 0, 4, -1) }
        assertFailsWith<IllegalArgumentException> { kernels.reflect(4, 1.0, c, 0, c, 0, 3, 2) }
    }

    private class CountingReflections(private val delegate: DenseKernels) : DenseKernels by delegate {
        var reflections = 0

        override fun reflect(
            length: Int,
            tau: Double,
            v: DoubleArray,
            vOffset: Int,
            c: DoubleArray,
            cOffset: Int,
            stride: Int,
            count: Int,
        ) {
            reflections++
            delegate.reflect(length, tau, v, vOffset, c, cOffset, stride, count)
        }
    }

    /** Values over forty binary orders of magnitude, a fifth of them signed zeros, so rounding depends on order. */
    private fun spread(size: Int, random: Random) = DoubleArray(size) {
        when (random.nextInt(10)) {
            0 -> 0.0
            1 -> -0.0
            else -> random.nextDouble(-1.0, 1.0) * 2.0.pow(random.nextInt(-20, 21))
        }
    }

    private fun bitsEqual(expected: DoubleArray, actual: DoubleArray): Boolean =
        expected.size == actual.size && expected.indices.all { expected[it].toRawBits() == actual[it].toRawBits() }

    private fun assertBitsEqual(expected: DoubleArray, actual: DoubleArray, message: String) =
        assertContentEquals(expected.map { it.toRawBits() }, actual.map { it.toRawBits() }, message)
}

/** A dot product of `n` values, as [DenseKernels.dot] takes its arguments. */
internal typealias DotProduct = (n: Int, x: DoubleArray, xOffset: Int, y: DoubleArray, yOffset: Int) -> Double

/** [PureKotlinDenseKernels.dot]: one accumulator from zero, in order. */
internal fun forwardDot(n: Int, x: DoubleArray, xOffset: Int, y: DoubleArray, yOffset: Int): Double {
    var sum = 0.0
    for (i in 0 until n) sum += x[xOffset + i] * y[yOffset + i]
    return sum
}

/** The same products summed from the bottom: a different order, for checking that the tests can tell orders apart. */
internal fun reversedDot(n: Int, x: DoubleArray, xOffset: Int, y: DoubleArray, yOffset: Int): Double {
    var sum = 0.0
    for (i in n - 1 downTo 0) sum += x[xOffset + i] * y[yOffset + i]
    return sum
}

/** [PureKotlinDenseKernels.axpy], which leaves `y` alone when `alpha` is zero. */
private fun axpyOracle(n: Int, alpha: Double, x: DoubleArray, xOffset: Int, y: DoubleArray, yOffset: Int) {
    if (alpha == 0.0) return
    for (i in 0 until n) y[yOffset + i] += alpha * x[xOffset + i]
}

/**
 * [DenseKernels.reflect] as `HouseholderQr` did it before the kernel: one [dot] and one axpy per column, a column at a
 * time. The bit-identity oracle for [PureKotlinDenseKernels.reflect].
 */
internal fun columnAtATimeReflect(
    length: Int,
    tau: Double,
    v: DoubleArray,
    vOffset: Int,
    c: DoubleArray,
    cOffset: Int,
    stride: Int,
    count: Int,
    dot: DotProduct = ::forwardDot,
) {
    if (tau == 0.0) return
    val tail = length - 1
    for (j in 0 until count) {
        val offset = cOffset + j * stride
        val w = tau * (c[offset] + dot(tail, v, vOffset, c, offset + 1))
        c[offset] -= w
        axpyOracle(tail, -w, v, vOffset, c, offset + 1)
    }
}

/** The stored factorization [columnAtATimeQr] produces, as `HouseholderQr` holds it. */
internal class ColumnAtATimeQr(val factor: DoubleArray, val tau: DoubleArray, val permutation: IntArray, val rank: Int)

/**
 * `HouseholderQr.of` as it was before its reflections went through [DenseKernels.reflect]: each reflector applied to
 * the trailing columns one at a time, each column's norm downdated right after. The bit-identity oracle for the
 * factorization, and the "before" of `HouseholderQrBenchmarkTest`.
 */
internal fun columnAtATimeQr(
    matrix: DenseMatrix,
    pivot: Boolean = true,
    relativeTolerance: Double? = null,
    dot: DotProduct = ::forwardDot,
): ColumnAtATimeQr {
    val epsilon = 2.220446049250313E-16
    val recomputeThreshold = 1.4901161193847656E-8
    val m = matrix.rows
    val n = matrix.columns
    val steps = min(m, n)
    val data = matrix.data.copyOf()
    val tau = DoubleArray(steps)
    val permutation = IntArray(n) { it }
    val current = if (pivot) DoubleArray(n) { norm2(data, it * m, m) } else DoubleArray(0)
    val original = current.copyOf()
    for (k in 0 until steps) {
        if (pivot) {
            var best = k
            for (j in k + 1 until n) if (current[j] > current[best]) best = j
            if (best != k) {
                for (r in 0 until m) {
                    val swap = data[k * m + r]
                    data[k * m + r] = data[best * m + r]
                    data[best * m + r] = swap
                }
                val index = permutation[k]
                permutation[k] = permutation[best]
                permutation[best] = index
                current[best] = current[k]
                original[best] = original[k]
            }
        }
        val tail = m - k - 1
        val alpha = data[k * m + k]
        val tailNorm = norm2(data, k * m + k + 1, tail)
        if (tailNorm == 0.0) {
            tau[k] = 0.0
        } else {
            val beta = if (alpha >= 0.0) -pythag(alpha, tailNorm) else pythag(alpha, tailNorm)
            tau[k] = (beta - alpha) / beta
            val scale = 1.0 / (alpha - beta)
            for (r in k + 1 until m) data[k * m + r] *= scale
            data[k * m + k] = beta
        }
        for (j in k + 1 until n) {
            val t = tau[k]
            if (t != 0.0) {
                val w = t * (data[j * m + k] + dot(tail, data, k * m + k + 1, data, j * m + k + 1))
                data[j * m + k] -= w
                axpyOracle(tail, -w, data, k * m + k + 1, data, j * m + k + 1)
            }
            if (pivot && current[j] != 0.0) {
                val ratio = abs(data[j * m + k]) / current[j]
                val remaining = max(0.0, 1.0 - ratio * ratio)
                val drift = current[j] / original[j]
                if (remaining * drift * drift <= recomputeThreshold) {
                    current[j] = norm2(data, j * m + k + 1, tail)
                    original[j] = current[j]
                } else {
                    current[j] *= sqrt(remaining)
                }
            }
        }
    }
    var rank = 0
    if (steps > 0) {
        val tolerance = (relativeTolerance ?: (max(m, n) * epsilon)) * abs(data[0])
        while (rank < steps && abs(data[rank * m + rank]) > tolerance) rank++
    }
    return ColumnAtATimeQr(data, tau, permutation, rank)
}

/**
 * `Q' b` ([transpose]) or `Q b` for every column of [b], a column at a time, from a stored [factor] with [rows] rows
 * and its [tau]: `HouseholderQr.applyQt` and `applyQ` before they went through [DenseKernels.reflect].
 */
internal fun columnAtATimeApply(
    factor: DoubleArray,
    tau: DoubleArray,
    rows: Int,
    b: DenseMatrix,
    transpose: Boolean,
    dot: DotProduct = ::forwardDot,
) {
    val order = if (transpose) tau.indices else tau.indices.reversed()
    for (c in 0 until b.columns) {
        for (k in order) {
            columnAtATimeReflect(rows - k, tau[k], factor, k * rows + k + 1, b.data, c * rows + k, rows, 1, dot)
        }
    }
}
