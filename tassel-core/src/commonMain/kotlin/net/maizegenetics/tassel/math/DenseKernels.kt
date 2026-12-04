package net.maizegenetics.tassel.math

import kotlinx.coroutines.async
import kotlinx.coroutines.awaitAll
import kotlinx.coroutines.coroutineScope
import net.maizegenetics.tassel.distance.kinshipWorkerCount
import net.maizegenetics.tassel.distance.pairBands

/**
 * BLAS-style level-1, level-2, and level-3 kernels on column-major [DenseMatrix] storage.
 *
 * Everything the decompositions and the model layer multiply goes through [denseKernels], so a later platform
 * backend (native BLAS, FFM, a GPU) can replace the product kernels and leave callers alone, the way
 * `kinshipTriangleUpdate` does for kinship (ADR-0020, ADR-0025). The default is [PureKotlinDenseKernels].
 *
 * An implementation must not change results with the number of workers: the order in which each output element is
 * accumulated is fixed by the arguments alone, and workers only decide which elements a thread computes. Different
 * backends may of course round differently from each other.
 *
 * This is an `interface` rather than the `fun interface` of the kinship hook because it has several operations; a
 * `fun interface` allows exactly one abstract member.
 *
 * Conventions follow BLAS: `beta = 0` overwrites the destination without reading it, so a `NaN` or garbage left in a
 * reused workspace cannot leak into the result; sizes are validated and a mismatch throws
 * [IllegalArgumentException].
 */
internal interface DenseKernels {
    /** `sum_i x[xOffset + i] * y[yOffset + i]` for `i` in `0 until n`. */
    fun dot(n: Int, x: DoubleArray, xOffset: Int, y: DoubleArray, yOffset: Int): Double

    /** `y[yOffset + i] += alpha * x[xOffset + i]` for `i` in `0 until n`. */
    fun axpy(n: Int, alpha: Double, x: DoubleArray, xOffset: Int, y: DoubleArray, yOffset: Int)

    /**
     * Applies the Householder reflector `H = I - tau u u'` from the left to [count] columns of [c], as LAPACK `dlarf`
     * does: `u` is an implied `1` followed by the [length] `- 1` values of [v] from [vOffset], and column `j` is the
     * [length] values of [c] from `cOffset + j * stride`. Each column `x` becomes `x - w u`, where
     * `w = tau * (x[0] + dot(length - 1, v, vOffset, x, 1))`: `x[0] -= w`, then the rest of `x` is updated as [axpy]
     * with `alpha = -w` would update it (so not at all when `w` is zero). A `tau` of zero leaves [c] alone.
     *
     * Columns do not interact, so a column's bits do not depend on [count] or on which columns are reflected together.
     * [v] may be the same array as [c] if the reflector does not overlap the columns. This is the trailing update of
     * [HouseholderQr] and its `Q'` and `Q` products.
     */
    fun reflect(
        length: Int,
        tau: Double,
        v: DoubleArray,
        vOffset: Int,
        c: DoubleArray,
        cOffset: Int,
        stride: Int,
        count: Int,
    )

    /**
     * `y = alpha * op(a) * x + beta * y`, where `op(a)` is `a'` when [transpose] is true. [x] has `op(a).columns`
     * values and [y] has `op(a).rows` values.
     */
    fun gemv(transpose: Boolean, a: DenseMatrix, alpha: Double, x: DoubleArray, beta: Double, y: DoubleArray)

    /**
     * `c = alpha * op(a) * op(b) + beta * c`, where [transposeA] and [transposeB] select `op`. [c] is
     * `op(a).rows x op(b).columns`.
     */
    suspend fun gemm(
        transposeA: Boolean,
        transposeB: Boolean,
        alpha: Double,
        a: DenseMatrix,
        b: DenseMatrix,
        beta: Double,
        c: DenseMatrix,
    )

    /**
     * Symmetric rank-k update of the lower triangle of [c], which is `n x n`: `c = alpha * a * a' + beta * c` when
     * [transpose] is false (`a` is `n x k`), `c = alpha * a' * a + beta * c` when it is true (`a` is `k x n`). The
     * strict upper triangle of [c] is neither read nor written.
     */
    suspend fun syrk(transpose: Boolean, alpha: Double, a: DenseMatrix, beta: Double, c: DenseMatrix)
}

/** The kernels every dense routine calls. Off-by-default spikes and later backends assign a different one. */
internal var denseKernels: DenseKernels = PureKotlinDenseKernels()

/**
 * Plain Kotlin kernels. [gemm] and [syrk] split the columns of the result across up to `workers()` coroutines; each
 * column is computed by one coroutine in a fixed order, so the bits do not depend on the split. The coroutines
 * inherit the caller's dispatcher: the JVM and native engines run them on `Dispatchers.Default`, a test dispatcher
 * and the browser's single thread run them one after another. [gemm] with `transposeA` computes several output
 * columns per pass over `a`, and [reflect] reflects several columns per pass over the reflector, each element still
 * summed exactly as one [dot] would sum it.
 */
internal class PureKotlinDenseKernels(private val workers: () -> Int = ::kinshipWorkerCount) : DenseKernels {
    override fun dot(n: Int, x: DoubleArray, xOffset: Int, y: DoubleArray, yOffset: Int): Double {
        var sum = 0.0
        for (i in 0 until n) sum += x[xOffset + i] * y[yOffset + i]
        return sum
    }

    override fun axpy(n: Int, alpha: Double, x: DoubleArray, xOffset: Int, y: DoubleArray, yOffset: Int) {
        if (alpha == 0.0) return
        for (i in 0 until n) y[yOffset + i] += alpha * x[xOffset + i]
    }

    /**
     * Reflects four columns per pass over [v] while that many are left, then two, then one. Each column's
     * dot product has an accumulator of its own that starts at zero and adds its products from the top, as [dot] sums
     * them, and each update is [axpy]'s; so the bits are those of one [dot] and one [axpy] per column, and blocking
     * only decides which columns are in flight together. Independent sums hide the add latency that bounds a single
     * [dot], and `v` is read once per pass rather than once per column.
     */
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
        require(length >= 1) { "length must be positive, got $length" }
        require(count >= 0) { "count must not be negative, got $count" }
        require(count <= 1 || stride >= length) { "stride $stride is shorter than the columns ($length)" }
        if (tau == 0.0) return
        val tail = length - 1
        var offset = cOffset
        var left = count
        while (left >= 4) {
            reflect4(tail, tau, v, vOffset, c, offset, stride)
            offset += 4 * stride
            left -= 4
        }
        if (left >= 2) {
            reflect2(tail, tau, v, vOffset, c, offset, stride)
            offset += 2 * stride
            left -= 2
        }
        if (left == 1) {
            val w = tau * (c[offset] + dot(tail, v, vOffset, c, offset + 1))
            c[offset] -= w
            axpy(tail, -w, v, vOffset, c, offset + 1)
        }
    }

    /** [reflect] on the four columns from [offset], [stride] apart, each [tail] `+ 1` values long. */
    private fun reflect4(
        tail: Int,
        tau: Double,
        v: DoubleArray,
        vOffset: Int,
        c: DoubleArray,
        offset: Int,
        stride: Int,
    ) {
        val x0 = offset + 1
        val x1 = x0 + stride
        val x2 = x1 + stride
        val x3 = x2 + stride
        var s0 = 0.0
        var s1 = 0.0
        var s2 = 0.0
        var s3 = 0.0
        for (i in 0 until tail) {
            val u = v[vOffset + i]
            s0 += u * c[x0 + i]
            s1 += u * c[x1 + i]
            s2 += u * c[x2 + i]
            s3 += u * c[x3 + i]
        }
        val w0 = tau * (c[x0 - 1] + s0)
        val w1 = tau * (c[x1 - 1] + s1)
        val w2 = tau * (c[x2 - 1] + s2)
        val w3 = tau * (c[x3 - 1] + s3)
        c[x0 - 1] -= w0
        c[x1 - 1] -= w1
        c[x2 - 1] -= w2
        c[x3 - 1] -= w3
        if (w0 != 0.0 && w1 != 0.0 && w2 != 0.0 && w3 != 0.0) {
            val a0 = -w0
            val a1 = -w1
            val a2 = -w2
            val a3 = -w3
            for (i in 0 until tail) {
                val u = v[vOffset + i]
                c[x0 + i] += a0 * u
                c[x1 + i] += a1 * u
                c[x2 + i] += a2 * u
                c[x3 + i] += a3 * u
            }
        } else {
            // A zero w leaves its column alone, as axpy does; adding (-0.0 * u) would turn a -0.0 into 0.0.
            axpy(tail, -w0, v, vOffset, c, x0)
            axpy(tail, -w1, v, vOffset, c, x1)
            axpy(tail, -w2, v, vOffset, c, x2)
            axpy(tail, -w3, v, vOffset, c, x3)
        }
    }

    /** [reflect] on the two columns from [offset], [stride] apart, each [tail] `+ 1` values long. */
    private fun reflect2(
        tail: Int,
        tau: Double,
        v: DoubleArray,
        vOffset: Int,
        c: DoubleArray,
        offset: Int,
        stride: Int,
    ) {
        val x0 = offset + 1
        val x1 = x0 + stride
        var s0 = 0.0
        var s1 = 0.0
        for (i in 0 until tail) {
            val u = v[vOffset + i]
            s0 += u * c[x0 + i]
            s1 += u * c[x1 + i]
        }
        val w0 = tau * (c[x0 - 1] + s0)
        val w1 = tau * (c[x1 - 1] + s1)
        c[x0 - 1] -= w0
        c[x1 - 1] -= w1
        if (w0 != 0.0 && w1 != 0.0) {
            val a0 = -w0
            val a1 = -w1
            for (i in 0 until tail) {
                val u = v[vOffset + i]
                c[x0 + i] += a0 * u
                c[x1 + i] += a1 * u
            }
        } else {
            axpy(tail, -w0, v, vOffset, c, x0)
            axpy(tail, -w1, v, vOffset, c, x1)
        }
    }

    override fun gemv(transpose: Boolean, a: DenseMatrix, alpha: Double, x: DoubleArray, beta: Double, y: DoubleArray) {
        val outputs = if (transpose) a.columns else a.rows
        val inputs = if (transpose) a.rows else a.columns
        require(x.size == inputs) { "x has ${x.size} values, expected $inputs" }
        require(y.size == outputs) { "y has ${y.size} values, expected $outputs" }
        scale(y, 0, outputs, beta)
        if (transpose) {
            for (j in 0 until a.columns) y[j] += alpha * dot(a.rows, a.data, j * a.rows, x, 0)
        } else {
            for (j in 0 until a.columns) axpy(a.rows, alpha * x[j], a.data, j * a.rows, y, 0)
        }
    }

    override suspend fun gemm(
        transposeA: Boolean,
        transposeB: Boolean,
        alpha: Double,
        a: DenseMatrix,
        b: DenseMatrix,
        beta: Double,
        c: DenseMatrix,
    ) {
        val m = if (transposeA) a.columns else a.rows
        val k = if (transposeA) a.rows else a.columns
        val kb = if (transposeB) b.columns else b.rows
        val n = if (transposeB) b.rows else b.columns
        require(k == kb) { "inner dimensions differ: op(a) has $k columns, op(b) has $kb rows" }
        require(c.rows == m && c.columns == n) { "c is ${c.rows} x ${c.columns}, expected $m x $n" }
        val bands = evenBands(n, workers())
        if (transposeA) {
            runBands(bands) { columns -> transposedProduct(transposeB, alpha, a, b, beta, c, columns) }
            return
        }
        runBands(bands) { columns ->
            for (j in columns) {
                val out = j * m
                scale(c.data, out, m, beta)
                for (l in 0 until k) {
                    val scalar = alpha * (if (transposeB) b.data[l * b.rows + j] else b.data[j * b.rows + l])
                    axpy(m, scalar, a.data, l * a.rows, c.data, out)
                }
            }
        }
    }

    /**
     * Columns [columns] of `c = alpha * a' * op(b) + beta * c`, the product that rotates marker columns by `U'`.
     *
     * Each element is `c[i, j]` after [scale] by `beta`, plus `alpha * s`, where `s` is the dot product of `a[:, i]`
     * and `op(b)[:, j]` summed in one accumulator from `l = 0` up, exactly as [dot] sums it; so the bits are those of
     * an element-by-element product, and blocking only decides which elements are in flight together. [PANEL] columns of
     * `op(b)` are copied side by side into a panel, and [panelDots] walks two columns of `a` down it at once: eight
     * independent sums hide the add latency that bounds a single [dot], and `a` is read once per panel rather than
     * once per output column. A last panel narrower than [PANEL] is padded with zeros whose sums are thrown away.
     */
    private fun transposedProduct(
        transposeB: Boolean,
        alpha: Double,
        a: DenseMatrix,
        b: DenseMatrix,
        beta: Double,
        c: DenseMatrix,
        columns: IntRange,
    ) {
        val m = a.columns
        val k = a.rows
        val panel = DoubleArray(k * PANEL)
        var first = columns.first
        while (first <= columns.last) {
            val width = minOf(PANEL, columns.last + 1 - first)
            for (r in 0 until PANEL) {
                val j = first + r
                if (r < width) {
                    scale(c.data, j * m, m, beta)
                    if (transposeB) {
                        for (l in 0 until k) panel[l * PANEL + r] = b.data[l * b.rows + j]
                    } else {
                        for (l in 0 until k) panel[l * PANEL + r] = b.data[j * b.rows + l]
                    }
                } else {
                    for (l in 0 until k) panel[l * PANEL + r] = 0.0
                }
            }
            // An odd last column of a is paired with itself and written once.
            for (i in 0 until m step 2) {
                panelDots(k, a.data, i, if (i + 1 < m) i + 1 else i, panel, alpha, c.data, first * m, m, width)
            }
            first += width
        }
    }

    /**
     * Adds `alpha * (a[:, i0] . panel[:, r])` to `c[i0, j + r]`, and the same for [i1], for `r` in `0 until width`,
     * where [out] is the offset of column `j` in [c] (columns of [m] values) and `a` has [k] rows. Each of the eight
     * sums starts at zero and adds its products in order of `l`, as [dot] does.
     */
    private fun panelDots(
        k: Int,
        a: DoubleArray,
        i0: Int,
        i1: Int,
        panel: DoubleArray,
        alpha: Double,
        c: DoubleArray,
        out: Int,
        m: Int,
        width: Int,
    ) {
        val x0Offset = i0 * k
        val x1Offset = i1 * k
        var s00 = 0.0
        var s01 = 0.0
        var s02 = 0.0
        var s03 = 0.0
        var s10 = 0.0
        var s11 = 0.0
        var s12 = 0.0
        var s13 = 0.0
        for (l in 0 until k) {
            val x0 = a[x0Offset + l]
            val x1 = a[x1Offset + l]
            val p = l * PANEL
            val y0 = panel[p]
            val y1 = panel[p + 1]
            val y2 = panel[p + 2]
            val y3 = panel[p + 3]
            s00 += x0 * y0
            s01 += x0 * y1
            s02 += x0 * y2
            s03 += x0 * y3
            s10 += x1 * y0
            s11 += x1 * y1
            s12 += x1 * y2
            s13 += x1 * y3
        }
        val pair = i1 != i0
        c[out + i0] += alpha * s00
        if (pair) c[out + i1] += alpha * s10
        if (width > 1) {
            c[out + m + i0] += alpha * s01
            if (pair) c[out + m + i1] += alpha * s11
        }
        if (width > 2) {
            c[out + 2 * m + i0] += alpha * s02
            if (pair) c[out + 2 * m + i1] += alpha * s12
        }
        if (width > 3) {
            c[out + 3 * m + i0] += alpha * s03
            if (pair) c[out + 3 * m + i1] += alpha * s13
        }
    }

    override suspend fun syrk(transpose: Boolean, alpha: Double, a: DenseMatrix, beta: Double, c: DenseMatrix) {
        val n = if (transpose) a.columns else a.rows
        val k = if (transpose) a.rows else a.columns
        require(c.rows == n && c.columns == n) { "c is ${c.rows} x ${c.columns}, expected $n x $n" }
        if (n == 0) return
        // Column j of the lower triangle holds n - j values, the same shape as row j of the kinship triangle.
        runBands(pairBands(n, workers())) { columns ->
            for (j in columns) {
                val out = j * n
                scale(c.data, out + j, n - j, beta)
                if (transpose) {
                    for (i in j until n) c.data[out + i] += alpha * dot(k, a.data, i * a.rows, a.data, j * a.rows)
                } else {
                    for (l in 0 until k) axpy(n - j, alpha * a.data[l * n + j], a.data, l * n + j, c.data, out + j)
                }
            }
        }
    }

    private fun scale(array: DoubleArray, offset: Int, length: Int, factor: Double) {
        if (factor == 1.0) return
        if (factor == 0.0) {
            array.fill(0.0, offset, offset + length)
        } else {
            for (i in offset until offset + length) array[i] *= factor
        }
    }

    private suspend fun runBands(bands: List<IntRange>, body: (IntRange) -> Unit) {
        if (bands.size <= 1) {
            for (band in bands) body(band)
            return
        }
        coroutineScope { bands.map { band -> async { body(band) } }.awaitAll() }
    }
}

/** Columns of `op(b)` that [PureKotlinDenseKernels.gemm] with `transposeA` carries through one pass over `a`. */
private const val PANEL: Int = 4

/** Splits `0 until count` into at most [workers] contiguous bands of nearly equal size, in order. */
internal fun evenBands(count: Int, workers: Int): List<IntRange> {
    if (count <= 0) return emptyList()
    val bands = workers.coerceIn(1, count)
    return List(bands) { index ->
        (index.toLong() * count / bands).toInt() until
            ((index + 1).toLong() * count / bands).toInt()
    }
}
