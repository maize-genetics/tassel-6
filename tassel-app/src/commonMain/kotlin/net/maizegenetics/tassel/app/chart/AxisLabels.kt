package net.maizegenetics.tassel.app.chart

import kotlin.math.abs
import kotlin.math.ceil
import kotlin.math.floor
import kotlin.math.log10
import kotlin.math.max
import kotlin.math.pow
import kotlin.math.roundToLong

/**
 * Axis ticks from 0 up to the first tick at or past [high], spaced 1, 2, or 5 times a power of ten so that there are
 * at most [maxTicks] intervals. A [high] of 0 or less gives `[0, 1]`.
 */
fun ticks(high: Double, maxTicks: Int = DEFAULT_TICKS): DoubleArray {
    require(maxTicks > 0) { "maxTicks $maxTicks" }
    if (!(high > 0.0) || high.isInfinite()) return doubleArrayOf(0.0, 1.0)
    val step = tickStep(high, maxTicks)
    val count = ceil(high / step - TICK_EPSILON).toInt().coerceAtLeast(1)
    return DoubleArray(count + 1) { it * step }
}

/** The spacing [ticks] uses. */
fun tickStep(high: Double, maxTicks: Int = DEFAULT_TICKS): Double {
    val rough = high / maxTicks
    val power = 10.0.pow(floor(log10(rough)))
    for (multiple in STEP_MULTIPLES) {
        val step = multiple * power
        if (step >= rough * (1 - TICK_EPSILON)) return step
    }
    return 10.0 * power
}

/** Digits after the point a tick label needs to tell ticks [step] apart. */
fun tickDigits(step: Double): Int = max(0, -floor(log10(step) + TICK_EPSILON).toInt())

private val STEP_MULTIPLES = doubleArrayOf(1.0, 2.0, 5.0)
private const val TICK_EPSILON = 1e-9

/** How many intervals an axis has at most. */
const val DEFAULT_TICKS: Int = 6

/**
 * [value] rounded half away from zero to [digits] places, with no exponent and no grouping: `decimals(5.4321, 3)` is
 * `5.432`. `tassel-core`'s formatters spell numbers the way TASSEL 5 writes files, which a label is not.
 */
fun decimals(value: Double, digits: Int): String {
    require(digits in 0..MAX_DIGITS) { "digits $digits" }
    if (value.isNaN()) return "NaN"
    if (value.isInfinite()) return if (value > 0) "Infinity" else "-Infinity"
    val scale = 10.0.pow(digits)
    val scaled = (abs(value) * scale).roundToLong()
    val sign = if (value < 0 && scaled != 0L) "-" else ""
    if (digits == 0) return "$sign$scaled"
    val unit = scale.toLong()
    return "$sign${scaled / unit}.${(scaled % unit).toString().padStart(digits, '0')}"
}

private const val MAX_DIGITS = 9

/** [value] with a comma between each group of three digits, as a position label: `1,234,567`. */
fun grouped(value: Long): String {
    val digits = abs(value).toString()
    val out = StringBuilder()
    for (index in digits.indices) {
        if (index > 0 && (digits.length - index) % 3 == 0) out.append(',')
        out.append(digits[index])
    }
    return if (value < 0) "-$out" else out.toString()
}

/** A small positive number as `1.6e-5`, [digits] places after the point, for a p-value in a caption. */
fun scientific(value: Double, digits: Int = 1): String {
    if (!(value > 0.0) || value.isInfinite()) return decimals(value, digits)
    var exponent = floor(log10(value)).toInt()
    var mantissa = value / 10.0.pow(exponent)
    // Rounding can carry the mantissa to 10, as 9.96e-5 does at one place.
    if (decimals(mantissa, digits).startsWith("10")) {
        exponent++
        mantissa = value / 10.0.pow(exponent)
    }
    return "${decimals(mantissa, digits)}e$exponent"
}
