package net.maizegenetics.tassel.simulate

import kotlin.math.sqrt
import kotlin.random.Random

/**
 * Normal, gamma, and Beta draws from one [Random], made only of IEEE arithmetic, `sqrt` (correctly rounded on every
 * target), and [PortableMath], so a seed gives the same bits everywhere.
 */
internal class RandomDraws(private val random: Random) {
    private var spare = 0.0
    private var hasSpare = false

    /**
     * A standard normal deviate by Marsaglia's polar method. Each accepted pair gives two deviates; the second is kept
     * for the next call.
     */
    fun normal(): Double {
        if (hasSpare) {
            hasSpare = false
            return spare
        }
        while (true) {
            val u = 2.0 * random.nextDouble() - 1.0
            val v = 2.0 * random.nextDouble() - 1.0
            val s = u * u + v * v
            if (s >= 1.0 || s == 0.0) continue
            val factor = sqrt(-2.0 * PortableMath.ln(s) / s)
            spare = v * factor
            hasSpare = true
            return u * factor
        }
    }

    /**
     * A `Gamma(shape, 1)` deviate by Marsaglia and Tsang's method (2000). A shape below 1 is boosted:
     * `Gamma(a) = Gamma(a + 1) * U^(1 / a)`.
     */
    fun gamma(shape: Double): Double {
        require(shape > 0.0 && shape.isFinite()) { "gamma shape must be positive: $shape" }
        if (shape < 1.0) {
            val boost = PortableMath.exp(PortableMath.ln(1.0 - random.nextDouble()) / shape)
            return gamma(shape + 1.0) * boost
        }
        val d = shape - 1.0 / 3.0
        val c = 1.0 / sqrt(9.0 * d)
        while (true) {
            var x: Double
            var v: Double
            do {
                x = normal()
                v = 1.0 + c * x
            } while (v <= 0.0)
            v *= v * v
            val u = random.nextDouble()
            val x2 = x * x
            if (u < 1.0 - 0.0331 * x2 * x2) return d * v
            if (PortableMath.ln(u) < 0.5 * x2 + d * (1.0 - v + PortableMath.ln(v))) return d * v
        }
    }

    /** A `Beta(a, b)` deviate, `X / (X + Y)` for gamma deviates `X` and `Y`, drawn again in the rare case both are 0. */
    fun beta(a: Double, b: Double): Double {
        while (true) {
            val x = gamma(a)
            val y = gamma(b)
            if (x + y > 0.0) return x / (x + y)
        }
    }

    /**
     * A subpopulation's allele frequency under the Balding-Nichols model: `Beta(p (1 - F) / F, (1 - p) (1 - F) / F)`,
     * with mean [p] and variance `F p (1 - p)`. A frequency of exactly 0 or 1 cannot drift and makes no draws.
     */
    fun baldingNichols(p: Double, fst: Double): Double {
        require(fst > 0.0 && fst < 1.0) { "fst must be in (0, 1): $fst" }
        if (p <= 0.0 || p >= 1.0) return p
        val scale = (1.0 - fst) / fst
        return beta(p * scale, (1.0 - p) * scale)
    }
}
