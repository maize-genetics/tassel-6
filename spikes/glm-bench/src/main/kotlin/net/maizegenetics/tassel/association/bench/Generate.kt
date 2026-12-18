package net.maizegenetics.tassel.association.bench

import java.io.BufferedOutputStream
import java.io.File
import java.util.concurrent.Executors
import java.util.concurrent.Future
import kotlin.math.ln
import kotlin.math.max
import kotlin.math.pow
import kotlin.math.roundToInt
import kotlin.math.sqrt
import kotlin.random.Random

/**
 * Deterministic synthetic GLM inputs: a one-letter HapMap and a TASSEL `<Phenotype>` file both TASSEL 5 and TASSEL 6
 * read, plus `dataset.tsv` with the settings and the causal markers.
 *
 * Genotypes. Three subpopulations drift from an ancestral frequency `p ~ U(0.05, 0.5)` by Balding-Nichols with
 * `F = 0.1`; each taxon is admixed with proportions `q ~ Dirichlet(0.5, 0.5, 0.5)`, and its allele frequency at a site
 * is `sum(q_k p_k)`. A taxon is inbred (one allele, both copies) with probability 0.9, otherwise its two alleles are
 * independent, so about 1 call in 20 to 40 is heterozygous, as in a maize inbred panel.
 *
 * Missing calls, after the phenotype is computed from the true genotypes: `random` drops each call with probability
 * `genoMissing`; `structured` gives every marker one of `patterns` fixed sets of `round(genoMissing * taxa)` taxa, so
 * whole runs of markers share a missingness pattern (a failed plate or a low-coverage batch).
 *
 * Covariates: `Q1` and `Q2` (two admixture proportions; the third is their complement), then `E3`, `E4`, ...: standard
 * normal, or with `collinearity` rho, `rho * z(Q1) + sqrt(1 - rho^2) * N(0, 1)` so every extra covariate is correlated
 * with `Q1` at about rho.
 *
 * Traits: `y = 50 + 3 Q1 - 2 Q2 + sum(gamma_k E_k) + sum(a_j d_j) + e`, with `gamma ~ N(0, 0.3^2)`, `qtl` causal
 * markers per trait at random, `a_j` of random sign and size `U(0.2, 0.6)` per copy of the site's second allele
 * `d_j`, and `e ~ N(0, 1)`. Phenotype missingness drops values at random, the same taxa for every trait (`shared`) or
 * independently per trait (`distinct`).
 *
 * Every phenotype value is a float written with the digits of its exact double, so TASSEL 5 and TASSEL 6 (which store
 * `float`) and R (which reads `double`) hold the same number.
 *
 * Each marker has its own generator seeded from (seed, marker), so markers are written in parallel and the output does
 * not depend on the number of threads.
 */
class DatasetSpec(
    val taxa: Int,
    val markers: Int,
    val seed: Long = 2026,
    val traits: Int = 3,
    val covariates: Int = 3,
    val genoMissing: Double = 0.02,
    val missingMode: String = "random",
    val patterns: Int = 32,
    val phenoMissing: Double = 0.0,
    val phenoSets: String = "shared",
    val collinearity: Double = 0.0,
    val qtl: Int = 10,
    val chromosomes: Int = 10,
    /** Trait intercept (50 by default); a large value with a small [noise] stresses cancellation. */
    val mean: Double = 50.0,
    /** Residual standard deviation. */
    val noise: Double = 1.0,
    /** Multiplies every QTL effect: large values with a small [noise] give p-values below 1e-300. */
    val effectScale: Double = 1.0,
    /** Replace the first 40 markers by 10 monomorphic, 10 singleton, 10 doubleton, and 10 single-heterozygote sites. */
    val special: Boolean = false,
    /** Append `E90 = E3` and `E91 = 2 * E3` (exactly aliased covariates) after the others; needs covariates >= 3. */
    val duplicates: Boolean = false,
) {
    init {
        require(missingMode == "random" || missingMode == "structured") { "missingMode: random or structured" }
        require(phenoSets == "shared" || phenoSets == "distinct") { "phenoSets: shared or distinct" }
        require(genoMissing in 0.0..0.9 && phenoMissing in 0.0..0.9)
        require(collinearity in 0.0..1.0)
    }

    fun describe(): List<Pair<String, String>> = listOf(
        "taxa" to "$taxa",
        "markers" to "$markers",
        "seed" to "$seed",
        "traits" to "$traits",
        "covariates" to "$covariates",
        "genoMissing" to "$genoMissing",
        "missingMode" to missingMode,
        "patterns" to "$patterns",
        "phenoMissing" to "$phenoMissing",
        "phenoSets" to phenoSets,
        "collinearity" to "$collinearity",
        "qtl" to "$qtl",
        "mean" to "$mean",
        "noise" to "$noise",
        "effectScale" to "$effectScale",
        "special" to "$special",
        "duplicates" to "$duplicates",
    )

    companion object {
        fun parse(args: Map<String, String>): DatasetSpec = DatasetSpec(
            taxa = args.getValue("taxa").toInt(),
            markers = args.getValue("markers").toInt(),
            seed = args["seed"]?.toLong() ?: 2026,
            traits = args["traits"]?.toInt() ?: 3,
            covariates = args["covariates"]?.toInt() ?: 3,
            genoMissing = args["geno-missing"]?.toDouble() ?: 0.02,
            missingMode = args["missing-mode"] ?: "random",
            patterns = args["patterns"]?.toInt() ?: 32,
            phenoMissing = args["pheno-missing"]?.toDouble() ?: 0.0,
            phenoSets = args["pheno-sets"] ?: "shared",
            collinearity = args["collinearity"]?.toDouble() ?: 0.0,
            qtl = args["qtl"]?.toInt() ?: 10,
            mean = args["mean"]?.toDouble() ?: 50.0,
            noise = args["noise"]?.toDouble() ?: 1.0,
            effectScale = args["effect-scale"]?.toDouble() ?: 1.0,
            special = args["special"] == "true",
            duplicates = args["duplicates"] == "true",
        )
    }
}

private val ALLELE_PAIRS = arrayOf("AC", "AG", "AT", "CG", "CT", "GT")
private val HET_CODE = mapOf("AC" to 'M', "AG" to 'R', "AT" to 'W', "CG" to 'S', "CT" to 'Y', "GT" to 'K')

/** SplitMix64 finalizer: decorrelates the per-marker seeds. */
private fun mix(z0: Long): Long {
    var z = z0 + -0x61c8864680b583ebL
    z = (z xor (z ushr 30)) * -0x40a7b892e31b1a47L
    z = (z xor (z ushr 27)) * -0x6b2fb644ecceee15L
    return z xor (z ushr 31)
}

private fun Random.gaussian(): Double {
    // Box-Muller, one value per call; deterministic and platform independent.
    val u1 = 1.0 - nextDouble()
    val u2 = nextDouble()
    return sqrt(-2.0 * ln(u1)) * kotlin.math.cos(2.0 * Math.PI * u2)
}

/** Marsaglia-Tsang gamma with shape [a] (any a > 0) and scale 1. */
private fun Random.gamma(a: Double): Double {
    if (a < 1.0) return gamma(a + 1.0) * nextDouble().pow(1.0 / a)
    val d = a - 1.0 / 3.0
    val c = 1.0 / sqrt(9.0 * d)
    while (true) {
        var x: Double
        var v: Double
        do {
            x = gaussian()
            v = 1.0 + c * x
        } while (v <= 0.0)
        v = v * v * v
        val u = nextDouble()
        if (u < 1.0 - 0.0331 * x * x * x * x) return d * v
        if (ln(u) < 0.5 * x * x + d * (1.0 - v + ln(v))) return d * v
    }
}

private fun Random.beta(a: Double, b: Double): Double {
    val x = gamma(a)
    val y = gamma(b)
    return x / (x + y)
}

/** The exact value of [x] as a float, written so a float parser and a double parser both recover that value. */
fun floatExact(x: Double): String = if (x.isNaN()) "NaN" else x.toFloat().toDouble().toString()

class Generated(val spec: DatasetSpec, val dir: File) {
    val genotypes: File get() = File(dir, "geno.hmp.txt")
    val phenotypes: File get() = File(dir, "pheno.txt")
}

/** Population-level draws shared by every marker. */
private class Population(spec: DatasetSpec) {
    val q: Array<DoubleArray>
    val covariates: List<Pair<String, DoubleArray>>
    val patterns: Array<IntArray>

    init {
        val random = Random(mix(spec.seed))
        q = Array(spec.taxa) {
            val g = DoubleArray(3) { random.gamma(0.5) }
            val s = g.sum()
            DoubleArray(3) { k -> g[k] / s }
        }
        val q1 = DoubleArray(spec.taxa) { q[it][0] }
        val mean = q1.average()
        val sd = sqrt(q1.sumOf { (it - mean) * (it - mean) } / (q1.size - 1))
        val z1 = DoubleArray(spec.taxa) { (q1[it] - mean) / sd }
        val list = ArrayList<Pair<String, DoubleArray>>()
        if (spec.covariates >= 1) list += "Q1" to q1
        if (spec.covariates >= 2) list += "Q2" to DoubleArray(spec.taxa) { q[it][1] }
        val rho = spec.collinearity
        for (k in 3..spec.covariates) {
            list += "E$k" to DoubleArray(spec.taxa) { rho * z1[it] + sqrt(1 - rho * rho) * random.gaussian() }
        }
        val rounded = list.map { (name, values) ->
            name to DoubleArray(values.size) { values[it].toFloat().toDouble() }
        }
        covariates = if (spec.duplicates && rounded.size >= 3) {
            val e3 = rounded[2].second
            rounded + listOf("E90" to e3.copyOf(), "E91" to DoubleArray(e3.size) { 2 * e3[it] })
        } else {
            rounded
        }
        val missingPerPattern = (spec.genoMissing * spec.taxa).roundToInt()
        patterns = Array(if (spec.missingMode == "structured") spec.patterns else 0) {
            val order = (0 until spec.taxa).shuffled(random)
            order.take(missingPerPattern).sorted().toIntArray()
        }
    }
}

/** One marker: its allele pair and, per taxon, copies of the second allele (0, 1, 2) before masking, or -1 if missing after. */
private class Marker(val alleles: String, val copies: ByteArray, val observed: ByteArray)

private fun marker(spec: DatasetSpec, population: Population, index: Int): Marker {
    val random = Random(mix(spec.seed * 1_000_003L + index + 1))
    val alleles = ALLELE_PAIRS[random.nextInt(ALLELE_PAIRS.size)]
    val p = 0.05 + 0.45 * random.nextDouble()
    val f = 0.1
    val shape = (1 - f) / f
    val sub = DoubleArray(3) { random.beta(max(p * shape, 1e-3), max((1 - p) * shape, 1e-3)) }
    val copies = ByteArray(spec.taxa)
    for (t in 0 until spec.taxa) {
        val qt = population.q[t]
        val freq = qt[0] * sub[0] + qt[1] * sub[1] + qt[2] * sub[2]
        copies[t] = if (random.nextDouble() < 0.9) {
            if (random.nextDouble() < freq) 2 else 0
        } else {
            ((if (random.nextDouble() < freq) 1 else 0) + (if (random.nextDouble() < freq) 1 else 0)).toByte()
        }
    }
    if (spec.special && index < 40) {
        // 0-9 monomorphic, 10-19 one minor homozygote, 20-29 two, 30-39 one heterozygote and nothing else minor.
        copies.fill(0)
        when (index / 10) {
            1 -> copies[random.nextInt(spec.taxa)] = 2
            2 -> {
                val first = random.nextInt(spec.taxa)
                copies[first] = 2
                copies[(first + 1 + random.nextInt(spec.taxa - 1)) % spec.taxa] = 2
            }
            3 -> copies[random.nextInt(spec.taxa)] = 1
        }
    }
    val observed = copies.copyOf()
    if (spec.genoMissing > 0) {
        if (spec.missingMode == "random") {
            for (t in 0 until spec.taxa) if (random.nextDouble() < spec.genoMissing) observed[t] = -1
        } else {
            for (t in population.patterns[random.nextInt(population.patterns.size)]) observed[t] = -1
        }
    }
    return Marker(alleles, copies, observed)
}

private fun hapmapLine(spec: DatasetSpec, index: Int, m: Marker, out: ByteArray): Int {
    val perChromosome = (spec.markers + spec.chromosomes - 1) / spec.chromosomes
    val chromosome = 1 + index / perChromosome
    val position = 100 * (index % perChromosome) + 1
    val head = "S$index\t${m.alleles[0]}/${m.alleles[1]}\t$chromosome\t$position\t+\tNA\tNA\tNA\tNA\tNA\tNA"
    var at = 0
    for (c in head) out[at++] = c.code.toByte()
    val a = m.alleles[0].code.toByte()
    val b = m.alleles[1].code.toByte()
    val het = HET_CODE.getValue(m.alleles).code.toByte()
    for (t in 0 until spec.taxa) {
        out[at++] = '\t'.code.toByte()
        out[at++] = when (m.observed[t].toInt()) {
            -1 -> 'N'.code.toByte()
            0 -> a
            1 -> het
            else -> b
        }
    }
    out[at++] = '\n'.code.toByte()
    return at
}

fun generate(spec: DatasetSpec, dir: File, threads: Int = Runtime.getRuntime().availableProcessors()): Generated {
    dir.mkdirs()
    val population = Population(spec)
    val traitRandom = Random(mix(spec.seed + 17))
    val taxa = (0 until spec.taxa).map { "T%05d".format(it) }

    // Causal markers and their effects, then the phenotypes from the true genotypes.
    val causal = Array(spec.traits) {
        (0 until spec.markers).shuffled(traitRandom).take(minOf(spec.qtl, spec.markers)).sorted()
    }
    val effects = Array(spec.traits) { t ->
        DoubleArray(causal[t].size) {
            (if (traitRandom.nextBoolean()) 1 else -1) *
                (0.2 + 0.4 * traitRandom.nextDouble())
        }
    }
    val gammas = Array(spec.traits) { DoubleArray(spec.covariates) { 0.3 * traitRandom.gaussian() } }
    val values = Array(spec.traits) { t ->
        DoubleArray(spec.taxa) { i ->
            var y = spec.mean + spec.noise * (3 * population.q[i][0] - 2 * population.q[i][1])
            population.covariates.forEachIndexed { k, (name, c) ->
                if (name.startsWith("E") && k < gammas[t].size) y += spec.noise * gammas[t][k] * c[i]
            }
            y + spec.noise * traitRandom.gaussian()
        }
    }
    for (t in 0 until spec.traits) {
        causal[t].forEachIndexed { k, index ->
            val m = marker(spec, population, index)
            for (i in 0 until spec.taxa) values[t][i] += spec.effectScale * effects[t][k] * m.copies[i]
        }
    }
    val sharedMissing = BooleanArray(spec.taxa) { traitRandom.nextDouble() < spec.phenoMissing }
    for (t in 0 until spec.traits) {
        for (i in 0 until spec.taxa) {
            val missing = if (spec.phenoSets ==
                "shared"
            ) {
                sharedMissing[i]
            } else {
                traitRandom.nextDouble() < spec.phenoMissing
            }
            values[t][i] = if (missing) Double.NaN else values[t][i].toFloat().toDouble()
        }
    }

    File(dir, "pheno.txt").bufferedWriter().use { w ->
        w.write("<Phenotype>\n")
        w.write(
            (
                listOf("taxa") + List(spec.traits) {
                    "data"
                } + population.covariates.map { "covariate" }
                ).joinToString("\t"),
        )
        w.write("\n")
        w.write(
            (
                listOf("Taxon") + List(spec.traits) {
                    "y${it + 1}"
                } + population.covariates.map { it.first }
                ).joinToString("\t"),
        )
        w.write("\n")
        for (i in 0 until spec.taxa) {
            val cells = ArrayList<String>()
            cells += taxa[i]
            for (t in 0 until spec.traits) cells += floatExact(values[t][i])
            for ((_, c) in population.covariates) cells += floatExact(c[i])
            w.write(cells.joinToString("\t"))
            w.write("\n")
        }
    }

    val header = "rs#\talleles\tchrom\tpos\tstrand\tassembly#\tcenter\tprotLSID\tassayLSID\tpanel\tQCcode\t" +
        taxa.joinToString("\t") + "\n"
    val chunk = 2048
    val lineBytes = 96 + 2 * spec.taxa
    val pool = Executors.newFixedThreadPool(threads)
    try {
        BufferedOutputStream(File(dir, "geno.hmp.txt").outputStream(), 1 shl 22).use { out ->
            out.write(header.toByteArray())
            val pending = ArrayDeque<Future<Pair<ByteArray, Int>>>()
            var next = 0
            fun submit() {
                val start = next
                val end = minOf(spec.markers, start + chunk)
                next = end
                pending.addLast(
                    pool.submit<Pair<ByteArray, Int>> {
                        val buffer = ByteArray(lineBytes * (end - start))
                        var used = 0
                        val line = ByteArray(lineBytes)
                        for (j in start until end) {
                            val n = hapmapLine(spec, j, marker(spec, population, j), line)
                            line.copyInto(buffer, used, 0, n)
                            used += n
                        }
                        buffer to used
                    },
                )
            }
            while (next < spec.markers && pending.size < 2 * threads) submit()
            while (pending.isNotEmpty()) {
                val (buffer, used) = pending.removeFirst().get()
                out.write(buffer, 0, used)
                if (next < spec.markers) submit()
            }
        }
    } finally {
        pool.shutdown()
    }

    File(dir, "dataset.tsv").bufferedWriter().use { w ->
        for ((k, v) in spec.describe()) w.write("$k\t$v\n")
        w.write("covariateNames\t${population.covariates.joinToString(",") { it.first }}\n")
        for (t in 0 until spec.traits) {
            w.write(
                "causal.y${t + 1}\t${causal[t].zip(effects[t].toList()).joinToString(",") {
                    "S${it.first}:${"%.4f".format(it.second)}"
                }}\n",
            )
        }
    }
    return Generated(spec, dir)
}

/** `generate --out DIR --taxa N --markers M [--seed S] [--traits T] ...`; see [DatasetSpec.parse]. */
fun generateMain(args: Map<String, String>) {
    val spec = DatasetSpec.parse(args)
    val dir = File(args.getValue("out"))
    val started = System.nanoTime()
    generate(spec, dir)
    System.err.println("generated ${dir.path} in ${"%.1f".format((System.nanoTime() - started) / 1e9)} s")
}
