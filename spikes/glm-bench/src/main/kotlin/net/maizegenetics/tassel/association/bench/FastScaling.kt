package net.maizegenetics.tassel.association.bench

import kotlinx.coroutines.Dispatchers
import kotlinx.coroutines.runBlocking
import kotlinx.coroutines.withContext
import net.maizegenetics.tassel.association.AssociationChunk
import net.maizegenetics.tassel.association.AssociationSink
import net.maizegenetics.tassel.association.AssociationSpec
import net.maizegenetics.tassel.association.FastAssociationData
import net.maizegenetics.tassel.association.FastAssociationOptions
import net.maizegenetics.tassel.association.FastKernel
import net.maizegenetics.tassel.association.FastScanProfile
import net.maizegenetics.tassel.association.GLM_RANK_TOLERANCE
import net.maizegenetics.tassel.association.MarkerEncoding
import net.maizegenetics.tassel.association.bands
import net.maizegenetics.tassel.association.fastAssociation
import net.maizegenetics.tassel.association.fastRunLength
import net.maizegenetics.tassel.association.runBands
import net.maizegenetics.tassel.dataset.DataSet
import net.maizegenetics.tassel.genotype.AlleleStats
import net.maizegenetics.tassel.genotype.Genotype
import net.maizegenetics.tassel.genotype.GenotypeTable
import net.maizegenetics.tassel.genotype.InMemoryGenotypeTable
import net.maizegenetics.tassel.genotype.SiteBlock
import net.maizegenetics.tassel.math.HouseholderQr
import net.maizegenetics.tassel.phenotype.NumericAttribute
import net.maizegenetics.tassel.position.PositionList
import net.maizegenetics.tassel.stats.FDistribution
import net.maizegenetics.tassel.stats.model.DesignMatrix
import java.io.File
import kotlin.coroutines.EmptyCoroutineContext
import kotlin.math.sqrt

private val SCALING_COLUMNS = listOf(
    "suite", "dataset", "kernel", "tile", "placement", "workers", "traits", "markers", "max_p", "encoding",
    "chunk_records", "run_markers", "profiled", "run", "wall_s", "cpu_s", "gc_s", "gc_count", "alloc_bytes", "records",
)

/**
 * The FastAssociation scan and controlled variants of its additive kernel (tassel-6#282), on one panel read once:
 *
 * `fast-scaling --data DIR --out FILE [--suite NAME] [--kernel shipped] [--tile 1] [--workers 1] [--traits 2000]
 * [--markers N] [--max-p 1e-5] [--encoding additive] [--chunk-records 65536] [--warmup 1] [--iterations 3]
 * [--scan-profile FILE] [--placement LABEL]`
 *
 * `shipped` is `fastAssociation` itself, with the kernel it chooses (tassel-6#287), into a sink that counts records and
 * drops them.
 * `reference` and `tiled` are `fastAssociation` with that [FastKernel] (tassel-6#284). The others are this file's copy
 * of its additive scan as tassel-6#282 found it, with the site blocks, runs, bands, and barriers it had until
 * tassel-6#285, and one thing changed. They count the pairs that reach the threshold and make no records:
 *
 * | kernel | what differs from the shipped loop | what it holds fixed |
 * |---|---|---|
 * | `scalar` | nothing: calibrates the copy | everything |
 * | `cached` | every trait reads one of [CACHED_COLUMNS] residual columns, which stay in L2 | arithmetic, schedule |
 * | `none` | no inner products | marker preparation, schedule |
 * | `unroll` | four partial sums per inner product, so additions do not wait for each other | memory read, schedule |
 *
 * `--tile B` (with `scalar` or `unroll`) tests B markers of a band against each trait before the next trait, so a
 * residual column is read from memory once per B markers instead of once per marker. `scalar` adds in the shipped order at
 * any tile, so its pair count must equal the shipped record count. These are measurements, not candidate kernels.
 *
 * Prints `begin LABEL` and `end LABEL` around each run, which `scripts/bench/perf-counters.py` reads counters at.
 */
fun fastScalingMain(args: Map<String, String>) {
    val dir = File(args.getValue("data"))
    val loaded = readInputs(dir)
    val genotypes = args["markers"]?.toInt()?.let { firstSites(loaded.genotypes, it) } ?: loaded.genotypes
    val traits = traitNames(loaded.phenotype, args["traits"]?.toInt() ?: 2000)
    val spec = AssociationSpec(traits = traits, covariates = covariateNames(loaded.phenotype, 3))
    val input = runBlocking { FastAssociationData.of(DataSet.of(genotypes, loaded.phenotype), spec) }
    val options = FastAssociationOptions(
        maxP = args["max-p"]?.toDouble() ?: 1e-5,
        encoding = MarkerEncoding.valueOf(args["encoding"] ?: "additive"),
        chunkRecords = args["chunk-records"]?.toInt() ?: FastAssociationOptions.DEFAULT_CHUNK_RECORDS,
    )
    val kernel = args["kernel"] ?: "shipped"
    val tile = args["tile"]?.toInt() ?: 1
    val workers = args["workers"]?.toInt() ?: 1
    val profile = args["scan-profile"]?.let { FastScanProfile() }
    // The program's own kernels by name, `shipped` leaving the choice to it. Any other is one of this file's variants.
    val named = FastKernel.entries.find { it.name.lowercase() == kernel }
    val own = named != null || kernel == "shipped"
    require(own || (profile == null && options.encoding == MarkerEncoding.additive)) {
        "only the program's own kernels have a scan profile or the dominance model"
    }
    val schedule = if (own) ::fastRunLength else ::variantRunLength
    val runMarkers = schedule(options, traits.size, workers)
    val out = TsvOut(File(args.getValue("out")), SCALING_COLUMNS)
    val warmup = args["warmup"]?.toInt() ?: 1
    repeat(warmup + (args["iterations"]?.toInt() ?: 3)) { iteration ->
        val label = if (iteration < warmup) "warmup" else "${iteration - warmup + 1}"
        val counted = CountingRecords()
        System.gc()
        println("begin $label")
        val start = Metrics.begin()
        runBlocking(Dispatchers.Default) {
            if (own) {
                withContext(profile ?: EmptyCoroutineContext) {
                    fastAssociation(input, options, counted, workers = workers, kernel = named)
                }
            } else {
                counted.records = VariantScan(input, options, kernel, tile).run(workers)
            }
        }
        val cost = Metrics.end(start)
        println("end $label")
        out.row(
            mapOf(
                "suite" to args["suite"], "dataset" to dir.name, "kernel" to kernel, "tile" to tile,
                "placement" to (args["placement"] ?: "default"), "workers" to workers, "traits" to traits.size,
                "markers" to genotypes.numberOfSites, "max_p" to options.maxP, "encoding" to options.encoding.name,
                "chunk_records" to options.chunkRecords, "run_markers" to runMarkers,
                "profiled" to (profile != null), "run" to label, "wall_s" to cost.wallSeconds,
                "cpu_s" to cost.cpuSeconds, "gc_s" to cost.gcSeconds, "gc_count" to cost.gcCount,
                "alloc_bytes" to cost.allocatedBytes, "records" to counted.records,
            ),
        )
        System.err.println("  $kernel x$tile @$workers, ${traits.size} traits, $label: %.3f s".format(cost.wallSeconds))
        if (profile != null) writeProfile(File(args.getValue("scan-profile")), args, traits.size, label, profile)
    }
}

/** One line per measure of [profile], keyed by what the report script groups by. */
private fun writeProfile(file: File, args: Map<String, String>, traits: Int, label: String, profile: FastScanProfile) {
    val columns =
        listOf("suite", "dataset", "max_p", "encoding", "traits", "workers", "run", "scope", "measure", "value")
    val out = TsvOut(file, columns)
    val key = mapOf(
        "suite" to args["suite"],
        "dataset" to File(args.getValue("data")).name,
        "max_p" to (args["max-p"] ?: "1e-5"),
        "encoding" to (args["encoding"] ?: "additive"),
        "traits" to traits,
        "workers" to profile.workers.size,
        "run" to label,
    )
    profile.forEachMeasure { scope, measure, value ->
        out.row(key + mapOf("scope" to scope, "measure" to measure, "value" to value))
    }
}

private class CountingRecords : AssociationSink {
    var records = 0L

    override suspend fun accept(chunk: AssociationChunk) {
        records += chunk.records.size
    }
}

/** The first [count] sites of [table], copied. */
private fun firstSites(table: GenotypeTable, count: Int): GenotypeTable {
    val taxa = table.numberOfTaxa
    val genotypes = ByteArray(count * taxa)
    for (site in 0 until count) table.siteGenotypes(site).copyInto(genotypes, site * taxa)
    return InMemoryGenotypeTable.wrap(table.taxa, PositionList(List(count) { table.positions[it] }), genotypes)
}

/** The variants' markers per run: the program's own schedule until tassel-6#285, one marker a worker with many traits. */
private fun variantRunLength(options: FastAssociationOptions, traits: Int, workers: Int): Int =
    maxOf(options.chunkRecords / traits, workers).coerceAtMost(options.blockSize)

/** Residual columns the `cached` kernel reads: 256 KB at 1,000 taxa, within one core's share of L2 here (1 MB). */
private const val CACHED_COLUMNS = 32

private const val INVARIANT = 1e-10

/** The additive scan of `FastAssociation.kt`, copied so that one thing at a time can change. See [fastScalingMain]. */
private class VariantScan(
    input: FastAssociationData,
    private val options: FastAssociationOptions,
    private val kernel: String,
    private val tile: Int,
) {
    private val data = input.data
    private val n = input.observations.size
    private val genotyped = data.genotypeTaxonIndices()
    private val blockTaxon: IntArray
    private val qr: HouseholderQr
    private val rank: Int
    private val length: Int
    private val traits = input.traits.size
    private val residuals: DoubleArray
    private val minR2: Double

    init {
        require(kernel in setOf("scalar", "cached", "none", "unroll")) { "unknown kernel '$kernel'" }
        val position = IntArray(data.genotypes.numberOfTaxa) { -1 }
        genotyped.forEachIndexed { index, row -> position[row] = index }
        blockTaxon =
            IntArray(n) { i -> data.genotypeRow(input.observations[i]).let { if (it < 0) -1 else position[it] } }
        val design = DesignMatrix.build(input.baseSpec(), data.phenotype, input.observations, GLM_RANK_TOLERANCE)
        qr = checkNotNull(design.decomposition.qr)
        rank = design.decomposition.rank
        length = n - rank
        val f = FDistribution(1.0, (length - 1).toDouble()).inverseSf(options.maxP)
        minR2 = if (f.isInfinite()) 1.0 else f / (length - 1 + f)
        residuals = DoubleArray(length * traits)
        val y = DoubleArray(n)
        for ((t, name) in input.traits.withIndex()) {
            val values = data.phenotype.attribute(name) as NumericAttribute
            for (i in 0 until n) y[i] = values.value(input.observations[i])
            val mean = y.sum() / n
            for (i in 0 until n) y[i] -= mean
            qr.applyQt(y)
            val norm = norm(y)
            check(norm >= INVARIANT) { "trait $name is constant" }
            for (i in 0 until length) residuals[t * length + i] = y[rank + i] / norm
        }
    }

    private fun norm(v: DoubleArray): Double {
        var sum = 0.0
        for (i in rank until n) sum += v[i] * v[i]
        return sqrt(sum)
    }

    suspend fun run(workers: Int): Long {
        val states = Array(workers) { Worker() }
        val run = variantRunLength(options, traits, workers)
        for (block in data.genotypes.siteBlocks(options.blockSize, genotyped)) {
            val first = block.sites.first
            val count = block.sites.last - first + 1
            for (start in 0 until count step run) {
                val length = minOf(run, count - start)
                runBands(bands(length, workers)) { w, band -> states[w].scan(block, first + start, band) }
            }
        }
        return states.sumOf { it.pairs }
    }

    private inner class Worker {
        private val site = ByteArray(genotyped.size)
        private val x = DoubleArray(n)
        private val rows = DoubleArray(tile * length)
        private val scales = DoubleArray(tile)
        var pairs = 0L
            private set

        fun scan(block: SiteBlock, first: Int, band: IntRange) {
            var held = 0
            for (i in band) {
                if (prepare(block, first + i, held)) held++
                if (held == tile || (i == band.last && held > 0)) {
                    test(held)
                    held = 0
                }
            }
        }

        /** Codes and rotates [marker] into row [row], as `scanAdditive` does; false when nothing is left to test. */
        private fun prepare(block: SiteBlock, marker: Int, row: Int): Boolean {
            block.copySiteGenotypes(marker, site)
            val stats = AlleleStats.of(site)
            val major = stats.majorAllele
            val frequency = stats.majorAlleleFrequency
            for (i in 0 until n) {
                val genotype = blockTaxon[i].let { if (it < 0) Genotype.UNKNOWN else site[it] }
                var value = 0.0
                if (genotype != Genotype.UNKNOWN) {
                    value = -frequency
                    if (Genotype.firstAllele(genotype) == major) value += 0.5
                    if (Genotype.secondAllele(genotype) == major) value += 0.5
                }
                x[i] = value
            }
            qr.applyQt(x)
            val norm = norm(x)
            if (norm < INVARIANT) return false
            x.copyInto(rows, row * length, rank, n)
            scales[row] = 1.0 / norm
            return true
        }

        private fun test(held: Int) {
            if (kernel == "none") return
            val cached = kernel == "cached"
            val unrolled = kernel == "unroll"
            for (t in 0 until traits) {
                val offset = (if (cached) t % CACHED_COLUMNS else t) * length
                for (m in 0 until held) {
                    val sum = if (unrolled) unrolledDot(m * length, offset) else dot(m * length, offset)
                    val r = sum * scales[m]
                    if (r * r >= minR2) pairs++
                }
            }
        }

        private fun dot(row: Int, column: Int): Double {
            var sum = 0.0
            for (i in 0 until length) sum += rows[row + i] * residuals[column + i]
            return sum
        }

        private fun unrolledDot(row: Int, column: Int): Double {
            var s0 = 0.0
            var s1 = 0.0
            var s2 = 0.0
            var s3 = 0.0
            var i = 0
            while (i < length - 3) {
                s0 += rows[row + i] * residuals[column + i]
                s1 += rows[row + i + 1] * residuals[column + i + 1]
                s2 += rows[row + i + 2] * residuals[column + i + 2]
                s3 += rows[row + i + 3] * residuals[column + i + 3]
                i += 4
            }
            while (i < length) {
                s0 += rows[row + i] * residuals[column + i]
                i++
            }
            return s0 + s1 + s2 + s3
        }
    }
}
