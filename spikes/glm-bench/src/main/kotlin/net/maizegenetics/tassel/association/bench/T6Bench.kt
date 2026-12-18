package net.maizegenetics.tassel.association.bench

import kotlinx.coroutines.Dispatchers
import kotlinx.coroutines.runBlocking
import kotlinx.io.buffered
import kotlinx.io.files.Path
import kotlinx.io.files.SystemFileSystem
import net.maizegenetics.tassel.association.AssociationChunk
import net.maizegenetics.tassel.association.AssociationData
import net.maizegenetics.tassel.association.AssociationSink
import net.maizegenetics.tassel.association.AssociationSpec
import net.maizegenetics.tassel.association.AssociationStatus
import net.maizegenetics.tassel.association.AssociationTestKind
import net.maizegenetics.tassel.association.DroppedRows
import net.maizegenetics.tassel.association.GenotypeMarkerSource
import net.maizegenetics.tassel.association.GlmFastStats
import net.maizegenetics.tassel.association.GlmFastTuning
import net.maizegenetics.tassel.association.GlmKernel
import net.maizegenetics.tassel.association.GlmLayout
import net.maizegenetics.tassel.association.GlmOptions
import net.maizegenetics.tassel.association.MarkerColumns
import net.maizegenetics.tassel.association.MarkerEncoding
import net.maizegenetics.tassel.association.MarkerOptions
import net.maizegenetics.tassel.association.glm
import net.maizegenetics.tassel.association.glmReference
import net.maizegenetics.tassel.association.glmTable
import net.maizegenetics.tassel.association.writeGlmEffects
import net.maizegenetics.tassel.association.writeGlmStatistics
import net.maizegenetics.tassel.dataset.DataSet
import net.maizegenetics.tassel.genotype.GenotypeTable
import net.maizegenetics.tassel.io.HapMap
import net.maizegenetics.tassel.phenotype.PhenotypeFiles
import net.maizegenetics.tassel.phenotype.PhenotypeTable
import java.io.File

/**
 * The TASSEL 6 kernels and the knobs that isolate each optimization of tassel-6#192 (PR #220). Every variant computes
 * the same statistics; they differ in how.
 *
 * | id | kernel | dropped rows | pattern cache | traits |
 * |---|---|---|---|---|
 * | `t6-ref` | `glmReference`: one Householder QR of `[X0 | M]` per trait and marker | n/a | n/a | one at a time |
 * | `t6-fwl` | `glm`: base QR once, marker block residualized (FWL) | a new base QR per marker that drops rows | off | one call per trait |
 * | `t6-fwl-cache` | as `t6-fwl` | base QR per missingness pattern | on | one call per trait |
 * | `t6-fwl-closed` | as `t6-fwl` | closed-form indicators, pattern base fallback | on | one call per trait |
 * | `t6-fast` | `glm` defaults | closed-form indicators, pattern base fallback | on | batched by observation set |
 * | `t6-fast-pattern` | ablation of `t6-fast` | base QR per pattern | on | batched |
 * | `t6-fast-nocache` | ablation of `t6-fast` | closed form, fallback uncached | off | batched |
 *
 * `@N` after an id sets the workers (default 1). `t6-encode` only scans and encodes every marker for every observation
 * set, without fitting: the marker-encoding share of a kernel run.
 */
data class T6Variant(val id: String, val workers: Int) {
    val base: String get() = id
    val reference: Boolean get() = id == "t6-ref"
    val encodeOnly: Boolean get() = id == "t6-encode"
    val perTrait: Boolean get() = id in setOf("t6-ref", "t6-fwl", "t6-fwl-cache", "t6-fwl-closed")

    internal val tuning: GlmFastTuning
        get() = when (id) {
            "t6-fwl" -> GlmFastTuning(droppedRows = DroppedRows.PatternBase, patternCacheDoubles = 0)
            "t6-fwl-cache", "t6-fast-pattern" -> GlmFastTuning(droppedRows = DroppedRows.PatternBase)
            "t6-fast-nocache" -> GlmFastTuning(patternCacheDoubles = 0)
            "t6-fwl-closed", "t6-fast" -> GlmFastTuning()
            else -> GlmFastTuning()
        }

    val label: String get() = if (workers == 1) id else "$id@$workers"

    companion object {
        val KNOWN = setOf(
            "t6-ref", "t6-fwl", "t6-fwl-cache", "t6-fwl-closed", "t6-fast", "t6-fast-pattern", "t6-fast-nocache",
            "t6-encode", "t6-table", "t6-table-ref",
        )

        fun parse(text: String): T6Variant {
            val id = text.substringBefore('@')
            require(id in KNOWN) { "unknown TASSEL 6 variant '$id'; known: $KNOWN" }
            val workers = text.substringAfter('@', "1").toInt()
            return T6Variant(id, workers)
        }
    }
}

/** What a sink saw: omnibus records by status, and everything else. */
internal class Counted : AssociationSink {
    var records = 0L
    var tested = 0L
    var skipped = 0L
    var failed = 0L

    override suspend fun accept(chunk: AssociationChunk) {
        for (record in chunk.records) {
            records++
            if (record.test != AssociationTestKind.Genotype &&
                record.test != AssociationTestKind.Additive &&
                record.test != AssociationTestKind.Dosage
            ) {
                continue
            }
            if (record.test == AssociationTestKind.Additive && record.encoding == MarkerEncoding.genotype) continue
            when (record.status) {
                AssociationStatus.Ok -> tested++
                AssociationStatus.Skipped -> skipped++
                AssociationStatus.Failed -> failed++
            }
        }
    }
}

internal class Loaded(
    val genotypes: GenotypeTable,
    val phenotype: PhenotypeTable,
    val readGenotypeSeconds: Double,
    val readPhenotypeSeconds: Double,
)

/** Reads a dataset directory. [chunked] reads the HapMap with [readHapMapChunked], for panels past the reader's cap. */
internal fun readInputs(dir: File, chunked: Boolean = false): Loaded {
    val (genotypes, gCost) = Metrics.measure {
        val file = File(dir, "geno.hmp.txt")
        if (chunked) {
            readHapMapChunked(file)
        } else {
            runBlocking { HapMap.read(SystemFileSystem.source(Path(file.path)).buffered()) }
        }
    }
    val (phenotype, pCost) = Metrics.measure {
        runBlocking { PhenotypeFiles.read(SystemFileSystem.source(Path(File(dir, "pheno.txt").path)).buffered()).table }
    }
    return Loaded(genotypes, phenotype, gCost.wallSeconds, pCost.wallSeconds)
}

internal fun traitNames(phenotype: PhenotypeTable, count: Int): List<String> {
    val all = phenotype.attributes.map { it.name }.filter { it.matches(Regex("y\\d+")) }
    require(count <= all.size) { "asked for $count traits; the phenotype has ${all.size}" }
    return all.take(count)
}

internal fun covariateNames(phenotype: PhenotypeTable, count: Int): List<String> {
    val all = phenotype.attributes.map { it.name }.filter { it.matches(Regex("(Q|E)\\d+")) }
    require(count <= all.size) { "asked for $count covariates; the phenotype has ${all.size}" }
    return all.take(count)
}

private val KERNEL_COLUMNS = listOf(
    "suite", "dataset", "taxa", "markers", "impl", "variant", "workers", "traits", "covariates", "encoding", "sink",
    "phase", "iteration", "wall_s", "cpu_s", "cpu_util", "gc_s", "gc_count", "alloc_bytes", "heap_peak_bytes",
    "fits_attempted", "fits_ok", "fits_skipped", "fits_per_s", "path_full", "path_indicators", "path_pattern_hit",
    "path_pattern_miss",
)

/**
 * `t6-kernel --data DIR --variants t6-ref,t6-fast@12 [--traits 3] [--covariates 3] [--encoding genotype|additive]
 * [--warmup 1] [--iterations 5] [--sink count] [--reader chunked] --out FILE --suite NAME --dataset NAME`
 *
 * Reads the inputs once (not timed), then times each variant: warm-up runs, then measured runs, one TSV row each.
 * `--reader chunked` reads the HapMap with [readHapMapChunked].
 */
fun t6KernelMain(args: Map<String, String>) {
    val dir = File(args.getValue("data"))
    val loaded = readInputs(dir, chunked = args["reader"] == "chunked")
    val traits = traitNames(loaded.phenotype, args["traits"]?.toInt() ?: 3)
    val covariates = covariateNames(loaded.phenotype, args["covariates"]?.toInt() ?: 3)
    val encoding = MarkerEncoding.valueOf(args["encoding"] ?: "genotype")
    val options = GlmOptions(marker = MarkerOptions(encoding = encoding))
    val warmup = args["warmup"]?.toInt() ?: 1
    val iterations = args["iterations"]?.toInt() ?: 5
    val budget = args["budget"]?.toDouble() ?: 0.0
    val out = TsvOut(File(args.getValue("out")), KERNEL_COLUMNS)
    val input = DataSet.of(loaded.genotypes, loaded.phenotype)
    val all = runBlocking { AssociationData.of(input, AssociationSpec(traits = traits, covariates = covariates)) }
    val single = traits.map {
        AssociationData.of(all.data, AssociationSpec(traits = listOf(it), covariates = covariates))
    }
    val markers = loaded.genotypes.numberOfSites
    System.err.println(
        "t6-kernel ${dir.name}: ${loaded.genotypes.numberOfTaxa} taxa x $markers markers " +
            "(${loaded.genotypes::class.simpleName}), read in " +
            "%.1f s; traits %s; covariates %s".format(loaded.readGenotypeSeconds, traits, covariates),
    )
    for (text in args.getValue("variants").split(',')) {
        val variant = T6Variant.parse(text.trim())
        var planned = iterations
        var run = 0
        while (run < warmup + planned) {
            val phase = if (run < warmup) "warmup" else "measured"
            val stats = GlmFastStats()
            val counted = Counted()
            val (_, cost) = Metrics.measure {
                runBlocking(Dispatchers.Default) { runVariant(variant, all, single, options, counted, stats) }
            }
            val fits = traits.size.toLong() * markers
            out.row(
                mapOf(
                    "suite" to args["suite"], "dataset" to (args["dataset"] ?: dir.name),
                    "taxa" to loaded.genotypes.numberOfTaxa, "markers" to markers, "impl" to variant.id,
                    "variant" to variant.label, "workers" to variant.workers, "traits" to traits.size,
                    "covariates" to covariates.size, "encoding" to encoding.name, "sink" to (args["sink"] ?: "count"),
                    "phase" to phase, "iteration" to (if (run < warmup) run + 1 else run - warmup + 1),
                    "wall_s" to cost.wallSeconds, "cpu_s" to cost.cpuSeconds, "cpu_util" to cost.cpuUtilization,
                    "gc_s" to cost.gcSeconds, "gc_count" to cost.gcCount, "alloc_bytes" to cost.allocatedBytes,
                    "heap_peak_bytes" to cost.heapPeakBytes, "fits_attempted" to fits, "fits_ok" to counted.tested,
                    "fits_skipped" to counted.skipped, "fits_per_s" to fits / cost.wallSeconds,
                    "path_full" to stats.fullSet, "path_indicators" to stats.indicators,
                    "path_pattern_hit" to stats.patternHits, "path_pattern_miss" to stats.patternMisses,
                ),
            )
            System.err.println(
                "  ${variant.label} $phase ${run + 1}: %.3f s, cpu %.1fx, gc %.3f s, %d ok / %d skipped".format(
                    cost.wallSeconds,
                    cost.cpuUtilization,
                    cost.gcSeconds,
                    counted.tested,
                    counted.skipped,
                ),
            )
            // A time budget per variant: after the first warm-up, keep at most budget / (one run) measured runs.
            if (run == 0 && warmup > 0 && budget > 0) planned = budgetedRuns(iterations, budget, cost.wallSeconds)
            run++
        }
    }
}

/** Measured runs that fit [budget] seconds at [seconds] each: between 1 and [iterations]. */
internal fun budgetedRuns(iterations: Int, budget: Double, seconds: Double): Int =
    minOf(iterations, maxOf(1, (budget / seconds).toInt()))

private suspend fun runVariant(
    variant: T6Variant,
    all: AssociationData,
    single: List<AssociationData>,
    options: GlmOptions,
    sink: Counted,
    stats: GlmFastStats,
) {
    when {
        variant.encodeOnly -> encodeAll(all, options, sink)
        variant.id == "t6-table" || variant.id == "t6-table-ref" -> {
            val kernel = if (variant.id == "t6-table") GlmKernel.Fast else GlmKernel.Reference
            val table =
                glmTable(all, GenotypeMarkerSource.of(all.data), options, kernel = kernel, workers = variant.workers)
            for (record in table.records) sink.count(record.test, record.encoding, record.status)
        }
        variant.reference -> for (data in single) glmReference(data, GenotypeMarkerSource.of(data.data), options, sink)
        variant.perTrait -> for (data in single) {
            glm(
                data,
                GenotypeMarkerSource.of(data.data),
                options,
                sink,
                workers = variant.workers,
                tuning = variant.tuning,
                stats = stats,
            )
        }
        else -> glm(
            all,
            GenotypeMarkerSource.of(all.data),
            options,
            sink,
            workers = variant.workers,
            tuning = variant.tuning,
            stats = stats,
        )
    }
}

private fun Counted.count(test: AssociationTestKind, encoding: MarkerEncoding, status: AssociationStatus) {
    records++
    val omnibus = test == AssociationTestKind.Genotype ||
        test == AssociationTestKind.Dosage ||
        (test == AssociationTestKind.Additive && encoding != MarkerEncoding.genotype)
    if (!omnibus) return
    when (status) {
        AssociationStatus.Ok -> tested++
        AssociationStatus.Skipped -> skipped++
        AssociationStatus.Failed -> failed++
    }
}

/** Scans and encodes every marker for every observation set: what a kernel spends before any fit. */
private fun encodeAll(data: AssociationData, options: GlmOptions, sink: Counted) {
    val sets = data.observationSets.distinctBy { it.contentHashCode() to it.size }
    val columns = sets.map { MarkerColumns(it.size) }
    for (block in GenotypeMarkerSource.of(data.data).scan(sets, options.marker, options.blockSize)) {
        for (marker in block.markers) {
            for (s in sets.indices) if (block.load(marker, s, columns[s])) sink.tested++ else sink.skipped++
        }
    }
}

private val E2E_COLUMNS = listOf(
    "suite", "dataset", "taxa", "markers", "impl", "workers", "traits", "covariates", "encoding", "iteration",
    "read_genotype_s", "read_phenotype_s", "align_s", "analysis_s", "write_s", "total_s", "analysis_cpu_s",
    "analysis_gc_s", "records", "output_bytes",
)

/**
 * `t6-e2e --data DIR --impl t6-table|t6-table-ref [--workers N] --out FILE`: one process, one run, from files to the
 * TASSEL 5-compatible reports on disk, each stage timed. The CLI does not run `glm` yet (tassel-6#200), so this is the
 * pipeline it will run: read, join and align, `glmTable`, `writeGlmStatistics` and `writeGlmEffects`.
 */
fun t6EndToEndMain(args: Map<String, String>) {
    val start = System.nanoTime()
    val dir = File(args.getValue("data"))
    val loaded = readInputs(dir)
    val traits = traitNames(loaded.phenotype, args["traits"]?.toInt() ?: 3)
    val covariates = covariateNames(loaded.phenotype, args["covariates"]?.toInt() ?: 3)
    val encoding = MarkerEncoding.valueOf(args["encoding"] ?: "genotype")
    val workers = args["workers"]?.toInt() ?: 1
    val impl = args["impl"] ?: "t6-table"
    val kernel = if (impl == "t6-table-ref") GlmKernel.Reference else GlmKernel.Fast
    val (data, alignCost) = Metrics.measure {
        runBlocking {
            AssociationData.of(
                DataSet.of(loaded.genotypes, loaded.phenotype),
                AssociationSpec(traits = traits, covariates = covariates),
            )
        }
    }
    val options = GlmOptions(marker = MarkerOptions(encoding = encoding))
    val (table, analysisCost) = Metrics.measure {
        runBlocking(Dispatchers.Default) {
            glmTable(data, GenotypeMarkerSource.of(data.data), options, kernel = kernel, workers = workers)
        }
    }
    val workDir = File(args.getValue("work")).also { it.mkdirs() }
    val layout = if (encoding == MarkerEncoding.genotype) GlmLayout.Genotype else GlmLayout.Genotype
    val (bytes, writeCost) = Metrics.measure {
        val stats = File(workDir, "t6_glm_stats.txt")
        val effects = File(workDir, "t6_glm_effects.txt")
        stats.bufferedWriter(bufferSize = 1 shl 20).use { table.writeGlmStatistics(it, layout) }
        effects.bufferedWriter(bufferSize = 1 shl 20).use { table.writeGlmEffects(it, layout) }
        stats.length() + effects.length()
    }
    val total = (System.nanoTime() - start) / 1e9
    TsvOut(File(args.getValue("out")), E2E_COLUMNS).row(
        mapOf(
            "suite" to args["suite"], "dataset" to (args["dataset"] ?: dir.name),
            "taxa" to loaded.genotypes.numberOfTaxa, "markers" to loaded.genotypes.numberOfSites, "impl" to impl,
            "workers" to workers, "traits" to traits.size, "covariates" to covariates.size, "encoding" to encoding.name,
            "iteration" to (args["iteration"] ?: "1"), "read_genotype_s" to loaded.readGenotypeSeconds,
            "read_phenotype_s" to loaded.readPhenotypeSeconds, "align_s" to alignCost.wallSeconds,
            "analysis_s" to analysisCost.wallSeconds, "write_s" to writeCost.wallSeconds, "total_s" to total,
            "analysis_cpu_s" to analysisCost.cpuSeconds, "analysis_gc_s" to analysisCost.gcSeconds,
            "records" to table.size, "output_bytes" to bytes,
        ),
    )
    System.err.println(
        "t6-e2e $impl@$workers ${dir.name}: total %.2f s, analysis %.2f s".format(total, analysisCost.wallSeconds),
    )
}
