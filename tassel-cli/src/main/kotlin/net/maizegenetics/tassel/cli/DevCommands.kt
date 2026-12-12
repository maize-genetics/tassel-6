package net.maizegenetics.tassel.cli

import com.github.ajalt.clikt.core.CliktCommand
import com.github.ajalt.clikt.core.CliktError
import com.github.ajalt.clikt.core.Context
import com.github.ajalt.clikt.parameters.options.default
import com.github.ajalt.clikt.parameters.options.flag
import com.github.ajalt.clikt.parameters.options.option
import com.github.ajalt.clikt.parameters.options.required
import com.github.ajalt.clikt.parameters.types.double
import com.github.ajalt.clikt.parameters.types.int
import com.github.ajalt.clikt.parameters.types.long
import com.github.ajalt.clikt.parameters.types.restrictTo
import kotlinx.coroutines.Dispatchers
import kotlinx.coroutines.runBlocking
import kotlinx.coroutines.withContext
import kotlinx.io.Buffer
import kotlinx.io.RawSink
import kotlinx.io.buffered
import kotlinx.io.files.Path
import kotlinx.io.files.SystemFileSystem
import kotlinx.io.writeString
import net.maizegenetics.tassel.distance.centeredIbs
import net.maizegenetics.tassel.distance.centeredIbsPanelColumns
import net.maizegenetics.tassel.distance.centeredIbsPanelSites
import net.maizegenetics.tassel.io.Bcf
import net.maizegenetics.tassel.io.BgzfLayout
import net.maizegenetics.tassel.io.BgzfReader
import net.maizegenetics.tassel.io.IndexedVcf
import net.maizegenetics.tassel.io.RandomAccessSource
import net.maizegenetics.tassel.io.Vcf
import net.maizegenetics.tassel.io.bgzfWorkerCount
import net.maizegenetics.tassel.io.openBgzfWriter
import net.maizegenetics.tassel.io.openRandomAccessSource
import net.maizegenetics.tassel.io.parseVcfRegion
import net.maizegenetics.tassel.simulate.PhenotypeSimulation
import net.maizegenetics.tassel.simulate.simulateGenotypes
import net.maizegenetics.tassel.simulate.simulatePhenotypes
import net.maizegenetics.tassel.simulate.simulatedSubpopulations
import net.maizegenetics.tassel.table.doubleToString
import kotlin.time.TimeSource

/** Developer tools. These are not analyses, so they are hand-written rather than generated. */
class Dev : CliktCommand(name = "dev") {
    override fun help(context: Context): String = "Developer tools: test data and diagnostics"

    override fun run() = Unit
}

/**
 * Writes a synthetic HapMap file and, on request, phenotypes with known effects, their truth, the subpopulations, and
 * a kinship. The same options always produce the same bytes, on any machine: every draw comes from
 * `kotlin.random.Random(seed)`, used in one fixed order ([simulateGenotypes], [simulatePhenotypes]).
 *
 * The genotypes go to `--output` as before. The other files share its base name, without a genotype extension:
 * `--output sim.hmp.txt` also writes `sim.phenotype.txt` and `sim.truth.tsv` (`--traits`), `sim.subpopulations.txt`
 * (`--subpopulations` above 1), and `sim.kinship.txt` (`--kinship`). Genotypes on standard output come alone.
 */
class Simulate : CliktCommand(name = "simulate") {
    override fun help(context: Context): String =
        "Generate a synthetic HapMap genotype file, and optionally phenotypes with known effects"

    private val taxa by option("--taxa", help = "Number of taxa", metavar = "INT")
        .int().restrictTo(min = 1).default(100)
    private val sites by option("--sites", help = "Number of sites", metavar = "INT")
        .int().restrictTo(min = 1).default(1_000)
    private val minMaf by option("--min-maf", help = "Smallest minor allele frequency", metavar = "NUMBER")
        .double().restrictTo(0.0..0.5).default(0.05)
    private val maxMaf by option("--max-maf", help = "Largest minor allele frequency", metavar = "NUMBER")
        .double().restrictTo(0.0..0.5).default(0.5)
    private val missingRate by option(
        "--missing-rate",
        help = "Proportion of genotypes left unknown",
        metavar = "NUMBER",
    ).double().restrictTo(0.0..1.0).default(0.0)
    private val subpopulations by option(
        "--subpopulations",
        help = "Subpopulations of near-equal size, each with its own allele frequencies (Balding-Nichols)",
        metavar = "INT",
    ).int().restrictTo(min = 1).default(1)
    private val fst by option(
        "--fst",
        help = "Divergence of the subpopulations' allele frequencies, in [0, 1)",
        metavar = "NUMBER",
    ).double().default(DEFAULT_FST)
    private val traits by option(
        "--traits",
        help = "Number of simulated traits; 0 writes genotypes only",
        metavar = "INT",
    ).int().restrictTo(min = 0).default(0)
    private val h2 by option("--h2", help = "Heritability of one observation, in [0, 1]", metavar = "NUMBER")
        .double().restrictTo(0.0..1.0).default(DEFAULT_H2)
    private val causal by option("--causal", help = "Causal markers per trait", metavar = "INT")
        .int().restrictTo(min = 1).default(DEFAULT_CAUSAL)
    private val effectSd by option(
        "--effect-sd",
        help = "Standard deviation of a causal marker's effect",
        metavar = "NUMBER",
    ).double().default(1.0)
    private val replicates by option(
        "--replicates",
        help = "Observations of each taxon per environment",
        metavar = "INT",
    ).int().restrictTo(min = 1).default(1)
    private val environments by option(
        "--environments",
        help = "Environments, each with its own effect, written as the Env factor",
        metavar = "INT",
    ).int().restrictTo(min = 1).default(1)
    private val kinship by option("--kinship", help = "Also write the Centered IBS kinship of the genotypes")
        .flag()
    private val seed by option("--seed", help = "Random seed; the same seed gives the same files", metavar = "INT")
        .long().default(0L)
    private val output by option(
        "--output",
        "-o",
        help = "Where to write the HapMap file; omit to write to standard output. Other files share its base name",
        metavar = "PATH",
    )

    override fun run() = cliRun {
        require(minMaf <= maxMaf) { "--min-maf ($minMaf) is above --max-maf ($maxMaf)" }
        val base = output
        if (base == null && (traits > 0 || kinship)) {
            throw CliktError(
                "--traits and --kinship write files beside the genotypes; give --output",
                statusCode = EXIT_USER_ERROR,
            )
        }
        val phenotypeOptions = if (traits > 0) {
            PhenotypeSimulation(traits, h2, causal, effectSd, replicates, environments)
        } else {
            null
        }
        CliLog.info("simulating $taxa taxa x $sites sites, seed $seed")
        val table = simulateGenotypes(taxa, sites, minMaf, maxMaf, missingRate, seed, subpopulations, fst)
        runBlocking {
            writeResult(table, base, stderrProgress())
            if (base == null) return@runBlocking
            val stem = simulationStem(base)
            if (subpopulations > 1) {
                writeResult(simulatedSubpopulations(taxa, subpopulations), "$stem.subpopulations.txt")
            }
            if (phenotypeOptions != null) {
                CliLog.info("simulating $traits traits")
                val phenotypes = simulatePhenotypes(table, phenotypeOptions, seed)
                writeResult(phenotypes.phenotype, "$stem.phenotype.txt")
                val truth = Path("$stem.truth.tsv")
                SystemFileSystem.sink(truth).buffered().use {
                    it.writeString(phenotypes.truthText(genotypeParameters()))
                }
                CliLog.info("wrote $truth")
            }
            if (kinship) writeResult(centeredIbs(table, progress = stderrProgress("Kinship")), "$stem.kinship.txt")
        }
    }

    /** The genotype options, for the truth file's provenance, under the names [simulatePhenotypes] uses. */
    private fun genotypeParameters(): Map<String, String> = linkedMapOf(
        "taxa" to taxa.toString(),
        "sites" to sites.toString(),
        "minMaf" to doubleToString(minMaf),
        "maxMaf" to doubleToString(maxMaf),
        "missingRate" to doubleToString(missingRate),
        "subpopulations" to subpopulations.toString(),
        "fst" to doubleToString(fst),
    )
}

private const val DEFAULT_FST = 0.1
private const val DEFAULT_H2 = 0.5
private const val DEFAULT_CAUSAL = 10

/** [output] without a genotype extension (any case), so `sim.hmp.txt` and `sim` both give `sim`. */
internal fun simulationStem(output: String): String {
    val extension = listOf(HAPMAP_EXTENSION, VCF_GZIP_EXTENSION, VCF_EXTENSION, BCF_EXTENSION)
        .firstOrNull { output.endsWith(it, ignoreCase = true) }
    return if (extension == null) output else output.dropLast(extension.length)
}

/**
 * Times [net.maizegenetics.tassel.distance.centeredIbs] after the file has been read, so the number
 * is the kernel and not JVM startup or the matrix write. Not an analysis: hand-written, like [Simulate].
 */
class KinshipBench : CliktCommand(name = "kinship-bench") {
    override fun help(context: Context): String = "Time the Centered IBS kernel on one genotype file"

    private val input by option("--input", help = "HapMap or VCF to read once, then time", metavar = "PATH").required()
    private val runs by option("--runs", help = "Timed runs after one discarded warm-up", metavar = "INT")
        .int().restrictTo(min = 1).default(3)

    override fun run() = cliRun {
        runBlocking {
            val table = readGenotypes(input)
            val panelColumns = centeredIbsPanelColumns(table.numberOfTaxa)
            val panelSites = centeredIbsPanelSites(table.numberOfTaxa, table.numberOfSites)
            val seconds = DoubleArray(runs)
            repeat(runs + 1) { iteration ->
                val started = TimeSource.Monotonic.markNow()
                // The kernel inherits its caller's dispatcher. The CLI and the desktop app run on
                // Dispatchers.Default, which is the parallelism this number is meant to include.
                withContext(Dispatchers.Default) { centeredIbs(table) }
                val elapsed = started.elapsedNow().inWholeNanoseconds / 1e9
                if (iteration > 0) seconds[iteration - 1] = elapsed
            }
            seconds.sort()
            // Same rank as scripts/bench/run-benchmarks.sh: 1-based int((n + 1) / 2).
            val medianAt = (runs + 1) / 2 - 1
            echo(
                "taxa=${table.numberOfTaxa} sites=${table.numberOfSites} " +
                    "panelColumns=$panelColumns panelSites=$panelSites " +
                    "min=${formatSeconds(seconds.first())} median=${formatSeconds(seconds[medianAt])}",
            )
        }
    }
}

/**
 * Times a full BGZF inflate of one file, without parsing records.
 *
 * Not an analysis: hand-written, like [KinshipBench]. The printed median is the scan after one discarded
 * warm-up. Omit `--workers` to use [bgzfWorkerCount].
 */
class BgzfBench : CliktCommand(name = "bgzf-bench") {
    override fun help(context: Context): String = "Time BGZF inflation of one file, at 1 worker or at the host count"

    private val input by option("--input", help = "bgzipped file to inflate", metavar = "PATH").required()
    private val runs by option("--runs", help = "Timed runs after one discarded warm-up", metavar = "INT")
        .int().restrictTo(min = 1).default(3)
    private val workers by option(
        "--workers",
        help = "Inflate workers. Omit for one worker per processor.",
        metavar = "INT",
    ).int().restrictTo(min = 1)

    override fun run() = cliRun {
        val count = workers ?: bgzfWorkerCount()
        runBlocking {
            openRandomAccessSource(input).use { source ->
                val seconds = DoubleArray(runs)
                var bytes = 0L
                repeat(runs + 1) { iteration ->
                    val started = TimeSource.Monotonic.markNow()
                    bytes = scanBgzf(source, count)
                    val elapsed = started.elapsedNow().inWholeNanoseconds / 1e9
                    if (iteration > 0) seconds[iteration - 1] = elapsed
                }
                seconds.sort()
                val medianAt = (runs + 1) / 2 - 1
                echo(
                    "bytes=$bytes workers=$count min=${formatSeconds(seconds.first())} " +
                        "median=${formatSeconds(seconds[medianAt])}",
                )
            }
        }
    }
}

/**
 * Times BGZF compression of one uncompressed file.
 *
 * Not an analysis: hand-written, like [BgzfBench]. The printed median is the compress after one discarded
 * warm-up. Omit `--workers` to use [bgzfWorkerCount]. Output bytes are counted and dropped. `--layout vcf`
 * splits on newlines; `--layout bcf` packs 65280-byte blocks.
 */
class BgzfWriteBench : CliktCommand(name = "bgzf-write-bench") {
    override fun help(context: Context): String =
        "Time BGZF compression of one plain file, at 1 worker or at the host count"

    private val input by option("--input", help = "Uncompressed file to compress", metavar = "PATH").required()
    private val layoutName by option("--layout", help = "vcf or bcf", metavar = "LAYOUT").required()
    private val runs by option("--runs", help = "Timed runs after one discarded warm-up", metavar = "INT")
        .int().restrictTo(min = 1).default(3)
    private val workers by option(
        "--workers",
        help = "Compress workers. Omit for one worker per processor.",
        metavar = "INT",
    ).int().restrictTo(min = 1)

    override fun run() = cliRun {
        val layout = when (layoutName) {
            "vcf" -> BgzfLayout.Vcf
            "bcf" -> BgzfLayout.Bcf
            else -> throw CliktError("layout must be vcf or bcf", statusCode = EXIT_USER_ERROR)
        }
        val count = workers ?: bgzfWorkerCount()
        val seconds = DoubleArray(runs)
        var bytes = 0L
        repeat(runs + 1) { iteration ->
            val started = TimeSource.Monotonic.markNow()
            bytes = compressPlain(input, layout, count)
            val elapsed = started.elapsedNow().inWholeNanoseconds / 1e9
            if (iteration > 0) seconds[iteration - 1] = elapsed
        }
        seconds.sort()
        val medianAt = (runs + 1) / 2 - 1
        echo(
            "bytes=$bytes workers=$count layout=$layoutName min=${formatSeconds(seconds.first())} " +
                "median=${formatSeconds(seconds[medianAt])}",
        )
    }
}

/**
 * Times one indexed region read.
 *
 * Not an analysis: hand-written, like [BgzfBench]. The printed median is the read after one discarded
 * warm-up, so it does not include JVM startup. `--region` uses the same syntax as `bcftools view -r`.
 */
class VcfRegionBench : CliktCommand(name = "vcf-region-bench") {
    override fun help(context: Context): String = "Time one indexed VCF region, after the header and index are open"

    private val input by option("--input", help = "bgzipped VCF", metavar = "PATH").required()
    private val indexPath by option("--index", help = "CSI or TBI index", metavar = "PATH").required()
    private val region by option(
        "--region",
        help = "One region, as bcftools view -r reads it",
        metavar = "REGION",
    ).required()
    private val runs by option("--runs", help = "Timed runs after one discarded warm-up", metavar = "INT")
        .int().restrictTo(min = 1).default(3)

    override fun run() = cliRun {
        val parsed = parseVcfRegion(region)
        runBlocking {
            openRandomAccessSource(input).use { data ->
                openRandomAccessSource(indexPath).use { index ->
                    IndexedVcf.open(data, index).use { vcf ->
                        val seconds = DoubleArray(runs)
                        var sites = 0
                        repeat(runs + 1) { iteration ->
                            val started = TimeSource.Monotonic.markNow()
                            sites = vcf.read(parsed).table.numberOfSites
                            val elapsed = started.elapsedNow().inWholeNanoseconds / 1e9
                            if (iteration > 0) seconds[iteration - 1] = elapsed
                        }
                        seconds.sort()
                        val medianAt = (runs + 1) / 2 - 1
                        echo(
                            "sites=$sites region=$region min=${formatSeconds(seconds.first())} " +
                                "median=${formatSeconds(seconds[medianAt])}",
                        )
                    }
                }
            }
        }
    }
}

/**
 * Times one whole-file [Bcf.read] or [Vcf.read].
 *
 * Not an analysis: hand-written, like [BgzfBench]. The printed median is the read after one discarded
 * warm-up, so it does not include JVM startup. Pass exactly one of `--bcf` and `--vcf`.
 */
class BcfBench : CliktCommand(name = "bcf-bench") {
    override fun help(context: Context): String =
        "Time Bcf.read of one BCF, or Vcf.read of one bgzipped VCF, after one discarded warm-up"

    private val bcf by option("--bcf", help = "BGZF BCF read with Bcf.read", metavar = "PATH")
    private val vcf by option("--vcf", help = "bgzipped VCF read with Vcf.read", metavar = "PATH")
    private val runs by option("--runs", help = "Timed runs after one discarded warm-up", metavar = "INT")
        .int().restrictTo(min = 1).default(3)

    override fun run() = cliRun {
        val bcfPath = bcf
        val vcfPath = vcf
        if ((bcfPath == null) == (vcfPath == null)) {
            throw CliktError("Pass exactly one of --bcf and --vcf", statusCode = EXIT_USER_ERROR)
        }
        val path = bcfPath ?: checkNotNull(vcfPath)
        val reader = if (bcfPath != null) "bcf" else "vcf"
        runBlocking {
            openRandomAccessSource(path).use { source ->
                val seconds = DoubleArray(runs)
                var sites = 0
                repeat(runs + 1) { iteration ->
                    val started = TimeSource.Monotonic.markNow()
                    sites = if (bcfPath != null) {
                        Bcf.read(source).table.numberOfSites
                    } else {
                        Vcf.read(source).table.numberOfSites
                    }
                    val elapsed = started.elapsedNow().inWholeNanoseconds / 1e9
                    if (iteration > 0) seconds[iteration - 1] = elapsed
                }
                seconds.sort()
                val medianAt = (runs + 1) / 2 - 1
                echo(
                    "sites=$sites reader=$reader min=${formatSeconds(seconds.first())} " +
                        "median=${formatSeconds(seconds[medianAt])}",
                )
            }
        }
    }
}

/** Streams [path] through [openBgzfWriter] and returns the compressed size. The bytes are not kept. */
private fun compressPlain(path: String, layout: BgzfLayout, workers: Int): Long {
    val counted = CountingRawSink()
    counted.buffered().use { sink ->
        openBgzfWriter(sink, layout, workers).use { writer ->
            SystemFileSystem.source(Path(path)).buffered().use { source ->
                val chunk = ByteArray(COMPRESS_CHUNK)
                while (true) {
                    val n = source.readAtMostTo(chunk)
                    if (n < 0) break
                    writer.write(chunk, 0, n)
                }
            }
        }
    }
    return counted.bytes
}

/** Drops written bytes and counts them. The writer receives this sink wrapped with `buffered()`. */
private class CountingRawSink : RawSink {
    var bytes: Long = 0L

    override fun write(source: Buffer, byteCount: Long) {
        bytes += byteCount
        source.skip(byteCount)
    }

    override fun flush() = Unit

    override fun close() = Unit
}

private const val COMPRESS_CHUNK = 1024 * 1024

private suspend fun scanBgzf(source: RandomAccessSource, workers: Int): Long {
    var total = 0L
    BgzfReader(source, workers = workers).use { reader ->
        val chunk = ByteArray(64 * 1024)
        while (true) {
            val count = reader.read(chunk, 0, chunk.size)
            if (count == 0) break
            total += count
        }
    }
    return total
}

/** Six digits after the decimal, so a tutorial-sized kernel does not round to 0.00. */
private fun formatSeconds(seconds: Double): String {
    val micros = (seconds * 1_000_000.0).toLong()
    val whole = micros / 1_000_000
    val fraction = (micros % 1_000_000).toString().padStart(6, '0')
    return "$whole.$fraction"
}
