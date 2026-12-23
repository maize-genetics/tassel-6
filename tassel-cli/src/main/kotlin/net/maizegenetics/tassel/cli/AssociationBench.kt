package net.maizegenetics.tassel.cli

import com.github.ajalt.clikt.core.CliktCommand
import com.github.ajalt.clikt.core.Context
import com.github.ajalt.clikt.parameters.options.default
import com.github.ajalt.clikt.parameters.options.multiple
import com.github.ajalt.clikt.parameters.options.option
import com.github.ajalt.clikt.parameters.options.required
import com.github.ajalt.clikt.parameters.types.choice
import com.github.ajalt.clikt.parameters.types.int
import com.github.ajalt.clikt.parameters.types.restrictTo
import kotlinx.coroutines.runBlocking
import kotlinx.coroutines.withContext
import net.maizegenetics.tassel.association.AssociationTable
import net.maizegenetics.tassel.association.FastScanProfile
import net.maizegenetics.tassel.association.reportParts
import net.maizegenetics.tassel.engine.LocalEngine
import net.maizegenetics.tassel.engine.RunRequest
import net.maizegenetics.tassel.ops.Progress
import net.maizegenetics.tassel.ops.ProgressReporter
import net.maizegenetics.tassel.ops.TasselOperations
import java.nio.file.Files
import java.nio.file.Paths
import kotlin.coroutines.EmptyCoroutineContext
import kotlin.time.TimeSource

/**
 * Times one association operation (`glm`, `mlm`, or `fast-association`) with its inputs already in memory: the
 * compute-only mode of `scripts/bench/run-benchmarks.sh --analysis` (tassel-6#206).
 *
 * The files are read once, before the clock, by the same readers the subcommands use. Each run then goes through the
 * engine exactly as the subcommand does, with the same parameter text, so it includes aligning the genotypes with the
 * phenotype, building the designs, the null models, and the in-memory result table, and it writes nothing. A
 * parameter that streams results to a file (`saveToFile`, `outputFile`, `writeToFile`) is the end-to-end mode's
 * business and is refused here.
 *
 * Each run is split at the operation's own progress reports. `model` is the time to the first report of each trait's
 * marker scan, which holds the join, the design, the null model (MLM's kinship decomposition and REML), and the first
 * marker block. `test` is the rest. One line per run, warm-up first, then a summary with the median, so the script
 * keeps every timing and can flag spread.
 *
 * `--scan-profile FILE` splits each `fast-association` scan further with a [FastScanProfile] (tassel-6#282) and writes
 * every run's measures to FILE, tab-separated: the run, `scan` or a worker, the measure, and its value. The clock
 * reads slow the runs, so time a build without it.
 */
class AssociationBench : CliktCommand(name = "association-bench") {
    override fun help(context: Context): String =
        "Time glm, mlm, or fast-association on inputs read once, after one discarded warm-up"

    private val operation by option("--operation", help = "The operation to time", metavar = "ID")
        .choice("glm", "mlm", "fast-association").required()
    private val inputs by option("--input", "-i", help = "Input file, as for the operation's subcommand; repeat it")
        .multiple(required = true)
    private val settings by option(
        "--set",
        help = "An operation parameter as NAME=VALUE, with the spec's name (encoding, maxP, varianceEstimation, ...)",
        metavar = "NAME=VALUE",
    ).multiple()
    private val runs by option("--runs", help = "Timed runs after one discarded warm-up", metavar = "INT")
        .int().restrictTo(min = 1).default(3)
    private val scanProfile by option(
        "--scan-profile",
        help = "Write each fast-association run's time by scan section, worker, and marker phase to this file (slower)",
        metavar = "FILE",
    )

    override fun run() = cliRun {
        val parameters = settings.associate { setting ->
            val at = setting.indexOf('=')
            require(at > 0) { "--set takes NAME=VALUE, not '$setting'" }
            setting.substring(0, at) to setting.substring(at + 1)
        }
        val streaming = parameters.keys.intersect(setOf("saveToFile", "outputFile", "writeToFile", "siteFile"))
        require(streaming.isEmpty()) { "association-bench does not write reports; drop ${streaming.joinToString()}" }
        require(scanProfile == null || operation == "fast-association") {
            "--scan-profile is for --operation fast-association"
        }
        val profile = scanProfile?.let { FastScanProfile() }
        val profileText = StringBuilder("run\tscope\tmeasure\tvalue\n")
        val registry = TasselOperations.registry
        registry[operation]?.bind(parameters)
        val engine = LocalEngine(registry)
        runBlocking {
            val read = TimeSource.Monotonic.markNow()
            val data = readDataSet(inputs)
            val readSeconds = read.elapsedNow().inWholeNanoseconds / 1e9
            val handle = engine.put(data)
            val totals = DoubleArray(runs)
            val models = DoubleArray(runs)
            var rows = 0L
            repeat(runs + 1) { iteration ->
                val stages = StageClock(operation)
                val result = withContext(profile ?: EmptyCoroutineContext) {
                    engine.get(engine.run(RunRequest(operation, handle, parameters), stages))
                }
                val total = stages.finish()
                val table = result as AssociationTable
                rows = table.reportParts().firstOrNull()?.table?.rowCount?.toLong() ?: 0L
                val label = if (iteration == 0) "warmup" else "$iteration"
                echo(
                    "run=$label total=${seconds(total)} model=${seconds(stages.model)} " +
                        "test=${seconds(total - stages.model)} rows=$rows",
                )
                profile?.forEachMeasure { scope, measure, value ->
                    profileText.append("$label\t$scope\t$measure\t$value\n")
                }
                if (iteration > 0) {
                    totals[iteration - 1] = total
                    models[iteration - 1] = stages.model
                }
            }
            val order = totals.indices.sortedBy { totals[it] }
            // Same rank as scripts/bench/run-benchmarks.sh: 1-based int((n + 1) / 2).
            val median = order[(runs + 1) / 2 - 1]
            echo(
                "operation=$operation read=${seconds(readSeconds)} runs=$runs " +
                    "min=${seconds(totals[order.first()])} max=${seconds(totals[order.last()])} " +
                    "median=${seconds(totals[median])} model=${seconds(models[median])} " +
                    "test=${seconds(totals[median] - models[median])} processors=${Runtime.getRuntime()
                        .availableProcessors()} rows=$rows",
            )
        }
        if (profile != null) Files.writeString(Paths.get(checkNotNull(scanProfile)), profileText)
    }
}

/**
 * Splits a run at its progress reports. The scans report `(markers done, traits x markers)` after each block with the
 * operation id as the message; everything else (the null model's kinship check, decomposition, and variance components
 * in `mlm`) has another message. An interval that ends at a scan report past zero is marker testing; every other
 * interval is model time: the join and designs before a scan's first report, and in `mlm` each trait's null model
 * between scans. Reports with no total (the readers') are ignored.
 */
private class StageClock(private val scan: String) : ProgressReporter {
    private val started = TimeSource.Monotonic.markNow()
    private var last = 0.0
    var model = 0.0
        private set

    override suspend fun report(progress: Progress) {
        if (progress.total <= 0L) return
        val now = started.elapsedNow().inWholeNanoseconds / 1e9
        if (progress.message != scan || progress.completed == 0L) model += now - last
        last = now
    }

    fun finish(): Double = started.elapsedNow().inWholeNanoseconds / 1e9
}

internal fun seconds(value: Double): String {
    val micros = (value * 1_000_000.0).toLong()
    return "${micros / 1_000_000}.${(micros % 1_000_000).toString().padStart(6, '0')}"
}
