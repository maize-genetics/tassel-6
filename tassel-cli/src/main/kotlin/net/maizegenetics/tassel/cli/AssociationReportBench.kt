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
import net.maizegenetics.tassel.association.AssociationProfile
import net.maizegenetics.tassel.association.AssociationStage
import net.maizegenetics.tassel.association.ReportWriting
import net.maizegenetics.tassel.association.stage
import net.maizegenetics.tassel.engine.LocalEngine
import net.maizegenetics.tassel.engine.RunRequest
import net.maizegenetics.tassel.ops.TasselOperations
import java.lang.management.ManagementFactory
import java.lang.management.MemoryType
import java.nio.file.Files
import java.nio.file.Path
import java.nio.file.Paths
import java.security.MessageDigest
import java.util.Locale

/**
 * The writer-only replay of `scripts/bench/run-benchmarks.sh --analysis ... --modes writer` (tassel-6#276): runs one
 * association operation (`glm`, `mlm`, or `fast-association`) once, in memory but with its reports streamed to the files
 * its `--set` parameters name, keeping every chunk the report streams were given; then writes the same reports again
 * from those chunks, after one discarded warm-up, with no analysis in the way.
 *
 * Each replay writes the files of the run, by name, into `--replay-dir`, through the code the run used, and is timed
 * with its stages ([AssociationProfile]). Outside the clock, the previous replay's files are deleted and the garbage
 * collector is run. One `pass=` line per replay, warm-up first: its wall time, rows and bytes written and their rates, what the
 * replay allocated on its thread, in all and per row, collections and their time, the heap pools' peak (an upper bound,
 * and it includes the captured results), the spill files' bytes (temporary bytes), the files opened and the most open at
 * once (tassel-6#279), and seconds per stage. Then a summary with the median, the process's peak resident set where
 * `/proc` reports it, and one line per file with both checksums. Replayed bytes that differ from the run's fail the
 * command.
 *
 * The captured chunks hold every row the reports write, so the heap must hold the whole report's results. The run's
 * files need distinct names.
 */
class AssociationReportBench : CliktCommand(name = "association-report-bench") {
    override fun help(context: Context): String =
        "Run glm, mlm, or fast-association once with its reports streamed to files, then time writing the same " +
            "reports again from the captured results, after one discarded warm-up"

    private val operation by option("--operation", help = "The operation to run", metavar = "ID")
        .choice("glm", "mlm", "fast-association").required()
    private val inputs by option("--input", "-i", help = "Input file, as for the operation's subcommand; repeat it")
        .multiple(required = true)
    private val settings by option(
        "--set",
        help = "An operation parameter as NAME=VALUE, with the spec's name. Must stream the reports: glm saveToFile " +
            "with siteFile or alleleFile, mlm outputFile, fast-association writeToFile with outputFile",
        metavar = "NAME=VALUE",
    ).multiple()
    private val runs by option("--runs", help = "Timed replays after one discarded warm-up", metavar = "INT")
        .int().restrictTo(min = 1).default(3)
    private val replayDirectory by option(
        "--replay-dir",
        help = "Where each replay writes the run's files, by name; emptied of them before each replay",
        metavar = "DIR",
    ).required()

    override fun run() = cliRun {
        val parameters = settings.associate { setting ->
            val at = setting.indexOf('=')
            require(at > 0) { "--set takes NAME=VALUE, not '$setting'" }
            setting.substring(0, at) to setting.substring(at + 1)
        }
        val streams = when (operation) {
            "glm" -> parameters["saveToFile"] == "true"
            "mlm" -> parameters["outputFile"] != null
            else -> parameters["writeToFile"] == "true"
        }
        require(streams) { "association-report-bench replays streamed reports; set the parameters that write them" }
        val registry = TasselOperations.registry
        registry[operation]?.bind(parameters)
        val engine = LocalEngine(registry)
        runBlocking {
            val handle = engine.put(readDataSet(inputs))
            val profile = AssociationProfile(capture = true)
            // On the scan's coroutine, so the run's stages are the writer's, as a replay's are (tassel-6#280).
            withContext(profile + ReportWriting.synchronous) {
                profile.stage(AssociationStage.Analysis) { engine.run(RunRequest(operation, handle, parameters)) }
            }
            val reports = profile.captured
            val written = reports.flatMap { it.files }
            check(written.isNotEmpty()) { "The run streamed no reports" }
            val names = written.map { Paths.get(it).fileName.toString() }
            require(names.toSet().size == names.size) { "The run's files need distinct names: $names" }
            echo(
                "run=analysis total=${seconds(profile.totalSeconds)} rows=${profile.rows} " +
                    "bytes=${profile.reportIo.bytes} spill_bytes=${profile.spillIo.bytes} " +
                    "opens=${profile.files.opens} peak_open=${profile.files.peak} " +
                    "records=${reports.sumOf { it.records }} effects=${reports.sumOf { it.effects }} " +
                    stages(profile),
            )

            val directory = Paths.get(replayDirectory)
            Files.createDirectories(directory)
            val rename = { path: String -> directory.resolve(Paths.get(path).fileName).toString() }
            val timed = ArrayList<Replay>()
            repeat(runs + 1) { iteration ->
                written.forEach { Files.deleteIfExists(Paths.get(rename(it))) }
                System.gc()
                val replay = measure {
                    val stages = AssociationProfile()
                    stages.stage(AssociationStage.Other) { reports.forEach { it.replay(rename, stages) } }
                    stages
                }
                if (iteration > 0) timed += replay
                echo("pass=${if (iteration == 0) "warmup" else "$iteration"} ${replay.line()}")
            }

            val median = timed.sortedBy { it.seconds }[(runs + 1) / 2 - 1]
            val checks = written.map { path ->
                val run = sha256(Paths.get(path))
                val replayed = sha256(Paths.get(rename(path)))
                Triple(path, run, replayed)
            }
            val identical = checks.all { it.second == it.third }
            echo(
                "operation=$operation runs=$runs min=${seconds(timed.minOf { it.seconds })} " +
                    "max=${seconds(timed.maxOf { it.seconds })} median=${seconds(median.seconds)} " +
                    "rows=${median.profile.rows} bytes=${median.profile.reportIo.bytes} " +
                    "spill_bytes=${median.profile.spillIo.bytes} rows_per_s=${rate(median.rowsPerSecond)} " +
                    "mib_per_s=${rate(median.mibPerSecond)} alloc_mib=${mib(median.allocatedBytes)} " +
                    "alloc_per_row=${median.allocatedPerRow} opens=${median.profile.files.opens} " +
                    "peak_open=${median.profile.files.peak} rss_peak_mib=${peakResidentMib()} files=${written.size} " +
                    "identical=$identical",
            )
            for ((path, run, replayed) in checks) {
                echo(
                    "file=${Paths.get(path).fileName} bytes=${Files.size(Paths.get(path))} sha256=$run " +
                        "replay_sha256=$replayed identical=${run == replayed}",
                )
            }
            check(identical) { "A replay wrote other bytes than the run: ${checks.filter { it.second != it.third }}" }
        }
    }

    /** One timed replay and what the JVM says it cost. */
    private class Replay(
        val profile: AssociationProfile,
        val seconds: Double,
        val allocatedBytes: Long,
        val collections: Long,
        val collectionSeconds: Double,
        val heapPeakBytes: Long,
    ) {
        val rowsPerSecond: Double get() = profile.rows / seconds
        val mibPerSecond: Double get() = profile.reportIo.bytes / MIB / seconds

        /** Bytes allocated per row written, to one decimal, or `NA`. */
        val allocatedPerRow: String
            get() {
                if (allocatedBytes < 0 || profile.rows == 0L) return "NA"
                return decimal(allocatedBytes.toDouble() / profile.rows)
            }

        fun line(): String = "wall=${seconds(seconds)} rows=${profile.rows} bytes=${profile.reportIo.bytes} " +
            "rows_per_s=${rate(rowsPerSecond)} mib_per_s=${rate(mibPerSecond)} alloc_mib=${mib(allocatedBytes)} " +
            "alloc_per_row=$allocatedPerRow gc_count=$collections gc_s=${seconds(collectionSeconds)} " +
            "heap_peak_mib=${mib(heapPeakBytes)} spill_bytes=${profile.spillIo.bytes} opens=${profile.files.opens} " +
            "peak_open=${profile.files.peak} ${stages(profile)}"
    }

    /** Runs [replay] on this thread and measures it: the allocation counter is per thread. */
    private suspend fun measure(replay: suspend () -> AssociationProfile): Replay {
        val threads = ManagementFactory.getThreadMXBean() as? com.sun.management.ThreadMXBean
        val collectors = ManagementFactory.getGarbageCollectorMXBeans()
        val heap = ManagementFactory.getMemoryPoolMXBeans().filter { it.type == MemoryType.HEAP }
        heap.forEach { it.resetPeakUsage() }
        val collections = collectors.sumOf { maxOf(it.collectionCount, 0L) }
        val collectionMillis = collectors.sumOf { maxOf(it.collectionTime, 0L) }
        val allocated = threads?.currentThreadAllocatedBytes ?: -1L
        val start = System.nanoTime()
        val profile = replay()
        val seconds = (System.nanoTime() - start) / 1e9
        return Replay(
            profile,
            seconds,
            threads?.let { it.currentThreadAllocatedBytes - allocated } ?: -1L,
            collectors.sumOf { maxOf(it.collectionCount, 0L) } - collections,
            (collectors.sumOf { maxOf(it.collectionTime, 0L) } - collectionMillis) / 1e3,
            heap.sumOf { it.peakUsage?.used ?: 0L },
        )
    }
}

private const val MIB = 1024.0 * 1024.0

/** `label=seconds` for every stage, then the operating system's writes, which overlap the stages. */
private fun stages(profile: AssociationProfile): String = buildString {
    for (stage in AssociationStage.entries) {
        append(stage.label).append('=').append(seconds(profile.seconds(stage))).append(' ')
    }
    append("report_io=").append(seconds(profile.reportIo.seconds))
    append(" spill_io=").append(seconds(profile.spillIo.seconds))
}

private fun decimal(value: Double): String = String.format(Locale.ROOT, "%.1f", value)

private fun rate(value: Double): String = if (value.isFinite()) decimal(value) else "NA"

private fun mib(bytes: Long): String = if (bytes < 0) "NA" else decimal(bytes / MIB)

/** The process's peak resident set in MiB, from Linux's `/proc/self/status`, or `NA` where there is none. */
private fun peakResidentMib(): String {
    val status = Paths.get("/proc/self/status")
    if (!Files.isReadable(status)) return "NA"
    val line = Files.readAllLines(status).firstOrNull { it.startsWith("VmHWM:") } ?: return "NA"
    val kib = line.removePrefix("VmHWM:").trim().removeSuffix("kB").trim().toLongOrNull() ?: return "NA"
    return decimal(kib / 1024.0)
}

private fun sha256(path: Path): String {
    val digest = MessageDigest.getInstance("SHA-256")
    Files.newInputStream(path).use { input ->
        val buffer = ByteArray(1 shl 16)
        while (true) {
            val read = input.read(buffer)
            if (read < 0) break
            digest.update(buffer, 0, read)
        }
    }
    return digest.digest().joinToString("") { "%02x".format(it) }
}
