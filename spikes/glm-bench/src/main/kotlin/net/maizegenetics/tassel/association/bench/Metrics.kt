package net.maizegenetics.tassel.association.bench

import java.io.File
import java.lang.management.ManagementFactory
import java.lang.management.MemoryType

/**
 * What one timed run cost the JVM, read from the platform MX beans: wall and process CPU time, garbage collection
 * count and time, bytes allocated by every thread, and the peak heap occupancy (pool peaks are reset before the run, so
 * this is the run's own high-water mark, summed over heap pools as each pool reached it).
 */
class RunCost(
    val wallSeconds: Double,
    val cpuSeconds: Double,
    val gcSeconds: Double,
    val gcCount: Long,
    val allocatedBytes: Long,
    val heapPeakBytes: Long,
) {
    /** Busy cores on average over the run: process CPU time over wall time. */
    val cpuUtilization: Double get() = cpuSeconds / wallSeconds
}

object Metrics {
    private val os = ManagementFactory.getOperatingSystemMXBean() as com.sun.management.OperatingSystemMXBean
    private val threads = ManagementFactory.getThreadMXBean() as com.sun.management.ThreadMXBean
    private val gcs = ManagementFactory.getGarbageCollectorMXBeans()
    private val heapPools = ManagementFactory.getMemoryPoolMXBeans().filter { it.type == MemoryType.HEAP }

    init {
        if (threads.isThreadAllocatedMemorySupported) threads.isThreadAllocatedMemoryEnabled = true
    }

    private fun gcTime() = gcs.sumOf { it.collectionTime.coerceAtLeast(0) }

    private fun gcCount() = gcs.sumOf { it.collectionCount.coerceAtLeast(0) }

    /** Runs [block] once and measures it. Collects garbage first so runs start from the same heap. */
    inline fun <T> measure(block: () -> T): Pair<T, RunCost> {
        System.gc()
        val start = begin()
        val value = block()
        return value to end(start)
    }

    class Start(val wall: Long, val cpu: Long, val gcTime: Long, val gcCount: Long, val allocated: Long)

    fun begin(): Start {
        heapPools.forEach { it.resetPeakUsage() }
        return Start(System.nanoTime(), os.processCpuTime, gcTime(), gcCount(), threads.totalThreadAllocatedBytes)
    }

    fun end(start: Start): RunCost {
        val wall = System.nanoTime() - start.wall
        return RunCost(
            wallSeconds = wall / 1e9,
            cpuSeconds = (os.processCpuTime - start.cpu) / 1e9,
            gcSeconds = (gcTime() - start.gcTime) / 1e3,
            gcCount = gcCount() - start.gcCount,
            allocatedBytes = threads.totalThreadAllocatedBytes - start.allocated,
            heapPeakBytes = heapPools.sumOf { it.peakUsage.used },
        )
    }
}

/** Appends rows to a TSV, writing [columns] as the header when the file is new or empty. */
class TsvOut(private val file: File, private val columns: List<String>) {
    init {
        file.parentFile?.mkdirs()
        if (!file.exists() || file.length() == 0L) file.writeText(columns.joinToString("\t") + "\n")
    }

    fun row(values: Map<String, Any?>) {
        val unknown = values.keys - columns.toSet()
        require(unknown.isEmpty()) { "unknown columns: $unknown" }
        file.appendText(columns.joinToString("\t") { format(values[it]) } + "\n")
    }

    private fun format(value: Any?): String = when (value) {
        null -> "NA"
        is Double -> if (value.isNaN()) "NA" else value.toString()
        is Float -> format(value.toDouble())
        else -> value.toString().replace('\t', ' ')
    }
}

/** Host and JVM facts recorded with every result file. */
fun environmentFacts(): Map<String, String> {
    val runtime = Runtime.getRuntime()
    val os = ManagementFactory.getOperatingSystemMXBean()
    val args = ManagementFactory.getRuntimeMXBean().inputArguments.filter { it.startsWith("-X") }
    return linkedMapOf(
        "java.version" to System.getProperty("java.runtime.version"),
        "java.vendor" to System.getProperty("java.vendor"),
        "vm" to System.getProperty("java.vm.name"),
        "os" to "${os.name} ${os.version} ${os.arch}",
        "cpus" to "${runtime.availableProcessors()}",
        "maxHeap" to "${runtime.maxMemory()}",
        "jvmArgs" to args.joinToString(" "),
        "gc" to ManagementFactory.getGarbageCollectorMXBeans().joinToString(",") { it.name },
    )
}

/** `--key value` and bare `--flag` arguments. */
fun parseArgs(args: Array<String>): Map<String, String> {
    val map = LinkedHashMap<String, String>()
    var i = 0
    while (i < args.size) {
        val key = args[i]
        require(key.startsWith("--")) { "expected --option, found '$key'" }
        if (i + 1 < args.size && !args[i + 1].startsWith("--")) {
            map[key.removePrefix("--")] = args[i + 1]
            i += 2
        } else {
            map[key.removePrefix("--")] = "true"
            i += 1
        }
    }
    return map
}
