package net.maizegenetics.tassel.association.bench

import kotlin.system.exitProcess

/**
 * Entry point of the GLM benchmark spike: `generate`, `t6-kernel`, `t6-e2e`, `t6-dump`, `hp-refit`, `fast-scaling`,
 * `env`. Each is a separate process so the driver script can give it the same JVM flags as TASSEL 5 and measure its
 * peak RSS.
 */
fun main(args: Array<String>) {
    require(args.isNotEmpty()) { "usage: <command> [--option value ...]" }
    val options = parseArgs(args.drop(1).toTypedArray())
    when (args[0]) {
        "generate" -> generateMain(options)
        "t6-kernel" -> t6KernelMain(options)
        "t6-e2e" -> t6EndToEndMain(options)
        "t6-dump" -> t6DumpMain(options)
        "hp-refit" -> highPrecisionMain(options)
        "fast-scaling" -> fastScalingMain(options)
        "env" -> environmentFacts().forEach { (k, v) -> println("$k\t$v") }
        else -> {
            System.err.println("unknown command ${args[0]}")
            exitProcess(2)
        }
    }
    exitProcess(0)
}
