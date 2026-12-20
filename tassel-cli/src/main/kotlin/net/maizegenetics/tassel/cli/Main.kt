package net.maizegenetics.tassel.cli

import com.github.ajalt.clikt.core.CliktCommand
import com.github.ajalt.clikt.core.Context
import com.github.ajalt.clikt.core.context
import com.github.ajalt.clikt.core.main
import com.github.ajalt.clikt.core.subcommands
import com.github.ajalt.clikt.output.MordantHelpFormatter
import com.github.ajalt.clikt.parameters.options.flag
import com.github.ajalt.clikt.parameters.options.option
import com.github.ajalt.clikt.parameters.options.versionOption
import net.maizegenetics.tassel.tasselVersion

class Tassel : CliktCommand(name = "tassel") {
    private val quiet by option("--quiet", "-q", help = "Only print warnings and errors").flag()
    private val stageProfile by option(
        "--stage-profile",
        help = "Write the time the run spends in each stage (read, analysis, formatting, writing, ...) to PATH " +
            "as tab-separated text, for benchmarks. The results are the same with it",
        metavar = "PATH",
    )

    init {
        context {
            helpFormatter = { MordantHelpFormatter(it, showRequiredTag = true, showDefaultValues = true) }
        }
        versionOption(tasselVersion())
    }

    override fun help(context: Context): String = "TASSEL 6: genotype analysis. Reads HapMap, VCF, and BCF. " +
        "A genotype --output ending in .hmp.txt, .vcf, .vcf.gz, or .bcf selects that format; " +
        "any other name, and standard output, stay HapMap. " +
        "Every analysis subcommand is generated from its operation spec."

    override fun run() {
        CliLog.quiet = quiet
        CliProfile.path = stageProfile
    }
}

/** The root command with every subcommand: one per registered operation (ADR-0002), then `dev`. */
fun tasselCommand(): CliktCommand = Tassel().subcommands(
    operationCommands() + Dev().subcommands(
        Simulate(),
        KinshipBench(),
        BgzfBench(),
        BgzfWriteBench(),
        VcfRegionBench(),
        BcfBench(),
        AssociationBench(),
        AssociationReportBench(),
    ),
)

fun main(args: Array<String>) = tasselCommand().main(args)
