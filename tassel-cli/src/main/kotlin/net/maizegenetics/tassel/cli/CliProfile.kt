package net.maizegenetics.tassel.cli

import net.maizegenetics.tassel.association.AssociationProfile
import net.maizegenetics.tassel.association.AssociationStage
import net.maizegenetics.tassel.association.ReportWriting
import java.nio.file.Files
import java.nio.file.Paths
import kotlin.coroutines.CoroutineContext
import kotlin.coroutines.EmptyCoroutineContext

/**
 * The root command's `--stage-profile` (tassel-6#276): where a subcommand writes the time it spent in each stage, for
 * benchmarks. Off by default, and a run with it writes the same results.
 */
object CliProfile {
    /** Set by the root command; null leaves profiling off. */
    var path: String? = null

    /** A profile already in [AssociationStage.Other], the subcommand's own time, or null when profiling is off. */
    fun start(): AssociationProfile? = path?.let { AssociationProfile().apply { enter(AssociationStage.Other) } }

    /** Leaves [AssociationStage.Other] and writes [profile] to [path] as [AssociationProfile.writeTsv] lays it out. */
    fun finish(profile: AssociationProfile?) {
        if (profile == null) return
        profile.exit()
        val target = Paths.get(checkNotNull(path))
        target.toAbsolutePath().parent?.let { Files.createDirectories(it) }
        Files.writeString(target, buildString { profile.writeTsv(this) })
    }
}

/**
 * The root command's `--report-writer` (tassel-6#280): how an association run writes its streamed reports, for
 * benchmarks. The reports are the same either way; without it, each analysis writes them its own default way.
 */
object CliReportWriting {
    /** Set by the root command; null leaves each analysis to its default. */
    var writing: ReportWriting? = null

    /** What carries [writing] to the operation through the engine's context, as the profile is carried. */
    val context: CoroutineContext get() = writing ?: EmptyCoroutineContext
}
