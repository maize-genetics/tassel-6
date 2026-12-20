package net.maizegenetics.tassel.cli

import net.maizegenetics.tassel.association.AssociationProfile
import net.maizegenetics.tassel.association.AssociationStage
import java.nio.file.Files
import java.nio.file.Paths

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
