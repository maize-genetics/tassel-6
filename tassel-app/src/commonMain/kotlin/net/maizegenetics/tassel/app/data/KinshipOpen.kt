package net.maizegenetics.tassel.app.data

import net.maizegenetics.tassel.distance.DistanceMatrices
import net.maizegenetics.tassel.distance.DistanceMatrix
import net.maizegenetics.tassel.ops.ProgressReporter

/** The kinship bundled with the tutorial: TASSEL 5's MLM tutorial matrix, opened after the phenotypes. */
const val TUTORIAL_KINSHIP_FILE_NAME: String = "mdp_kinship.txt"

/** What a file the user picked holds, from its first lines and never its name. */
internal enum class FileContent { Genotype, Phenotype, Matrix }

/**
 * What [head], the start of a file ([truncated] when the file goes on past it), holds: a phenotype starts with a tag
 * ([startsWithPhenotypeTag]), a square matrix such as a kinship is laid out as [looksLikeSquareMatrix] says, and
 * anything else is left to the genotype readers, which report their own errors. This is `tassel-cli`'s `sniffInput` on
 * bytes instead of a path.
 */
internal fun fileContent(head: ByteArray, truncated: Boolean): FileContent = when {
    startsWithPhenotypeTag(head) -> FileContent.Phenotype
    looksLikeSquareMatrix(head.decodeToString().removePrefix("\uFEFF"), truncated) -> FileContent.Matrix
    else -> FileContent.Genotype
}

/** What this file holds ([fileContent]). A compressed or index file is a genotype file without being read. */
internal suspend fun GenotypeFile.kind(): FileContent =
    head()?.let { (bytes, truncated) -> fileContent(bytes, truncated) } ?: FileContent.Genotype

/**
 * Whether [head] is laid out as TASSEL's square-matrix text, which [DistanceMatrices.read] reads: after blank lines and
 * `##` annotation lines, a line holding only a whole number (the taxa), then, when that number is not 0 and the next
 * line is in [head], a taxon name followed by numbers. Only that first row is checked, and of a row that [head] cuts
 * off only its whole cells; the reader names a line with the wrong number of cells. No genotype format starts with a
 * bare number, so a kinship is never read as genotypes.
 *
 * The same rule as `tassel-cli`'s `looksLikeSquareMatrix`, so a file opens as the same kind in both.
 */
internal fun looksLikeSquareMatrix(head: String, truncated: Boolean): Boolean {
    val lines = head.lines()
    // The last line is cut off when the file goes on past the head.
    val lastComplete = if (truncated) lines.size - 2 else lines.size - 1
    var index = lines.indexOfFirst { line -> line.isNotBlank() && !line.trim().startsWith("##") }
    if (index < 0 || index > lastComplete) return false
    val count = lines[index].trim().toIntOrNull() ?: return false
    if (count < 0) return false
    if (count == 0) return true
    do {
        index++
    } while (index < lines.size && lines[index].isBlank())
    if (index >= lines.size) return true
    val cells = lines[index].trim().split(WHITESPACE)
    val numbers = if (index > lastComplete) cells.drop(1).dropLast(1) else cells.drop(1)
    if (index <= lastComplete && numbers.isEmpty()) return false
    return numbers.all { it.toDoubleOrNull() != null }
}

private val WHITESPACE = Regex("\\s+")

/**
 * Reads this file through [DistanceMatrices.read] with its default checks: a repeated taxon or an asymmetric matrix is
 * an error naming the line, as on the command line.
 *
 * @see net.maizegenetics.taxa.distance.ReadDistanceMatrix.readDistanceMatrix
 */
suspend fun GenotypeFile.readKinship(progress: ProgressReporter = ProgressReporter.None): DistanceMatrix =
    open().use { DistanceMatrices.read(it, progress = progress) }
