package net.maizegenetics.tassel.association

import kotlinx.coroutines.runBlocking
import kotlinx.io.buffered
import kotlinx.io.files.Path
import kotlinx.io.files.SystemFileSystem
import net.maizegenetics.tassel.dataset.DataSet
import net.maizegenetics.tassel.io.HapMap
import net.maizegenetics.tassel.math.DenseMatrix
import net.maizegenetics.tassel.math.HouseholderQr
import net.maizegenetics.tassel.phenotype.PhenotypeFiles
import java.io.File
import kotlin.random.Random
import kotlin.test.Test

/**
 * The column-norm ablation of PR #220 (commit d110258, "skip pivoting norms in unpivoted Householder QR").
 *
 * `scripts/bench/glm/run-glm-benchmarks.sh qrnorms` copies this file into two temporary worktrees, at a812743 (norms
 * computed and discarded) and d110258 (skipped), where `glm` is still the reference kernel, and runs it in each.
 * Nothing else differs between the two commits' GLM code paths. It times (1) `HouseholderQr.of(pivot = false)` alone on GLM-shaped
 * matrices and (2) the reference kernel on a benchmark dataset, and appends TSV rows to `GLM_QR_ABLATION_OUT`.
 */
class QrNormsAblationTest {
    @Test
    fun ablation() {
        val out = System.getenv("GLM_QR_ABLATION_OUT") ?: return
        val label = System.getenv("GLM_QR_ABLATION_LABEL") ?: "unknown"
        val dataDirs = System.getenv("GLM_QR_ABLATION_DATA").split(',')
        val iterations = System.getenv("GLM_QR_ABLATION_RUNS")?.toInt() ?: 5
        val file = File(out)
        if (!file.exists()) file.writeText("commit\tbenchmark\tshape\titeration\twall_s\n")
        fun row(benchmark: String, shape: String, iteration: Int, seconds: Double) =
            file.appendText("$label\t$benchmark\t$shape\t$iteration\t$seconds\n")

        // (1) The factorization alone: n x p, as a GLM design with the marker block appended.
        val random = Random(7)
        for ((n, p) in listOf(300 to 6, 1000 to 6, 1000 to 15, 1000 to 30, 5000 to 6)) {
            val reps = (2_000_000_000L / (n.toLong() * p * p)).toInt().coerceIn(20, 200_000)
            val matrices = List(16) { DenseMatrix(n, p).also { m -> for (i in m.data.indices) m.data[i] = random.nextDouble() } }
            var sink = 0.0
            repeat(iterations + 1) { run ->
                val start = System.nanoTime()
                for (r in 0 until reps) sink += HouseholderQr.of(matrices[r and 15], pivot = false).rank
                val seconds = (System.nanoTime() - start) / 1e9 / reps
                if (run > 0) row("qr", "${n}x$p", run, seconds)
            }
            check(sink > 0)
        }

        // (2) The reference kernel on a dataset (3 traits, 3 covariates, genotype classes).
        for (dir in dataDirs) {
            val data = runBlocking {
                val genotypes = HapMap.read(SystemFileSystem.source(Path("$dir/geno.hmp.txt")).buffered())
                val phenotype = PhenotypeFiles.read(SystemFileSystem.source(Path("$dir/pheno.txt")).buffered()).table
                AssociationData.of(DataSet.of(genotypes, phenotype), AssociationSpec(traits = listOf("y1", "y2", "y3"), covariates = listOf("Q1", "Q2", "E3")))
            }
            val discard = object : AssociationSink {
                override suspend fun accept(chunk: AssociationChunk) = Unit
            }
            repeat(iterations + 1) { run ->
                System.gc()
                val start = System.nanoTime()
                runBlocking { glm(data, GenotypeMarkerSource.of(data.data), GlmOptions(), discard) }
                val seconds = (System.nanoTime() - start) / 1e9
                if (run > 0) row("glm-reference", File(dir).name, run, seconds)
            }
        }
    }
}
