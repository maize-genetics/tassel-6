package net.maizegenetics.tassel.association.bench

import kotlinx.coroutines.Dispatchers
import kotlinx.coroutines.runBlocking
import net.maizegenetics.tassel.association.AssociationChunk
import net.maizegenetics.tassel.association.AssociationData
import net.maizegenetics.tassel.association.AssociationSink
import net.maizegenetics.tassel.association.AssociationSpec
import net.maizegenetics.tassel.association.GenotypeMarkerSource
import net.maizegenetics.tassel.association.GlmOptions
import net.maizegenetics.tassel.association.MarkerEncoding
import net.maizegenetics.tassel.association.MarkerOptions
import net.maizegenetics.tassel.association.glm
import net.maizegenetics.tassel.association.glmReference
import net.maizegenetics.tassel.dataset.DataSet
import java.io.File
import java.math.BigDecimal
import java.math.MathContext

/** Writes every record and effect of a TASSEL 6 variant with full-precision doubles, for the accuracy comparison. */
private class DumpSink(records: File, effects: File) : AssociationSink {
    private val r = records.bufferedWriter()
    private val e = effects.bufferedWriter()

    init {
        r.write(
            "trait\tmarker\ttest\tstatus\tobs\tF\tdf\terror_df\tp\tlog10p\trsq\tmarker_ms\terror_ms\tmodel_df\t" +
                "model_ms\teffect\tse\n",
        )
        e.write("trait\tmarker\tallele\tobs\testimate\tse\n")
    }

    override suspend fun accept(chunk: AssociationChunk) {
        for (x in chunk.records) {
            r.write(
                listOf(
                    x.trait, x.marker, x.test.name, x.status.name, x.observations, x.statistic, x.numeratorDf,
                    x.denominatorDf, x.p, x.log10P, x.rSquared, x.markerMeanSquare, x.errorMeanSquare, x.modelDf,
                    x.modelMeanSquare, x.effect, x.standardError,
                ).joinToString("\t") + "\n",
            )
        }
        for (x in chunk.effects) {
            e.write(
                listOf(x.trait, x.marker, x.allele, x.observations, x.estimate, x.standardError).joinToString("\t") +
                    "\n",
            )
        }
    }

    fun close() {
        r.close()
        e.close()
    }
}

/** `t6-dump --data DIR --variant t6-ref|t6-fast[@N] [--encoding genotype|additive] --prefix PATH`. */
fun t6DumpMain(args: Map<String, String>) {
    val dir = File(args.getValue("data"))
    val loaded = readInputs(dir)
    val traits = traitNames(loaded.phenotype, args["traits"]?.toInt() ?: 3)
    val covariates = covariateNames(loaded.phenotype, args["covariates"]?.toInt() ?: 3)
    val encoding = MarkerEncoding.valueOf(args["encoding"] ?: "genotype")
    val variant = T6Variant.parse(args["variant"] ?: "t6-fast")
    val data = runBlocking {
        AssociationData.of(
            DataSet.of(loaded.genotypes, loaded.phenotype),
            AssociationSpec(traits = traits, covariates = covariates),
        )
    }
    val options = GlmOptions(marker = MarkerOptions(encoding = encoding))
    val prefix = args.getValue("prefix")
    val sink = DumpSink(File("$prefix.records.tsv"), File("$prefix.effects.tsv"))
    runBlocking(Dispatchers.Default) {
        if (variant.reference) {
            glmReference(data, GenotypeMarkerSource.of(data.data), options, sink)
        } else {
            glm(
                data,
                GenotypeMarkerSource.of(data.data),
                options,
                sink,
                workers = variant.workers,
                tuning = variant.tuning,
            )
        }
    }
    sink.close()
}

// --- High-precision reference -------------------------------------------------------------------------------------

/**
 * An independent refit in 100-digit decimal arithmetic, for the markers where double-precision implementations
 * disagree. It shares no code with TASSEL 5 or TASSEL 6 beyond reading the same files: genotypes are parsed here from the
 * one-letter HapMap, phenotypes from the `<Phenotype>` file, each value taken as the exact binary double it parses to
 * (the float every tool stores).
 *
 * For each (trait, marker): the observations with the trait, every covariate, and a call; `X = [1 | covariates | M]`
 * where `M` is the genotype classes as treatment dummies (classes ordered `A C G T` then others by character, the last
 * the reference, as TASSEL does) or the count of the site's second allele (`additive`). `X'X`, `X'y`, and `y'y` are
 * formed exactly, then eliminated in order (an LDL' of the augmented matrix, which is the sweep in exact arithmetic):
 * the residual after the base columns is RSS0 and after every column RSS1, so the marker sum of squares is
 * `RSS0 - RSS1` with no cancellation that matters at 100 digits. A column whose remaining pivot is below `1e-40` of its
 * diagonal is aliased (exact rank, not a tolerance). Effects come from back-substitution, aliased columns at zero.
 */
fun highPrecisionMain(args: Map<String, String>) {
    val dir = File(args.getValue("data"))
    val traitsWanted = args["traits"]?.toInt() ?: 3
    val covariatesWanted = args["covariates"]?.toInt() ?: 3
    val additive = (args["encoding"] ?: "genotype") == "additive"
    val markerFilter: Set<String>? = args["markers"]?.let {
        File(it).readLines().map { l -> l.trim() }.filter { l -> l.isNotEmpty() }.toSet()
    }
    val mc = MathContext(100)

    // Phenotypes.
    val phenoLines = File(dir, "pheno.txt").readLines()
    val names = phenoLines[2].split('\t')
    val traitColumns = names.withIndex().filter { it.value.matches(Regex("y\\d+")) }.take(traitsWanted)
    val covariateColumns = names.withIndex().filter { it.value.matches(Regex("(Q|E)\\d+")) }.take(covariatesWanted)
    val rows = phenoLines.drop(3).filter { it.isNotBlank() }.map { it.split('\t') }
    val taxonIndex = rows.withIndex().associate { it.value[0] to it.index }

    // The exact binary value every tool holds: TASSEL 5 and 6 parse the cell as a float, R as a double, and the file
    // was written so the two are the same number. BigDecimal(String) would instead take the shortest decimal that
    // rounds to it, which differs by about 1e-17 relative and breaks exact relations such as E91 = 2 * E3.
    fun value(cell: String): BigDecimal? = if (cell == "NaN" || cell == "NA") null else BigDecimal(cell.toDouble())
    val traitValues = traitColumns.map { c -> rows.map { value(it[c.index]) } }
    val covariateValues = covariateColumns.map { c -> rows.map { value(it[c.index]) } }

    val out = File(args.getValue("out")).bufferedWriter()
    out.write("trait\tmarker\tobs\tdf\terror_df\tmarker_ss\terror_ss\ttotal_ss\tF\trsq\trank_base\teffects\tse_last\n")
    File(dir, "geno.hmp.txt").bufferedReader().use { reader ->
        val header = reader.readLine().split('\t')
        val taxa = header.drop(11)
        val phenoRow = IntArray(taxa.size) { taxonIndex[taxa[it]] ?: -1 }
        while (true) {
            val line = reader.readLine() ?: break
            val cells = line.split('\t')
            val marker = cells[0]
            if (markerFilter != null && marker !in markerFilter) continue
            val alleles = cells[1].split('/')
            val calls = CharArray(taxa.size) { cells[11 + it][0] }
            traitColumns.forEachIndexed { t, trait ->
                val kept = ArrayList<Int>()
                for (g in taxa.indices) {
                    val r = phenoRow[g]
                    if (r < 0 || calls[g] == 'N') continue
                    if (traitValues[t][r] == null || covariateValues.any { it[r] == null }) continue
                    kept += g
                }
                val result =
                    refit(kept, calls, alleles, additive, {
                        traitValues[t][phenoRow[it]]!!
                    }, covariateValues.map { c -> { g: Int -> c[phenoRow[g]]!! } }, mc)
                out.write("${trait.value}\t$marker\t${kept.size}\t${result.joinToString("\t")}\n")
            }
        }
    }
    out.close()
}

private fun classOrder(label: Char): Pair<Int, Char> = when (label) {
    'A' -> 0 to label
    'C' -> 1 to label
    'G' -> 2 to label
    'T' -> 3 to label
    else -> 4 to label
}

private fun refit(
    kept: List<Int>,
    calls: CharArray,
    alleles: List<String>,
    additive: Boolean,
    y: (Int) -> BigDecimal,
    covariates: List<(Int) -> BigDecimal>,
    mc: MathContext,
): List<String> {
    val n = kept.size
    // Columns: intercept, covariates, then marker columns.
    val columns = ArrayList<(Int) -> BigDecimal>()
    columns += { _ -> BigDecimal.ONE }
    columns += covariates
    val base = columns.size
    val classes = kept.map {
        calls[it]
    }.distinct().sortedWith(compareBy({ classOrder(it).first }, { classOrder(it).second }))
    if (additive) {
        val second = alleles.getOrNull(1)?.get(0)
        columns += { g ->
            val c = calls[g]
            when {
                c == second -> BigDecimal(2)
                c == alleles[0][0] -> BigDecimal.ZERO
                else -> BigDecimal.ONE
            }
        }
    } else {
        for (level in classes.dropLast(1)) {
            columns +=
                { g -> if (calls[g] == level) BigDecimal.ONE else BigDecimal.ZERO }
        }
    }
    val p = columns.size
    // Augmented normal equations, exact: [X'X X'y; y'X y'y].
    val m = p + 1
    val a = Array(m) { Array<BigDecimal>(m) { BigDecimal.ZERO } }
    val xs = Array(p) { j -> Array(n) { columns[j](kept[it]) } }
    val ys = Array(n) { y(kept[it]) }
    for (i in 0 until p) {
        for (j in i until p) {
            var s = BigDecimal.ZERO
            for (k in 0 until n) s = s.add(xs[i][k].multiply(xs[j][k]))
            a[i][j] = s
            a[j][i] = s
        }
        var s = BigDecimal.ZERO
        for (k in 0 until n) s = s.add(xs[i][k].multiply(ys[k]))
        a[i][p] = s
        a[p][i] = s
    }
    var yy = BigDecimal.ZERO
    var ySum = BigDecimal.ZERO
    for (k in 0 until n) {
        yy = yy.add(ys[k].multiply(ys[k]))
        ySum = ySum.add(ys[k])
    }
    a[p][p] = yy
    val totalSs = if (n == 0) BigDecimal.ZERO else yy.subtract(ySum.multiply(ySum).divide(BigDecimal(n), mc), mc)

    // Gaussian elimination in column order (symmetric, no pivoting): the sweep, exactly.
    val diag = Array(p) { a[it][it] }
    val aliased = BooleanArray(p)
    val threshold = BigDecimal("1e-40")
    var rss0 = yy
    for (k in 0 until p) {
        if (k == base) rss0 = a[p][p]
        val pivot = a[k][k]
        if (pivot.signum() <= 0 || pivot.compareTo(diag[k].abs().multiply(threshold)) <= 0) {
            aliased[k] = true
            continue
        }
        for (i in k + 1 until m) {
            if (a[i][k].signum() == 0) continue
            val factor = a[i][k].divide(pivot, mc)
            for (j in k + 1 until m) a[i][j] = a[i][j].subtract(factor.multiply(a[k][j], mc), mc)
        }
    }
    if (base == p) rss0 = a[p][p]
    val rss1 = a[p][p]
    val rankBase = (0 until base).count { !aliased[it] }
    val rankMarker = (base until p).count { !aliased[it] }
    val dfError = n - rankBase - rankMarker
    val markerSs = rss0.subtract(rss1, mc)
    val f = if (rankMarker == 0 || dfError <= 0) {
        "NaN"
    } else {
        markerSs.divide(
            BigDecimal(rankMarker),
            mc,
        ).divide(rss1.divide(BigDecimal(dfError), mc), mc).toDouble().toString()
    }
    val rsq = if (totalSs.signum() == 0) "NaN" else markerSs.divide(totalSs, mc).toDouble().toString()

    // Back-substitution for the coefficients (aliased columns at zero). Row k of the eliminated matrix holds
    // U[k][j] for j > k and the right-hand side in column p.
    val beta = Array(p) { BigDecimal.ZERO }
    for (k in p - 1 downTo 0) {
        if (aliased[k]) continue
        var s = a[k][p]
        for (j in k + 1 until p) if (!aliased[j]) s = s.subtract(a[k][j].multiply(beta[j], mc), mc)
        beta[k] = s.divide(a[k][k], mc)
    }
    // The last column's coefficient variance is sigma^2 / (its final pivot): (X'X)^-1 at the last diagonal.
    val last = p - 1
    val seLast = if (aliased[last] || dfError <= 0 || last < base) {
        "NaN"
    } else {
        rss1.divide(BigDecimal(dfError), mc).divide(a[last][last], mc).sqrt(mc).toDouble().toString()
    }
    val effects = if (additive) {
        beta[p - 1].toDouble().toString()
    } else {
        classes.mapIndexed { i, c ->
            "$c=" + (
                if (i <
                    classes.size - 1
                ) {
                    beta[base + i].toDouble()
                } else {
                    0.0
                }
                )
        }.joinToString(",")
    }
    return listOf(
        "$rankMarker",
        "$dfError",
        markerSs.toDouble().toString(),
        rss1.toDouble().toString(),
        totalSs.toDouble().toString(),
        f,
        rsq,
        "$rankBase",
        effects,
        seLast,
    )
}
