import java.io.BufferedWriter;
import java.io.File;
import java.io.FileWriter;
import java.io.IOException;
import java.io.PrintStream;
import java.lang.management.GarbageCollectorMXBean;
import java.lang.management.ManagementFactory;
import java.lang.management.MemoryPoolMXBean;
import java.lang.management.MemoryType;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

import net.maizegenetics.analysis.association.FastMultithreadedAssociationPlugin;
import net.maizegenetics.analysis.association.FixedEffectLMPlugin;
import net.maizegenetics.dna.snp.GenotypeTable;
import net.maizegenetics.dna.snp.ImportUtils;
import net.maizegenetics.phenotype.GenotypePhenotype;
import net.maizegenetics.phenotype.GenotypePhenotypeBuilder;
import net.maizegenetics.phenotype.Phenotype;
import net.maizegenetics.phenotype.PhenotypeBuilder;
import net.maizegenetics.plugindef.DataSet;
import net.maizegenetics.plugindef.Datum;
import net.maizegenetics.prefs.TasselPrefs;
import net.maizegenetics.util.TableReport;
import net.maizegenetics.util.TableReportUtils;

/**
 * TASSEL 5 side of the GLM benchmark (spikes/glm-bench). Compiled by scripts/bench/glm/run-glm-benchmarks.sh with
 * {@code javac --release 21 -cp sTASSEL.jar}; it is not part of the Gradle build.
 *
 * <p>Implementations:
 * <ul>
 *   <li>{@code t5-glm}: {@code FixedEffectLMPlugin.processData} with the defaults ({@code DiscreteSitesFELM}: genotype
 *   classes as a factor, G2 sweep, plus the additive model behind add_F and dom_F), in-memory TableReports.</li>
 *   <li>{@code t5-fast@N}: {@code FastMultithreadedAssociationPlugin} with {@code maxp 1.0} (kernel mode takes
 *   {@code --maxp}) and {@code maxThreads N} (N - 1 site testers, at least one; one report writer).</li>
 * </ul>
 *
 * <p>Modes: {@code kernel} (inputs read once, untimed; the plugin timed warm-up + measured runs), {@code e2e} (one run
 * from files to the exported reports, stage by stage, as {@code -export} writes them), {@code dump} (full-precision
 * statistics for the accuracy study).
 */
public class Tassel5Bench {

    public static void main(String[] args) throws Exception {
        Map<String, String> a = parse(args);
        TasselPrefs.setPersistPreferences(false);
        String mode = a.get("mode");
        switch (mode) {
            case "kernel": kernel(a); break;
            case "e2e": endToEnd(a); break;
            case "dump": dump(a); break;
            default: throw new IllegalArgumentException("mode: kernel, e2e, or dump");
        }
        System.exit(0);
    }

    // --- inputs ------------------------------------------------------------------------------------------------------

    static final class Inputs {
        GenotypeTable genotypes;
        Phenotype phenotype;
        double readGenotypeSeconds;
        double readPhenotypeSeconds;
    }

    static Inputs read(File dir, int traits, int covariates) {
        Inputs in = new Inputs();
        long t0 = System.nanoTime();
        in.genotypes = ImportUtils.readFromHapmap(new File(dir, "geno.hmp.txt").getPath());
        long t1 = System.nanoTime();
        Phenotype all = new PhenotypeBuilder().fromFile(new File(dir, "pheno.txt").getPath()).build().get(0);
        in.phenotype = select(all, traits, covariates);
        long t2 = System.nanoTime();
        in.readGenotypeSeconds = (t1 - t0) / 1e9;
        in.readPhenotypeSeconds = (t2 - t1) / 1e9;
        return in;
    }

    /** The taxa, the first {@code traits} traits (y1, y2, ...) and the first {@code covariates} covariates. */
    static Phenotype select(Phenotype p, int traits, int covariates) {
        List<Integer> keep = new ArrayList<>();
        int t = 0;
        int c = 0;
        for (int i = 0; i < p.numberOfAttributes(); i++) {
            String name = p.attributeName(i);
            if (name.matches("y\\d+")) {
                if (t++ < traits) keep.add(i);
            } else if (name.matches("(Q|E)\\d+")) {
                if (c++ < covariates) keep.add(i);
            } else {
                keep.add(i);
            }
        }
        if (t < traits || c < covariates) {
            throw new IllegalArgumentException("asked for " + traits + " traits and " + covariates + " covariates; file has " + t + " and " + c);
        }
        int[] indices = keep.stream().mapToInt(Integer::intValue).toArray();
        return new PhenotypeBuilder().fromPhenotype(p).keepAttributes(indices).build().get(0);
    }

    static DataSet join(Inputs in) {
        GenotypePhenotype gp = new GenotypePhenotypeBuilder().genotype(in.genotypes).phenotype(in.phenotype).intersect().build();
        return new DataSet(new Datum("bench", gp, null), null);
    }

    // --- implementations ---------------------------------------------------------------------------------------------

    /** FastAssociation's MaxPValue in kernel mode ({@code --maxp}, default 1: every test is a row). */
    static double fastMaxP = 1.0;

    static DataSet run(String impl, DataSet input) {
        String id = impl.contains("@") ? impl.substring(0, impl.indexOf('@')) : impl;
        int threads = impl.contains("@") ? Integer.parseInt(impl.substring(impl.indexOf('@') + 1)) : 1;
        switch (id) {
            case "t5-glm":
                return new FixedEffectLMPlugin(null, false).maxPvalue(1.0).minClassSize(0).biallelicOnly(false)
                        .appendAddDom(false).processData(input);
            case "t5-fast":
                // maxThreads N runs max(N, 2) - 1 testers; t5-fast@1 is one tester (maxThreads 2).
                int maxThreads = Math.max(threads + 1, 2);
                PrintStream out = System.out;
                System.setOut(new PrintStream(PrintStream.nullOutputStream()));  // its debug printf
                try {
                    return new FastMultithreadedAssociationPlugin(null, false).maxp(fastMaxP).maxThreads(maxThreads)
                            .saveAsFile(false).processData(input);
                } finally {
                    System.setOut(out);
                }
            default:
                throw new IllegalArgumentException("unknown TASSEL 5 implementation " + impl);
        }
    }

    static int workers(String impl) {
        return impl.contains("@") ? Integer.parseInt(impl.substring(impl.indexOf('@') + 1)) : 1;
    }

    static String base(String impl) {
        return impl.contains("@") ? impl.substring(0, impl.indexOf('@')) : impl;
    }

    /** Tested and skipped (trait, marker) pairs: GLM rows with marker_df > 0, and the rest; Fast rows are all tested. */
    static long[] counts(String impl, DataSet output) {
        TableReport stats = (TableReport) output.getData(0).getData();
        if (base(impl).equals("t5-fast")) return new long[] {stats.getRowCount(), 0};
        int dfColumn = column(stats, "marker_df");
        long ok = 0;
        long skipped = 0;
        for (long r = 0; r < stats.getRowCount(); r++) {
            Object df = stats.getValueAt(r, dfColumn);
            if (df instanceof Number && ((Number) df).doubleValue() > 0) ok++; else skipped++;
        }
        return new long[] {ok, skipped};
    }

    static int column(TableReport table, String name) {
        Object[] names = table.getTableColumnNames();
        for (int i = 0; i < names.length; i++) if (names[i].toString().equals(name)) return i;
        throw new IllegalArgumentException("no column " + name);
    }

    // --- metrics -----------------------------------------------------------------------------------------------------

    static final com.sun.management.OperatingSystemMXBean OS =
            (com.sun.management.OperatingSystemMXBean) ManagementFactory.getOperatingSystemMXBean();
    static final com.sun.management.ThreadMXBean THREADS =
            (com.sun.management.ThreadMXBean) ManagementFactory.getThreadMXBean();

    static final class Cost {
        double wall, cpu, gc;
        long gcCount, allocated, heapPeak;
    }

    static long gcTime() {
        long sum = 0;
        for (GarbageCollectorMXBean b : ManagementFactory.getGarbageCollectorMXBeans()) sum += Math.max(0, b.getCollectionTime());
        return sum;
    }

    static long gcCount() {
        long sum = 0;
        for (GarbageCollectorMXBean b : ManagementFactory.getGarbageCollectorMXBeans()) sum += Math.max(0, b.getCollectionCount());
        return sum;
    }

    interface Work<T> { T run() throws Exception; }

    static <T> T measure(Work<T> work, Cost cost) throws Exception {
        System.gc();
        List<MemoryPoolMXBean> heap = new ArrayList<>();
        for (MemoryPoolMXBean p : ManagementFactory.getMemoryPoolMXBeans()) if (p.getType() == MemoryType.HEAP) heap.add(p);
        for (MemoryPoolMXBean p : heap) p.resetPeakUsage();
        if (THREADS.isThreadAllocatedMemorySupported()) THREADS.setThreadAllocatedMemoryEnabled(true);
        long wall = System.nanoTime();
        long cpu = OS.getProcessCpuTime();
        long gc = gcTime();
        long gcN = gcCount();
        long alloc = THREADS.getTotalThreadAllocatedBytes();
        T value = work.run();
        cost.wall = (System.nanoTime() - wall) / 1e9;
        cost.cpu = (OS.getProcessCpuTime() - cpu) / 1e9;
        cost.gc = (gcTime() - gc) / 1e3;
        cost.gcCount = gcCount() - gcN;
        cost.allocated = THREADS.getTotalThreadAllocatedBytes() - alloc;
        long peak = 0;
        for (MemoryPoolMXBean p : heap) peak += p.getPeakUsage().getUsed();
        cost.heapPeak = peak;
        return value;
    }

    // --- modes -------------------------------------------------------------------------------------------------------

    static final String[] KERNEL_COLUMNS = {
        "suite", "dataset", "taxa", "markers", "impl", "variant", "workers", "traits", "covariates", "encoding", "sink",
        "phase", "iteration", "wall_s", "cpu_s", "cpu_util", "gc_s", "gc_count", "alloc_bytes", "heap_peak_bytes",
        "fits_attempted", "fits_ok", "fits_skipped", "fits_per_s", "path_full", "path_indicators", "path_pattern_hit",
        "path_pattern_miss",
    };

    static void kernel(Map<String, String> a) throws Exception {
        File dir = new File(a.get("data"));
        int traits = Integer.parseInt(a.getOrDefault("traits", "3"));
        int covariates = Integer.parseInt(a.getOrDefault("covariates", "3"));
        int warmup = Integer.parseInt(a.getOrDefault("warmup", "1"));
        int iterations = Integer.parseInt(a.getOrDefault("iterations", "5"));
        double budget = Double.parseDouble(a.getOrDefault("budget", "0"));
        fastMaxP = Double.parseDouble(a.getOrDefault("maxp", "1"));
        Inputs in = read(dir, traits, covariates);
        DataSet input = join(in);
        int taxa = in.genotypes.numberOfTaxa();
        int markers = in.genotypes.numberOfSites();
        System.err.printf("t5-kernel %s: %d taxa x %d markers, read in %.1f s%n", dir.getName(), taxa, markers, in.readGenotypeSeconds);
        for (String impl : a.get("variants").split(",")) {
            impl = impl.trim();
            int planned = iterations;
            for (int run = 0; run < warmup + planned; run++) {
                Cost cost = new Cost();
                final String chosen = impl;
                DataSet output = measure(() -> run(chosen, input), cost);
                long[] counts = counts(impl, output);
                long fits = (long) traits * markers;
                Map<String, Object> row = new LinkedHashMap<>();
                row.put("suite", a.get("suite"));
                row.put("dataset", a.getOrDefault("dataset", dir.getName()));
                row.put("taxa", taxa);
                row.put("markers", markers);
                row.put("impl", base(impl));
                row.put("variant", impl);
                row.put("workers", workers(impl));
                row.put("traits", traits);
                row.put("covariates", covariates);
                row.put("encoding", base(impl).equals("t5-fast") ? "majorDosageImputed" : "genotype");
                row.put("sink", "table");
                row.put("phase", run < warmup ? "warmup" : "measured");
                row.put("iteration", run < warmup ? run + 1 : run - warmup + 1);
                row.put("wall_s", cost.wall);
                row.put("cpu_s", cost.cpu);
                row.put("cpu_util", cost.cpu / cost.wall);
                row.put("gc_s", cost.gc);
                row.put("gc_count", cost.gcCount);
                row.put("alloc_bytes", cost.allocated);
                row.put("heap_peak_bytes", cost.heapPeak);
                row.put("fits_attempted", fits);
                row.put("fits_ok", counts[0]);
                row.put("fits_skipped", counts[1]);
                row.put("fits_per_s", fits / cost.wall);
                append(new File(a.get("out")), KERNEL_COLUMNS, row);
                System.err.printf("  %s %s %d: %.3f s, cpu %.1fx, gc %.3f s, %d ok / %d skipped%n", impl,
                        run < warmup ? "warmup" : "measured", run + 1, cost.wall, cost.cpu / cost.wall, cost.gc, counts[0], counts[1]);
                // Same time budget as the TASSEL 6 harness: after the first warm-up, at most budget / (one run) runs.
                if (run == 0 && warmup > 0 && budget > 0) planned = Math.min(iterations, Math.max(1, (int) (budget / cost.wall)));
            }
        }
    }

    static final String[] E2E_COLUMNS = {
        "suite", "dataset", "taxa", "markers", "impl", "workers", "traits", "covariates", "encoding", "iteration",
        "read_genotype_s", "read_phenotype_s", "align_s", "analysis_s", "write_s", "total_s", "analysis_cpu_s",
        "analysis_gc_s", "records", "output_bytes",
    };

    static void endToEnd(Map<String, String> a) throws Exception {
        long start = System.nanoTime();
        File dir = new File(a.get("data"));
        int traits = Integer.parseInt(a.getOrDefault("traits", "3"));
        int covariates = Integer.parseInt(a.getOrDefault("covariates", "3"));
        String impl = a.getOrDefault("impl", "t5-glm");
        Inputs in = read(dir, traits, covariates);
        Cost align = new Cost();
        DataSet input = measure(() -> join(in), align);
        Cost analysis = new Cost();
        DataSet output = measure(() -> run(impl, input), analysis);
        File work = new File(a.get("work"));
        work.mkdirs();
        Cost write = new Cost();
        long bytes = measure(() -> {
            long total = 0;
            for (int i = 0; i < output.getSize(); i++) {
                File f = new File(work, "t5_" + base(impl) + "_" + i + ".txt");
                TableReportUtils.saveDelimitedTableReport((TableReport) output.getData(i).getData(), "\t", f);
                total += f.length();
            }
            return total;
        }, write);
        long records = ((TableReport) output.getData(0).getData()).getRowCount();
        Map<String, Object> row = new LinkedHashMap<>();
        row.put("suite", a.get("suite"));
        row.put("dataset", a.getOrDefault("dataset", dir.getName()));
        row.put("taxa", in.genotypes.numberOfTaxa());
        row.put("markers", in.genotypes.numberOfSites());
        row.put("impl", base(impl));
        row.put("workers", workers(impl));
        row.put("traits", traits);
        row.put("covariates", covariates);
        row.put("encoding", base(impl).equals("t5-fast") ? "majorDosageImputed" : "genotype");
        row.put("iteration", a.getOrDefault("iteration", "1"));
        row.put("read_genotype_s", in.readGenotypeSeconds);
        row.put("read_phenotype_s", in.readPhenotypeSeconds);
        row.put("align_s", align.wall);
        row.put("analysis_s", analysis.wall);
        row.put("write_s", write.wall);
        row.put("total_s", (System.nanoTime() - start) / 1e9);
        row.put("analysis_cpu_s", analysis.cpu);
        row.put("analysis_gc_s", analysis.gc);
        row.put("records", records);
        row.put("output_bytes", bytes);
        append(new File(a.get("out")), E2E_COLUMNS, row);
        System.err.printf("t5-e2e %s %s: total %.2f s, analysis %.2f s%n", impl, dir.getName(), (System.nanoTime() - start) / 1e9, analysis.wall);
    }

    /** Every cell of every output table, doubles at full precision ({@code Double.toString}). */
    static void dump(Map<String, String> a) throws Exception {
        File dir = new File(a.get("data"));
        int traits = Integer.parseInt(a.getOrDefault("traits", "3"));
        int covariates = Integer.parseInt(a.getOrDefault("covariates", "3"));
        String impl = a.getOrDefault("impl", "t5-glm");
        Inputs in = read(dir, traits, covariates);
        DataSet output = run(impl, join(in));
        String prefix = a.get("prefix");
        for (int i = 0; i < output.getSize(); i++) {
            TableReport table = (TableReport) output.getData(i).getData();
            try (BufferedWriter w = new BufferedWriter(new FileWriter(prefix + "." + i + ".tsv"))) {
                Object[] names = table.getTableColumnNames();
                for (int c = 0; c < names.length; c++) {
                    if (c > 0) w.write('\t');
                    w.write(names[c].toString());
                }
                w.write('\n');
                for (long r = 0; r < table.getRowCount(); r++) {
                    for (int c = 0; c < names.length; c++) {
                        if (c > 0) w.write('\t');
                        Object v = table.getValueAt(r, c);
                        w.write(v == null ? "NA" : v.toString());
                    }
                    w.write('\n');
                }
            }
        }
    }

    // --- plumbing ----------------------------------------------------------------------------------------------------

    static void append(File file, String[] columns, Map<String, Object> row) throws IOException {
        boolean header = !file.exists() || file.length() == 0;
        if (file.getParentFile() != null) file.getParentFile().mkdirs();
        try (BufferedWriter w = new BufferedWriter(new FileWriter(file, true))) {
            if (header) w.write(String.join("\t", columns) + "\n");
            StringBuilder line = new StringBuilder();
            for (int i = 0; i < columns.length; i++) {
                if (i > 0) line.append('\t');
                Object v = row.get(columns[i]);
                if (v == null || (v instanceof Double && ((Double) v).isNaN())) line.append("NA");
                else line.append(v.toString().replace('\t', ' '));
            }
            w.write(line.append('\n').toString());
        }
    }

    static Map<String, String> parse(String[] args) {
        Map<String, String> map = new LinkedHashMap<>();
        for (int i = 0; i < args.length; i++) {
            String key = args[i];
            if (!key.startsWith("--")) throw new IllegalArgumentException("expected --option, found " + key);
            if (i + 1 < args.length && !args[i + 1].startsWith("--")) map.put(key.substring(2), args[++i]);
            else map.put(key.substring(2), "true");
        }
        return map;
    }
}
