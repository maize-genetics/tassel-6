import java.io.*;
import java.lang.management.ManagementFactory;
import java.lang.reflect.Method;
import java.nio.file.*;
import java.util.*;

/**
 * Throughput and allocation of table.doubleToString's two paths in one JVM (tassel-6#278):
 *   portable  portableDoubleToString, the JVM's path before tassel-6#278 and wasmJs's and Native's now
 *   jvm       doubleToString, which on the JVM is the JDK's Double.toString
 * Every value is first checked to be the same string on both paths. Each value set is then formatted in rounds that
 * alternate which path goes first, after three warm-up rounds; the table gives the median nanoseconds and bytes
 * allocated per value with the min-max over the measured rounds. Values: a million each of uniform p-values,
 * log-uniform p-values down to 1e-300, F statistics, and integers, plus the numeric cells of each report named.
 *
 * Usage (JDK 25, from the repository):
 *   ./gradlew :tassel-cli:installDist
 *   java -Xms4g -Xmx4g -cp "tassel-cli/build/install/tassel/lib/*" scripts/bench/DecimalFormatBench.java 9 [REPORT...]
 */
public class DecimalFormatBench {
    interface F { String f(double v) throws Throwable; }

    static final com.sun.management.ThreadMXBean MX =
        (com.sun.management.ThreadMXBean) ManagementFactory.getThreadMXBean();
    static long sink;

    public static void main(String[] args) throws Throwable {
        int rounds = Integer.parseInt(args[0]);
        Class<?> k = Class.forName("net.maizegenetics.tassel.table.ShortestDecimalKt");
        Method portable = k.getDeclaredMethod("portableDoubleToString", double.class);
        Method jvm = k.getDeclaredMethod("doubleToString", double.class);
        portable.setAccessible(true);
        // Static calls through method handles, so reflection overhead is the same for both.
        var lookup = java.lang.invoke.MethodHandles.lookup();
        var pH = lookup.unreflect(portable);
        var jH = lookup.unreflect(jvm);
        F p = v -> (String) pH.invokeExact(v);
        F j = v -> (String) jH.invokeExact(v);

        LinkedHashMap<String, double[]> sets = new LinkedHashMap<>();
        SplittableRandom r = new SplittableRandom(278);
        int n = 1_000_000;
        sets.put("uniform p-values", r.doubles(n).toArray());
        sets.put("log-uniform p (1e-300..1)", r.doubles(n).map(x -> Math.pow(10, -300 * x)).toArray());
        sets.put("F statistics (0..1000)", r.doubles(n, 0, 1000).toArray());
        sets.put("integers (df, counts)", r.ints(n, 0, 100_000).asDoubleStream().toArray());
        for (int i = 1; i < args.length; i++) sets.put("report: " + Paths.get(args[i]).getFileName(), readReport(args[i], n));

        System.out.printf("%-34s %8s %12s %12s %8s %12s %12s %8s%n", "values", "count", "portable ns", "jvm ns",
            "speedup", "portable B", "jvm B", "ratio");
        for (var e : sets.entrySet()) {
            double[] values = e.getValue();
            // Agreement first: every value must be the same string on both paths.
            for (double v : values) {
                String a = p.f(v), b = j.f(v);
                if (!a.equals(b)) throw new AssertionError(Double.doubleToRawLongBits(v) + ": " + a + " vs " + b);
            }
            for (int w = 0; w < 3; w++) { time(p, values); time(j, values); }
            double[] pt = new double[rounds], jt = new double[rounds], pb = new double[rounds], jb = new double[rounds];
            for (int i = 0; i < rounds; i++) {
                if (i % 2 == 0) {
                    long[] a = time(p, values); long[] b = time(j, values);
                    pt[i] = a[0]; pb[i] = a[1]; jt[i] = b[0]; jb[i] = b[1];
                } else {
                    long[] b = time(j, values); long[] a = time(p, values);
                    pt[i] = a[0]; pb[i] = a[1]; jt[i] = b[0]; jb[i] = b[1];
                }
            }
            double c = values.length;
            System.out.printf("%-34s %8d %12s %12s %7.1fx %12s %12s %7.2fx%n", e.getKey(), values.length,
                spread(pt, c), spread(jt, c), median(pt) / median(jt), spread(pb, c), spread(jb, c), median(pb) / median(jb));
        }
        if (sink == 42) System.out.println();
    }

    /** Numeric cells of a TSV report (header and ## lines skipped), up to [max]. */
    static double[] readReport(String path, int max) throws IOException {
        double[] out = new double[max];
        int count = 0;
        try (BufferedReader in = Files.newBufferedReader(Paths.get(path))) {
            String line;
            boolean header = true;
            while ((line = in.readLine()) != null && count < max) {
                if (line.startsWith("#")) continue;
                if (header) { header = false; continue; }
                for (String cell : line.split("\t")) {
                    if (count == max) break;
                    try { out[count] = Double.parseDouble(cell); count++; } catch (NumberFormatException ignored) {}
                }
            }
        }
        return Arrays.copyOf(out, count);
    }

    static long[] time(F f, double[] values) throws Throwable {
        long t = Thread.currentThread().threadId();
        long b0 = MX.getThreadAllocatedBytes(t);
        long s = 0;
        long t0 = System.nanoTime();
        for (double v : values) s += f.f(v).length();
        long t1 = System.nanoTime();
        long b1 = MX.getThreadAllocatedBytes(t);
        sink += s;
        return new long[] {t1 - t0, b1 - b0};
    }

    static double median(double[] x) { double[] y = x.clone(); Arrays.sort(y); return y[y.length / 2]; }

    static String spread(double[] x, double count) {
        double[] y = x.clone(); Arrays.sort(y);
        return String.format("%.0f (%.0f-%.0f)", y[y.length / 2] / count, y[0] / count, y[y.length - 1] / count);
    }
}
