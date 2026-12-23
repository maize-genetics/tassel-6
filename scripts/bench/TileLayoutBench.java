import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Random;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;

/**
 * Tile sizes and memory layouts for FastAssociation's inner products (tassel-6#284): each thread repeatedly takes a tile
 * of markers and computes its products with every trait, all threads reading one trait matrix. Random numbers, no genotypes.
 * Every kernel adds each product of a pair in observation order from zero, so all of them must give the bits of the
 * plain loop, which each run checks for a sample of pairs.
 *
 * <pre>
 * reference        one pair at a time, every trait for a marker before the next marker (the shipped order)
 * scalar tile      one pair at a time, every marker of the tile for a trait before the next trait
 * pass MxT         M markers by T traits at once, a sum in a register for each pair
 * pass 2x4, obs B  the same in blocks of B observations by 32 traits, partial sums kept between blocks
 * markers mixed    markers interleaved by observation: each trait updates a row of sums the JIT can vectorize
 * traits mixed     traits interleaved by observation, 64 to a panel: the same with a row of traits
 * </pre>
 *
 * Usage (JDK 25): java -Xms4g -Xmx4g scripts/bench/TileLayoutBench.java THREADS MARKERS [OBSERVATIONS TRAITS [KERNEL]]
 * where MARKERS is per thread and run, and KERNEL a part of the names to run. Prints tab-separated medians of 3 runs
 * after 2 discarded ones.
 */
public class TileLayoutBench {
    static final int PANEL = 64;
    static int n;
    static int traits;
    static double[] y;
    static double[] mixed;

    /** Products of the {@code m} markers in {@code x} into {@code c[marker * traits + trait]}; {@code w} is scratch. */
    interface Kernel {
        void run(double[] x, int m, double[] c, double[] w);
    }

    static double dot(double[] x, int xo, int yo) {
        double sum = 0;
        for (int i = 0; i < n; i++) sum += x[xo + i] * y[yo + i];
        return sum;
    }

    static void reference(double[] x, int m, double[] c, double[] w) {
        for (int a = 0; a < m; a++) for (int t = 0; t < traits; t++) c[a * traits + t] = dot(x, a * n, t * n);
    }

    static void scalarTile(double[] x, int m, double[] c, double[] w) {
        for (int t = 0; t < traits; t++) for (int a = 0; a < m; a++) c[a * traits + t] = dot(x, a * n, t * n);
    }

    /** {@code rows x (8 / rows)} pairs at once; {@code block} observations and {@code group} traits at a time. */
    static Kernel pass(int rows, int block, int group) {
        int width = rows == 1 ? 4 : 8 / rows;
        return (x, m, c, w) -> {
            Arrays.fill(c, 0, m * traits, 0.0);
            for (int g = 0; g < traits; g += group) {
                for (int from = 0; from < n; from += block) {
                    int to = Math.min(n, from + block);
                    for (int t = g; t < Math.min(traits, g + group); t += width) {
                        for (int a = 0; a < m; a += rows) {
                            int out = a * traits + t;
                            if (rows == 1) pass1x4(x, a * n, t * n, c, out, from, to);
                            else if (rows == 2) pass2x4(x, a * n, t * n, c, out, from, to);
                            else pass4x2(x, a * n, t * n, c, out, from, to);
                        }
                    }
                }
            }
        };
    }

    static void pass1x4(double[] x, int x0, int y0, double[] c, int o, int from, int to) {
        int y1 = y0 + n, y2 = y1 + n, y3 = y2 + n;
        double s0 = c[o], s1 = c[o + 1], s2 = c[o + 2], s3 = c[o + 3];
        for (int i = from; i < to; i++) {
            double a = x[x0 + i];
            s0 += a * y[y0 + i];
            s1 += a * y[y1 + i];
            s2 += a * y[y2 + i];
            s3 += a * y[y3 + i];
        }
        c[o] = s0;
        c[o + 1] = s1;
        c[o + 2] = s2;
        c[o + 3] = s3;
    }

    static void pass2x4(double[] x, int x0, int y0, double[] c, int o, int from, int to) {
        int x1 = x0 + n, y1 = y0 + n, y2 = y1 + n, y3 = y2 + n, p = o + traits;
        double s0 = c[o], s1 = c[o + 1], s2 = c[o + 2], s3 = c[o + 3];
        double r0 = c[p], r1 = c[p + 1], r2 = c[p + 2], r3 = c[p + 3];
        for (int i = from; i < to; i++) {
            double a = x[x0 + i], b = x[x1 + i];
            double v0 = y[y0 + i], v1 = y[y1 + i], v2 = y[y2 + i], v3 = y[y3 + i];
            s0 += a * v0;
            s1 += a * v1;
            s2 += a * v2;
            s3 += a * v3;
            r0 += b * v0;
            r1 += b * v1;
            r2 += b * v2;
            r3 += b * v3;
        }
        c[o] = s0;
        c[o + 1] = s1;
        c[o + 2] = s2;
        c[o + 3] = s3;
        c[p] = r0;
        c[p + 1] = r1;
        c[p + 2] = r2;
        c[p + 3] = r3;
    }

    static void pass4x2(double[] x, int x0, int y0, double[] c, int o, int from, int to) {
        int x1 = x0 + n, x2 = x1 + n, x3 = x2 + n, y1 = y0 + n, p = o + traits, q = p + traits, r = q + traits;
        double s0 = c[o], s1 = c[o + 1], s2 = c[p], s3 = c[p + 1];
        double s4 = c[q], s5 = c[q + 1], s6 = c[r], s7 = c[r + 1];
        for (int i = from; i < to; i++) {
            double v0 = y[y0 + i], v1 = y[y1 + i];
            double a = x[x0 + i], b = x[x1 + i], d = x[x2 + i], e = x[x3 + i];
            s0 += a * v0;
            s1 += a * v1;
            s2 += b * v0;
            s3 += b * v1;
            s4 += d * v0;
            s5 += d * v1;
            s6 += e * v0;
            s7 += e * v1;
        }
        c[o] = s0;
        c[o + 1] = s1;
        c[p] = s2;
        c[p + 1] = s3;
        c[q] = s4;
        c[q + 1] = s5;
        c[r] = s6;
        c[r + 1] = s7;
    }

    static void markersMixed(double[] x, int m, double[] c, double[] w) {
        for (int a = 0; a < m; a++) for (int i = 0; i < n; i++) w[i * m + a] = x[a * n + i];
        int sums = n * m;
        for (int t = 0; t < traits; t++) {
            Arrays.fill(w, sums, sums + m, 0.0);
            addRows(w, sums, w, 0, m, y, t * n);
            for (int a = 0; a < m; a++) c[a * traits + t] = w[sums + a];
        }
    }

    static void traitsMixed(double[] x, int m, double[] c, double[] w) {
        double[] sums = new double[PANEL];
        for (int g = 0; g < traits; g += PANEL) {
            int width = Math.min(PANEL, traits - g);
            for (int a = 0; a < m; a++) {
                Arrays.fill(sums, 0.0);
                addRows(sums, 0, mixed, g * n, width, x, a * n);
                System.arraycopy(sums, 0, c, a * traits + g, width);
            }
        }
    }

    /** {@code sums += scale[i] * rows[i]} for each observation in order, four to a pass. */
    static void addRows(double[] s, int o, double[] rows, int r, int width, double[] scale, int k) {
        int i = 0;
        for (; i + 3 < n; i += 4) four(s, o, rows, r + i * width, width, scale, k + i);
        for (; i < n; i++) for (int j = 0; j < width; j++) s[o + j] += scale[k + i] * rows[r + i * width + j];
    }

    static void four(double[] s, int o, double[] rows, int r0, int width, double[] scale, int k) {
        int r1 = r0 + width, r2 = r1 + width, r3 = r2 + width;
        double a = scale[k], b = scale[k + 1], c = scale[k + 2], d = scale[k + 3];
        for (int j = 0; j < width; j++) {
            s[o + j] = (((s[o + j] + a * rows[r0 + j]) + b * rows[r1 + j]) + c * rows[r2 + j]) + d * rows[r3 + j];
        }
    }

    public static void main(String[] args) throws Exception {
        int threads = Integer.parseInt(args[0]);
        int markers = Integer.parseInt(args[1]);
        n = args.length > 2 ? Integer.parseInt(args[2]) : 996;
        traits = args.length > 3 ? Integer.parseInt(args[3]) : 2000;
        String only = args.length > 4 ? args[4] : "";
        if (traits % 4 != 0) throw new IllegalArgumentException("TRAITS must be a multiple of 4: passes here have no remainder");
        Random random = new Random(284);
        y = random.doubles((long) n * traits, -1, 1).toArray();
        mixed = new double[y.length];
        for (int t = 0; t < traits; t++) {
            int g = t / PANEL * PANEL, width = Math.min(PANEL, traits - g);
            for (int i = 0; i < n; i++) mixed[g * n + i * width + t - g] = y[t * n + i];
        }
        double[] all = random.doubles(64L * n, -1, 1).toArray();
        Map<String, Kernel> kernels = new LinkedHashMap<>();
        kernels.put("reference", TileLayoutBench::reference);
        kernels.put("scalar tile", TileLayoutBench::scalarTile);
        kernels.put("pass 1x4", pass(1, n, traits));
        kernels.put("pass 2x4", pass(2, n, traits));
        kernels.put("pass 4x2", pass(4, n, traits));
        kernels.put("pass 2x4, obs 256", pass(2, 256, 32));
        kernels.put("markers mixed", TileLayoutBench::markersMixed);
        kernels.put("traits mixed", TileLayoutBench::traitsMixed);
        ExecutorService pool = Executors.newFixedThreadPool(threads);
        System.out.println("threads\tobservations\ttraits\tkernel\ttile\tus_per_test\tmin\tmax\tsame_bits");
        for (var entry : kernels.entrySet()) {
            String name = entry.getKey();
            if (!name.contains(only)) continue;
            int[] tiles = switch (name) {
                case "reference" -> new int[] {1};
                case "pass 1x4", "pass 4x2", "pass 2x4, obs 256" -> new int[] {32};
                case "pass 2x4" -> new int[] {2, 8, 16, 32, 64};
                default -> new int[] {8, 32};
            };
            for (int tile : tiles) {
                int rounds = Math.max(1, markers / tile);
                double[] times = new double[5];
                boolean same = true;
                for (int run = 0; run < times.length; run++) {
                    long start = System.nanoTime();
                    List<Future<Boolean>> done = new ArrayList<>();
                    for (int k = 0; k < threads; k++) {
                        done.add(pool.submit(() -> {
                            double[] x = Arrays.copyOf(all, tile * n);
                            double[] c = new double[tile * traits];
                            double[] w = new double[(n + 1) * tile];
                            for (int r = 0; r < rounds; r++) entry.getValue().run(x, tile, c, w);
                            boolean equal = true;
                            for (int a = 0; a < tile; a++) {
                                for (int t = a % 97; t < traits; t += 97) {
                                    equal &= Double.compare(c[a * traits + t], dot(x, a * n, t * n)) == 0;
                                }
                            }
                            return equal;
                        }));
                    }
                    for (var future : done) same &= future.get();
                    // Microseconds of one thread per pair.
                    times[run] = (System.nanoTime() - start) / 1e3 / ((double) rounds * tile * traits);
                }
                double[] kept = Arrays.copyOfRange(times, 2, times.length);
                Arrays.sort(kept);
                System.out.printf("%d\t%d\t%d\t%s\t%d\t%.3f\t%.3f\t%.3f\t%b%n",
                    threads, n, traits, name, tile, kept[1], kept[0], kept[2], same);
            }
        }
        pool.shutdown();
    }
}
