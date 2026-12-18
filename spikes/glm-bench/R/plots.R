#!/usr/bin/env Rscript
# Figures and Markdown tables for docs/poc/glm-benchmark.md from the TSVs in spikes/glm-bench/results/.
#
# Usage: Rscript plots.R RESULTS_DIR FIGURE_DIR
#
# Every timing is the median of the measured (post-warm-up) runs, with the min and max as whiskers where there is more
# than one. Colors follow the implementation in every figure (validated categorical palette, colorblind-safe on
# adjacent pairs); each line also has its own point shape and a direct label, so no series is identified by color alone.
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(scales)
})

args <- commandArgs(trailingOnly = TRUE)
results <- if (length(args) >= 1) args[1] else "spikes/glm-bench/results"
figures <- if (length(args) >= 2) args[2] else "docs/images/glm-benchmark"
dir.create(figures, showWarnings = FALSE, recursive = TRUE)
max_workers <- 12

# --- look -----------------------------------------------------------------------------------------------------------

ink <- "#0b0b0b"
ink2 <- "#52514e"
muted <- "#898781"
grid_col <- "#e1e0d9"
axis_col <- "#c3c2b7"
surface <- "#fcfcfb"

series <- c(
  "TASSEL 5 GLM" = "#2a78d6",
  "TASSEL 6 reference" = "#eb6834",
  "TASSEL 6 optimized, 1 worker" = "#1baf7a",
  "TASSEL 6 optimized, 12 workers" = "#eda100",
  "TASSEL 5 Fast Association" = "#e87ba4",
  "R lm()" = "#008300"
)
shapes <- c(
  "TASSEL 5 GLM" = 16, "TASSEL 6 reference" = 17, "TASSEL 6 optimized, 1 worker" = 15,
  "TASSEL 6 optimized, 12 workers" = 18, "TASSEL 5 Fast Association" = 4, "R lm()" = 3
)

theme_bench <- function() {
  theme_minimal(base_size = 11) +
    theme(
      plot.background = element_rect(fill = surface, colour = NA),
      panel.background = element_rect(fill = surface, colour = NA),
      panel.grid.major = element_line(colour = grid_col, linewidth = 0.3),
      panel.grid.minor = element_blank(),
      axis.line.x = element_line(colour = axis_col, linewidth = 0.4),
      axis.text = element_text(colour = ink2),
      axis.title = element_text(colour = ink2),
      plot.title = element_text(colour = ink, face = "bold", size = 12),
      plot.subtitle = element_text(colour = ink2, size = 9.5),
      plot.caption = element_text(colour = muted, size = 8, hjust = 0),
      strip.text = element_text(colour = ink, face = "bold"),
      legend.position = "top",
      legend.justification = "left",
      legend.title = element_blank(),
      legend.text = element_text(colour = ink2, size = 9)
    )
}

save <- function(plot, name, width = 8, height = 4.8) {
  ggsave(file.path(figures, name), plot, width = width, height = height, dpi = 160, bg = surface)
  message("wrote ", name)
}

impl_label <- function(variant) {
  fifelse(variant == "t5-glm", "TASSEL 5 GLM",
  fifelse(variant == "t6-ref", "TASSEL 6 reference",
  fifelse(variant == "t6-fast", "TASSEL 6 optimized, 1 worker",
  fifelse(variant == paste0("t6-fast@", max_workers), "TASSEL 6 optimized, 12 workers",
  fifelse(grepl("^t5-fast", variant), "TASSEL 5 Fast Association", NA_character_)))))
}

seconds_label <- function(x) {
  fifelse(x >= 60, sub("\\.0 min", " min", sprintf("%.1f min", x / 60)), fifelse(x >= 1, sprintf("%.1f s", x), sprintf("%.0f ms", x * 1000)))
}
# Log-axis ticks at 1, 3, 10, ... seconds, labelled as round numbers.
log_breaks <- c(0.01, 0.03, 0.1, 0.3, 1, 3, 10, 30, 100, 300, 1000, 3000)
axis_seconds <- function(x) {
  fifelse(x >= 1, paste0(formatC(x, format = "fg", big.mark = ","), " s"), paste0(formatC(x * 1000, format = "fg"), " ms"))
}
# Spread direct labels apart (in axis units) so that none overlaps its neighbour.
spread <- function(y, gap) {
  o <- order(y)
  v <- y[o]
  for (i in seq_along(v)[-1]) if (v[i] - v[i - 1] < gap) v[i] <- v[i - 1] + gap
  shift <- (mean(y[o]) - mean(v))
  out <- numeric(length(y))
  out[o] <- v + shift
  out
}

# --- data -----------------------------------------------------------------------------------------------------------

read_if <- function(name) {
  f <- file.path(results, name)
  if (file.exists(f)) fread(f, na.strings = "NA") else NULL
}
kernel <- read_if("kernel.tsv")
e2e <- read_if("e2e.tsv")
rss <- read_if("e2e-rss.tsv")
qr <- read_if("qr-norms.tsv")
acc <- read_if("accuracy-summary.tsv")

med <- NULL
if (!is.null(kernel)) {
  med <- kernel[phase == "measured", .(
    n = .N, wall = median(wall_s), lo = min(wall_s), hi = max(wall_s), cpu_util = median(cpu_util),
    gc = median(gc_s), alloc = median(alloc_bytes), heap = median(heap_peak_bytes),
    fits = fits_attempted[1], ok = fits_ok[1], skipped = fits_skipped[1],
    full = path_full[1], ind = path_indicators[1], hit = path_pattern_hit[1], miss = path_pattern_miss[1]
  ), by = .(suite, dataset, taxa, markers, impl, variant, workers, traits, covariates, encoding)]
  med[, fits_per_s := fits / wall]
  med[, label := impl_label(variant)]
  fwrite(med, file.path(results, "kernel-medians.tsv"), sep = "\t")
}

md <- character()
table_md <- function(title, dt) {
  header <- paste0("| ", paste(names(dt), collapse = " | "), " |")
  rule <- paste0("|", paste(rep("---", ncol(dt)), collapse = "|"), "|")
  rows <- apply(dt, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |"))
  md <<- c(md, "", paste0("### ", title), "", header, rule, rows)
}
fmt <- function(x, digits = 3) formatC(x, digits = digits, format = "fg", big.mark = ",")

# --- 2. cumulative ablation ------------------------------------------------------------------------------------------

ladder <- c(
  "t6-ref" = "Reference: QR of [X0 | M] per trait and marker",
  "t6-fwl" = "+ FWL: base QR once, marker block residualized",
  "t6-fwl-cache" = "+ base QR cached per missingness pattern",
  "t6-fwl-closed" = "+ dropped rows in closed form (indicator columns)",
  "t6-fast" = "+ traits batched by observation set",
  "t6-fast@12" = "+ 12 workers"
)
if (!is.null(med) && any(med$suite == "ablation")) {
  a <- rbind(med[suite == "ablation" & variant %in% c(names(ladder), "t5-glm")],
             med[variant == "t5-glm" & ((suite == "genomissing" & dataset == "gmiss0") |
                                        (suite == "structured" & dataset == "struct0.05-p16"))])
  a[, step := fifelse(variant == "t5-glm", "TASSEL 5 GLM (G2 sweep)", ladder[variant])]
  a[, step := factor(step, levels = rev(c("TASSEL 5 GLM (G2 sweep)", ladder)))]
  ds_levels <- c("1,000 x 100k, 2% random missing", "1,000 x 20k, no missing calls",
                 "1,000 x 20k, 5% missing in 16 shared patterns")
  a[, ds := factor(fcase(dataset == "medium", ds_levels[1], dataset == "gmiss0", ds_levels[2],
                         dataset == "struct0.05-p16", ds_levels[3]), levels = ds_levels)]
  a[, ref := wall[variant == "t6-ref"], by = dataset]
  a[, speed := fifelse(variant %in% c("t5-glm", "t6-ref"), "", sprintf("  (%.1fx vs reference)", ref / wall))]
  a[, fam := fifelse(variant == "t5-glm", "TASSEL 5", "TASSEL 6")]
  p <- ggplot(a, aes(x = wall, y = step)) +
    geom_col(aes(fill = fam), width = 0.62) +
    geom_errorbar(aes(xmin = lo, xmax = hi), width = 0.2, orientation = "y", colour = ink2, linewidth = 0.3) +
    geom_text(aes(x = hi, label = paste0("   ", seconds_label(wall), speed)), hjust = 0, size = 2.9, colour = ink2) +
    facet_wrap(~ds, ncol = 1, scales = "free_x") +
    scale_fill_manual(values = c("TASSEL 5" = "#2a78d6", "TASSEL 6" = "#eb6834")) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.45)), labels = function(x) ifelse(x == 0, "0", seconds_label(x))) +
    labs(title = "Cumulative TASSEL 6 optimizations", x = "Median time", y = NULL,
         subtitle = "Each TASSEL 6 bar adds one optimization to the bar above it. 3 traits, 3 covariates.") +
    theme_bench() + theme(legend.position = "none", panel.grid.major.y = element_blank())
  save(p, "ablation-ladder.png", height = 7.5)
  out <- dcast(a, step ~ dataset, value.var = "wall")
  table_md("Cumulative ablation, median seconds", out[, lapply(.SD, function(x) if (is.numeric(x)) fmt(x) else as.character(x))][nrow(out):1])
  loo <- med[suite == "ablation" & variant %in% c("t6-fast", "t6-fast-pattern", "t6-fast-nocache", "t6-encode")]
  loo[, what := fcase(variant == "t6-fast", "t6-fast (all on, 1 worker)",
                      variant == "t6-fast-pattern", "without closed form (pattern base for every dropped-row marker)",
                      variant == "t6-fast-nocache", "without the pattern cache",
                      variant == "t6-encode", "marker encoding alone (scan + load, no fit)")]
  out <- dcast(loo, what ~ dataset, value.var = "wall")
  table_md("Leave-one-out from the optimized kernel, median seconds",
           out[, lapply(.SD, function(x) if (is.numeric(x)) fmt(x) else as.character(x))])
}

# --- 3/4. markers and taxa ------------------------------------------------------------------------------------------

line_plot <- function(d, x, xlab, title, subtitle, name, logx = TRUE, logy = TRUE, caption = NULL, xlabels = NULL,
                      xbreaks = waiver(), height = 4.8) {
  d <- d[!is.na(label)]
  d[, label := factor(label, levels = names(series))]
  ends <- d[, .SD[which.max(get(x))], by = label]
  # Labels sit at the right end of each line, nudged apart where two lines end close together.
  ends[, ly := if (logy) 10^spread(log10(wall), 0.055 * diff(range(log10(c(d$lo, d$hi))))) else
    spread(wall, 0.055 * diff(range(c(d$lo, d$hi))))]
  p <- ggplot(d, aes(x = .data[[x]], y = wall, colour = label, shape = label, group = label)) +
    geom_line(linewidth = 0.7) +
    geom_linerange(aes(ymin = lo, ymax = hi), linewidth = 0.5) +
    geom_point(size = 2.4) +
    geom_text(data = ends, aes(y = ly, label = label), hjust = 0, nudge_x = if (logx) 0.04 else 0.02 * diff(range(d[[x]])),
              size = 2.9, show.legend = FALSE) +
    scale_colour_manual(values = series) + scale_shape_manual(values = shapes) +
    labs(title = title, subtitle = subtitle, x = xlab, y = "Median time (log scale)", caption = caption) +
    theme_bench() + guides(colour = guide_legend(nrow = 1), shape = guide_legend(nrow = 1))
  xl <- if (is.null(xlabels)) label_comma() else xlabels
  p <- p + if (logx) scale_x_log10(breaks = xbreaks, labels = xl, expand = expansion(mult = c(0.05, 0.45))) else
    scale_x_continuous(breaks = xbreaks, labels = xl, expand = expansion(mult = c(0.05, 0.45)))
  p <- p + if (logy) scale_y_log10(breaks = log_breaks, labels = axis_seconds) else scale_y_continuous(labels = axis_seconds)
  save(p, name, height = height)
}

if (!is.null(med)) {
  m <- med[taxa == 1000 & traits == 3 & covariates == 3 & encoding == "genotype" &
           ((suite == "scaling" & dataset == "markers10k") | (suite == "genomissing" & dataset == "base") |
            (suite == "size" & dataset %in% c("medium", "large")))]
  if (nrow(m) > 0) {
    if (!is.null(e2e)) {
      t5 <- e2e[impl == "t5-glm" & dataset == "large", .(markers, wall = median(analysis_s), lo = min(analysis_s), hi = max(analysis_s))]
      if (nrow(t5) > 0) m <- rbind(m, t5[, .(markers, wall, lo, hi, label = "TASSEL 5 GLM")], fill = TRUE)
    }
    line_plot(m, "markers", "Markers (log scale)", "Time vs markers",
              "1,000 taxa, 3 traits, 3 covariates, 2% missing calls", "time-vs-markers.png",
              caption = "TASSEL 5 GLM at 1M markers: analysis stage of one end-to-end run.")
  }
  t <- med[markers == 100000 & traits == 3 & covariates == 3 & encoding == "genotype" &
           ((suite == "scaling" & dataset %in% c("taxa300", "taxa3000", "taxa5000")) | (suite == "size" & dataset == "medium"))]
  if (nrow(t) > 0) {
    line_plot(t, "taxa", "Taxa (log scale)", "Time vs taxa",
              "100,000 markers, 3 traits, 3 covariates, 2% missing calls", "time-vs-taxa.png")
    out <- dcast(t[!is.na(label)], taxa ~ label, value.var = "wall")
    table_md("Kernel time vs taxa at 100,000 markers, median seconds", out[, lapply(.SD, fmt)])
  }
}

# --- 1. size ladder --------------------------------------------------------------------------------------------------

size_names <- c(small = "300 x 10k", medium = "1,000 x 100k", large = "1,000 x 1M", diversity = "3,000 x 1M",
                stress = "5,000 x 1M")
size_cells <- c(small = 3e6, medium = 1e8, large = 1e9, diversity = 3e9, stress = 5e9)
if (!is.null(med)) {
  # The 3,000 and 5,000 x 1M kernels come from the chunked reader (size-chunked); the production reader refuses them.
  k <- med[!is.na(label) & ((suite == "size") | (suite == "size-chunked" & dataset %in% c("diversity", "stress"))),
           .(dataset, label, wall, lo, hi, n, source = fifelse(suite == "size", "kernel", "kernel, chunked reader"))]
  if (!is.null(e2e)) {
    # TASSEL 5 GLM at 1M markers: the analysis stage of the e2e run (one cold run).
    t5 <- e2e[impl == "t5-glm" & dataset %in% c("large", "diversity", "stress"),
              .(wall = median(analysis_s), lo = min(analysis_s), hi = max(analysis_s), n = .N), by = dataset]
    t5[, `:=`(label = "TASSEL 5 GLM", source = "e2e analysis stage (1 cold run)")]
    k <- rbind(k, t5[, .(dataset, label, wall, lo, hi, n, source)])
  }
  k <- k[dataset %in% names(size_names)]
  k[, cells := size_cells[dataset]]
  line_plot(copy(k), "cells", "Taxa x markers (log scale)", "Kernel time across dataset sizes",
            "3 traits, 3 covariates, 2% missing calls, genotype-class model",
            "size-ladder.png", xbreaks = unname(size_cells), xlabels = sub(" x ", "\nx ", unname(size_names)),
            caption = paste0("TASSEL 5 GLM at 1M markers: analysis stage of one end-to-end run, cold.\n",
                             "TASSEL 6 at 3,000 and 5,000 x 1M: the spike's chunked reader. TASSEL 6 reference not run past 1,000 x 1M."),
            height = 5)
  k[, ds := factor(size_names[dataset], levels = size_names)]
  tab <- dcast(k, ds ~ label, value.var = "wall")
  ref <- tab[["TASSEL 5 GLM"]]
  out <- tab[, lapply(.SD, function(x) ifelse(is.na(x), "not run", seconds_label(x))), .SDcols = -1]
  table_md("Kernel time across dataset sizes (median)", cbind(Dataset = as.character(tab$ds), out))
  sp <- copy(tab)
  for (col in setdiff(names(sp), c("ds", "TASSEL 5 GLM"))) {
    sp[[col]] <- ifelse(is.na(sp[[col]]) | is.na(ref), "", sprintf("%.1fx", ref / sp[[col]]))
  }
  sp[["TASSEL 5 GLM"]] <- NULL
  table_md("Speedup over TASSEL 5 GLM", cbind(Dataset = as.character(tab$ds), sp[, -1]))
  ch <- med[dataset == "large" & suite %in% c("size", "size-chunked") & variant %in% c("t6-fast", paste0("t6-fast@", max_workers))]
  if (nrow(ch) > 0) {
    table_md("1,000 x 1M: production reader vs the spike's chunked reader (median seconds)",
             dcast(ch, variant ~ suite, value.var = "wall")[, lapply(.SD, function(v) if (is.numeric(v)) fmt(v) else v)])
  }
}

# --- 5. genotype missingness ----------------------------------------------------------------------------------------

if (!is.null(med) && any(med$suite %in% c("genomissing", "structured"))) {
  g <- med[suite == "genomissing" & !is.na(label)]
  miss_rate <- function(ds) suppressWarnings(fifelse(ds == "base", 0.02, as.numeric(sub("gmiss", "", ds))))
  g[, missing := miss_rate(dataset)]
  line_plot(g, "missing", "Missing genotype calls, random (linear scale)", "Effect of genotype missingness",
            "1,000 x 20,000, 3 traits, 3 covariates", "genotype-missingness.png", logx = FALSE, logy = TRUE,
            xlabels = label_percent())
  gm <- med[suite == "genomissing"]
  gm[, missing := miss_rate(dataset)]
  out <- dcast(gm, variant ~ missing, value.var = "wall")
  table_md("Random genotype missingness: median seconds by variant (columns: fraction missing)",
           out[, lapply(.SD, function(x) if (is.numeric(x)) fmt(x) else x)])
  paths <- gm[variant == "t6-fast", .(missing, full, indicators = ind, pattern_hit = hit, pattern_miss = miss)]
  setorder(paths, missing)
  table_md("Paths taken by the optimized kernel (per observation set and marker)", paths)
  s <- med[suite == "structured"]
  s[, missing := as.numeric(sub("struct([0-9.]+)-p.*", "\\1", dataset))]
  s[, patterns := as.integer(sub(".*-p", "", dataset))]
  out <- dcast(s, variant ~ missing + patterns, value.var = "wall")
  table_md("Structured genotype missingness: median seconds (columns: fraction missing _ number of patterns)",
           out[, lapply(.SD, function(x) if (is.numeric(x)) fmt(x) else x)])
  sp <- s[variant %in% c("t6-fast", "t6-fast-pattern", paste0("t6-fast-pattern@", max_workers)),
          .(variant, missing, patterns, full, indicators = ind, pattern_hit = hit, pattern_miss = miss)]
  setorder(sp, variant, missing, patterns)
  table_md("Structured missingness: paths taken", sp)
}

# --- 6. traits ------------------------------------------------------------------------------------------------------

if (!is.null(med) && any(med$suite == "traits")) {
  tr <- med[suite == "traits" & dataset == "traits50" & !is.na(label)]
  line_plot(tr, "traits", "Traits (log scale)", "Effect of the number of traits",
            "1,000 x 20,000, 3 covariates, 2% missing calls, every trait on the same observations",
            "traits.png")
  tt <- med[suite == "traits"]
  tt[, per_trait_ms := 1000 * wall / traits]
  out <- dcast(tt[dataset == "traits50"], variant ~ traits, value.var = "per_trait_ms")
  table_md("Milliseconds per trait (shared observation set; columns: traits)",
           out[, lapply(.SD, function(x) if (is.numeric(x)) fmt(x) else x)])
  out <- dcast(tt[dataset != "traits50"], dataset + variant ~ traits, value.var = "wall")
  table_md("Shared vs distinct observation sets (5% phenotype missing): median seconds (columns: traits)",
           out[, lapply(.SD, function(x) if (is.numeric(x)) fmt(x) else x)])
}

# --- covariates, phenotype missingness, collinearity (tables) --------------------------------------------------------

if (!is.null(med)) {
  for (sname in c("covariates", "phenomissing", "collinearity")) {
    x <- med[suite == sname]
    if (nrow(x) == 0) next
    col <- if (sname == "covariates") "covariates" else "dataset"
    out <- dcast(x, variant ~ get(col), value.var = "wall")
    table_md(paste0(sname, ": median seconds"), out[, lapply(.SD, function(v) if (is.numeric(v)) fmt(v) else v)])
  }
  cv <- med[suite == "covariates" & !is.na(label)]
  if (nrow(cv) > 0) {
    cv[, cov1 := covariates + 1]
    line_plot(cv, "covariates", "Covariates (linear scale)", "Effect of the number of covariates",
              "1,000 x 20,000, 3 traits, 2% missing calls", "covariates.png", logx = FALSE, logy = TRUE)
  }
}

# --- 7. workers -----------------------------------------------------------------------------------------------------

if (!is.null(med) && any(med$suite == "workers")) {
  w <- med[suite == "workers"]
  w[, family := fifelse(grepl("^t5-fast", variant), "TASSEL 5 Fast Association (testers)",
                fifelse(encoding == "additive", "TASSEL 6 optimized, additive", "TASSEL 6 optimized, genotype classes"))]
  w[, panel := paste0(family, ", ", fcase(dataset == "medium", "1,000 x 100k", dataset == "large", "1,000 x 1M",
                                          dataset == "complete-medium", "1,000 x 100k complete"))]
  w[, base := wall[workers == min(workers)], by = .(dataset, family)]
  w[, speedup := base / wall]
  w[, efficiency := speedup / workers]
  wl <- melt(w, id.vars = c("panel", "workers"), measure.vars = c("speedup", "efficiency"))
  facets <- c("Speedup over 1 worker", "Parallel efficiency (speedup / workers)")
  wl[, variable := factor(fifelse(variable == "speedup", facets[1], facets[2]), levels = facets)]
  # Colour follows the implementation (as in every other figure); line type and shape tell the datasets apart.
  panels <- sort(unique(wl$panel))
  wpal <- setNames(ifelse(grepl("^TASSEL 5", panels), series[["TASSEL 5 Fast Association"]],
                          series[["TASSEL 6 optimized, 1 worker"]]), panels)
  wlty <- setNames(c("solid", "dashed", "dotted", "solid")[seq_along(panels)], panels)
  wshp <- setNames(c(4, 17, 15, 16)[seq_along(panels)], panels)
  p <- ggplot(wl, aes(workers, value, colour = panel, shape = panel, linetype = panel)) +
    geom_abline(data = data.frame(variable = factor(facets[1], levels = facets)), aes(intercept = 0, slope = 1),
                colour = axis_col, linetype = "dashed", linewidth = 0.4) +
    geom_line(linewidth = 0.7) + geom_point(size = 2.3) +
    facet_wrap(~variable, scales = "free_y") +
    scale_x_continuous(breaks = c(1, 2, 4, 8, 12)) +
    scale_colour_manual(values = wpal) + scale_linetype_manual(values = wlty) + scale_shape_manual(values = wshp) +
    labs(title = "Worker scaling", x = "Workers (host: 8 performance + 4 efficiency cores)", y = NULL,
         subtitle = "Dashed: linear speedup. TASSEL 5 Fast Association counts site testers (it also runs a reader and a writer thread).") +
    theme_bench() + theme(legend.key.width = unit(2.2, "lines")) +
    guides(colour = guide_legend(ncol = 2), shape = guide_legend(ncol = 2), linetype = guide_legend(ncol = 2))
  save(p, "workers.png", height = 5.2)
  out <- w[, .(panel, workers, seconds = fmt(wall), speedup = sprintf("%.2f", speedup), efficiency = sprintf("%.2f", efficiency),
               cpu_util = sprintf("%.1f", cpu_util))]
  setorder(out, panel, workers)
  table_md("Worker scaling (median)", out)
}

# --- Fast Association -----------------------------------------------------------------------------------------------

if (!is.null(med) && any(grepl("^fastassoc", med$suite))) {
  f <- med[grepl("^fastassoc", suite)]
  out <- f[, .(suite, dataset, variant, encoding, seconds = fmt(wall), fits_per_s = fmt(fits_per_s), ok = ok)]
  setorder(out, suite, dataset, variant)
  table_md("Fast Association vs TASSEL 6 (median)", out)
}

# --- output tables (kernel with and without the AssociationTable) --------------------------------------------------

if (!is.null(med) && any(med$suite == "sink")) {
  sk <- med[suite == "sink"]
  sk[, kernel := sub("@.*", "", variant)]
  sk[, kernel := fcase(kernel %in% c("t6-fast", "t6-table"), "optimized", kernel %in% c("t6-ref", "t6-table-ref"), "reference",
                       kernel == "t5-glm", "TASSEL 5 GLM")]
  sk[, output := fifelse(grepl("table", variant) | variant == "t5-glm", "table", "counting sink")]
  out <- sk[, .(dataset, kernel, workers, output, seconds = fmt(wall), alloc_gb = sprintf("%.1f", alloc / 2^30))]
  setorder(out, dataset, kernel, workers, output)
  table_md("Kernel time with and without the result table (median)", out)
}

# --- 8. memory and stages (end to end) ------------------------------------------------------------------------------

if (!is.null(rss)) {
  r <- rss[, c("dataset", "impl", "workers", "iteration") := tstrsplit(tag, "|", fixed = TRUE)]
  rss[, heap := sub(".*-Xmx([0-9]+)g.*", "\\1", command)]
  heaps <- rss[, .(heap = heap[1]), by = dataset]
  r <- rss[, .(peak_gb = median(peak_rss_bytes) / 2^30, wall = median(wall_s)), by = .(dataset, impl, workers)]
  r[, label := fcase(impl == "t5-cli", "TASSEL 5 command line", impl == "t5-glm", "TASSEL 5 GLM",
                     impl == "t6-table" & workers == "1", "TASSEL 6 optimized, 1 worker",
                     impl == "t6-table", "TASSEL 6 optimized, 12 workers")]
  r[, ds := factor(size_names[dataset], levels = size_names)]
  mpal <- c(series[c("TASSEL 5 GLM", "TASSEL 6 optimized, 1 worker", "TASSEL 6 optimized, 12 workers")],
            "TASSEL 5 command line" = "#6250d6")
  r[, label := factor(label, levels = c("TASSEL 5 command line", "TASSEL 5 GLM", "TASSEL 6 optimized, 1 worker",
                                        "TASSEL 6 optimized, 12 workers"))]
  heap_labels <- setNames(paste0(size_names[heaps$dataset], "\n", heaps$heap, " GiB heap"), size_names[heaps$dataset])
  p <- ggplot(r, aes(x = ds, y = peak_gb, fill = label)) +
    geom_col(position = position_dodge2(width = 0.8, padding = 0.12), width = 0.8) +
    geom_text(aes(label = sprintf("%.1f", peak_gb)), position = position_dodge2(width = 0.8, padding = 0.12),
              vjust = -0.4, size = 2.5, colour = ink2) +
    scale_fill_manual(values = mpal) + scale_x_discrete(labels = heap_labels) +
    labs(title = "Peak resident memory, files to reports", x = NULL, y = "Peak RSS (GiB)",
         subtitle = "One process per run under /usr/bin/time -l; -Xms = -Xmx, the heap under each panel, the same for both tools.",
         caption = paste("RSS follows the heap the JVM was given, so it bounds rather than measures what each tool needs.",
                         "TASSEL 6's reader refuses the 3,000 and 5,000 x 1M panels.", sep = "\n")) +
    theme_bench() + theme(panel.grid.major.x = element_blank()) + guides(fill = guide_legend(nrow = 2))
  save(p, "memory.png", height = 4.8)
  r[, `:=`(peak_txt = sprintf("%.2f", peak_gb), wall_txt = seconds_label(wall))]
  out <- dcast(r, ds ~ label, value.var = "peak_txt", fill = "not run")
  table_md("Peak RSS (GiB), median over runs", out)
  out <- dcast(r, ds ~ label, value.var = "wall_txt", fill = "not run")
  table_md("Process wall time, files to reports (median)", out)
}

mh <- read_if("minheap.tsv")
if (!is.null(mh)) {
  # Bisection rows: the smallest heap that completed and the largest that ran out of memory bracket the need.
  m <- mh[, .(ok = suppressWarnings(min(heap_mb[status == "ok"])), oom = suppressWarnings(max(heap_mb[status == "oom"]))),
          by = .(dataset, impl, workers)]
  m[, label := fcase(impl == "t5-glm", "TASSEL 5 GLM", workers == 1, "TASSEL 6, 1 worker", default = "TASSEL 6, 12 workers")]
  m[, need := fifelse(is.finite(oom), sprintf("%d to %d MB", as.integer(oom), as.integer(ok)), sprintf("%d MB or less", as.integer(ok)))]
  m[, ds := factor(size_names[dataset], levels = size_names)]
  table_md("Smallest heap that completes files to reports (-Xms = -Xmx; fails at the first, completes at the second)",
           dcast(m, ds ~ label, value.var = "need"))
}

if (!is.null(e2e)) {
  st <- e2e[, .(read_genotype = median(read_genotype_s), read_phenotype = median(read_phenotype_s),
                align = median(align_s), analysis = median(analysis_s), write = median(write_s), total = median(total_s),
                gc = median(analysis_gc_s), n = .N),
            by = .(dataset, impl, workers)]
  st[, label := fcase(impl == "t5-glm", "TASSEL 5 GLM", impl == "t6-table" & workers == 1, "TASSEL 6, 1 worker",
                      impl == "t6-table", "TASSEL 6, 12 workers")]
  sl <- melt(st, id.vars = c("dataset", "label"), measure.vars = c("read_genotype", "read_phenotype", "align", "analysis", "write"))
  sl[, ds := factor(size_names[dataset], levels = size_names)]
  sl[, variable := factor(variable, levels = rev(c("read_genotype", "read_phenotype", "align", "analysis", "write")),
                          labels = rev(c("Read genotypes", "Read phenotypes", "Join and align", "Fit and statistics", "Write reports")))]
  # Round breaks in the unit seconds_label prints: whole minutes past two minutes, else seconds.
  stage_breaks <- function(lim) if (lim[2] > 120) pretty(lim / 60) * 60 else pretty(lim)
  stage_pal <- c("Read genotypes" = "#86b6ef", "Read phenotypes" = "#5598e7", "Join and align" = "#2a78d6",
                 "Fit and statistics" = "#1c5cab", "Write reports" = "#0d366b")
  p <- ggplot(sl, aes(y = label, x = value, fill = variable)) +
    geom_col(width = 0.7, colour = surface, linewidth = 0.4) +
    facet_wrap(~ds, scales = "free_x", ncol = 1) +
    scale_fill_manual(values = stage_pal, breaks = names(stage_pal)) +
    scale_x_continuous(breaks = stage_breaks, labels = function(x) ifelse(x == 0, "0", seconds_label(x))) +
    labs(title = "Where the time goes, files to reports", x = "Median time", y = NULL,
         subtitle = paste("In-process stage timings. TASSEL 6 has no glm command yet (tassel-6#200): its pipeline is the harness.",
                          "TASSEL 6's reader refuses the 3,000 and 5,000 x 1M panels, so those have no TASSEL 6 bars.", sep = "\n")) +
    theme_bench() + theme(panel.grid.major.y = element_blank())
  save(p, "stages.png", height = 8.5)
  out <- st[, .(dataset, label, read_genotype = fmt(read_genotype), read_phenotype = fmt(read_phenotype), align = fmt(align),
                analysis = fmt(analysis), write = fmt(write), total = fmt(total), runs = n)]
  setorder(out, dataset, label)
  table_md("End-to-end stages, median seconds", out)
}

# --- column norms ---------------------------------------------------------------------------------------------------

if (!is.null(qr)) {
  q <- qr[, .(median = median(wall_s), lo = min(wall_s), hi = max(wall_s), n = .N), by = .(commit, benchmark, shape)]
  w <- dcast(q, benchmark + shape ~ commit, value.var = "median")
  if (all(c("a812743", "d110258") %in% names(w))) {
    unit <- function(b, x) ifelse(b == "qr", paste0(fmt(1e6 * x), " us"), paste0(fmt(x), " s"))
    w <- w[, .(benchmark, shape, `norms computed (a812743)` = unit(benchmark, a812743),
               `norms skipped (d110258)` = unit(benchmark, d110258), change = sprintf("%+.1f%%", 100 * (d110258 / a812743 - 1)))]
  }
  table_md("Householder QR column-norm ablation (median)", w)
}

# --- 9. accuracy ----------------------------------------------------------------------------------------------------

if (!is.null(acc)) {
  panel_names <- c("acc-base" = "Baseline", "acc-complete" = "No missing calls", "acc-struct" = "Structured missing",
                   "acc-aliased" = "Exactly aliased covariates", "acc-collinear" = "Collinear (rho 0.999999)",
                   "acc-illcond" = "Ill-conditioned (rho 1 - 1e-10)", "acc-largemean" = "Mean 1e5, small noise",
                   "acc-tinyp" = "p below 1e-300", "tutorial" = "TASSEL tutorial (281 x 3,093)")
  a <- acc[impl %in% c("t5-glm", "t6-ref", "t6-fast", "r-lm")]
  a[, label := fcase(impl == "t5-glm", "TASSEL 5 GLM", impl == "t6-ref", "TASSEL 6 reference",
                     impl == "t6-fast", "TASSEL 6 optimized, 1 worker", impl == "r-lm", "R lm()")]
  a[, label := factor(label, levels = names(series))]
  a[, p := factor(panel_names[panel], levels = rev(panel_names))]
  a[, floor_err := pmax(max_err_F, 1e-16)]
  p <- ggplot(a, aes(x = floor_err, y = p, colour = label, shape = label)) +
    geom_point(size = 2.8, position = position_dodge(width = 0.6)) +
    scale_x_log10(breaks = 10^seq(-16, -2, 2), labels = label_math(10^.x, format = log10)) +
    scale_colour_manual(values = series) + scale_shape_manual(values = shapes) +
    labs(title = "Largest relative error of F against a 100-digit refit",
         subtitle = "Every (trait, marker) of the genotype-class test. Synthetic panels 300 x 2,000; tutorial 281 x 3,093.",
         x = "Max relative error of F (log scale)", y = NULL,
         caption = "TASSEL 6 at 12 workers is bit-identical to 1 worker on every panel.") +
    theme_bench() + guides(colour = guide_legend(nrow = 2), shape = guide_legend(nrow = 2))
  save(p, "accuracy.png", height = 5)
  out <- acc[, .(panel = panel_names[panel], impl, tested, df_mismatch, max_err_F = signif(max_err_F, 2),
                 median_err_F = signif(median_err_F, 2), max_err_error_ss = signif(max_err_error_ss, 2),
                 max_err_log10p = signif(max_err_log10p, 2), p_underflow)]
  table_md("Accuracy against the 100-digit refit", out)
}

writeLines(md, file.path(results, "tables.md"))
message("wrote tables.md")
