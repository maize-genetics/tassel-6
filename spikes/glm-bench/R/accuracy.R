#!/usr/bin/env Rscript
# Accuracy of the GLM implementations against a 100-digit refit and against R's lm().
#
# Usage: Rscript accuracy.R DATA_DIR ACCURACY_DIR RESULTS_DIR
#   DATA_DIR      build/glm-bench/data (the acc-* panels)
#   ACCURACY_DIR  build/glm-bench/accuracy (dumps written by run-glm-benchmarks.sh accuracy)
#   RESULTS_DIR   spikes/glm-bench/results (writes accuracy-summary.tsv, accuracy-records.tsv.gz, accuracy-lm.tsv.gz)
#
# For every (trait, marker) of the genotype-class test: F, marker SS, error SS, R^2, and log10 p of each
# implementation, compared to the high-precision refit (hp-refit, BigDecimal at 100 digits). The reference log10 p is
# R's pf(log.p = TRUE) at the high-precision F. R's lm() (Householder QR, LINPACK dqrdc2) is fitted independently on
# the same rows and reported as one more double-precision implementation.
suppressPackageStartupMessages({
  library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- args[1]
acc_dir <- args[2]
results <- args[3]
dir.create(results, showWarnings = FALSE, recursive = TRUE)

panels <- c("acc-base", "acc-complete", "acc-collinear", "acc-illcond", "acc-aliased", "acc-largemean", "acc-tinyp",
            "acc-struct", "tutorial")
panels <- panels[file.exists(file.path(acc_dir, paste0(panels, ".hp.tsv")))]
covariate_count <- function(panel) {
  if (panel %in% c("acc-collinear", "acc-illcond")) 6 else if (panel == "acc-aliased") 5 else if (panel == "tutorial") 2 else 3
}

# --- inputs ---------------------------------------------------------------------------------------------------------

read_panel <- function(panel) {
  dir <- file.path(data_dir, panel)
  pheno_lines <- readLines(file.path(dir, "pheno.txt"))
  pheno <- fread(text = paste(pheno_lines[-(1:2)], collapse = "\n"), sep = "\t", na.strings = "NaN",
                 colClasses = list(character = 1))
  geno <- fread(file.path(dir, "geno.hmp.txt"), sep = "\t", header = TRUE, colClasses = "character")
  list(pheno = pheno, geno = geno)
}

class_order <- function(levels) {
  rank <- match(levels, c("A", "C", "G", "T"))
  rank[is.na(rank)] <- 5
  levels[order(rank, levels, method = "radix")]
}

# --- R lm() ---------------------------------------------------------------------------------------------------------

lm_panel <- function(panel, input) {
  pheno <- input$pheno
  geno <- input$geno
  taxa <- names(geno)[-(1:11)]
  rows <- match(taxa, pheno$Taxon)
  traits <- grep("^y[0-9]+$", names(pheno), value = TRUE)
  traits <- traits[seq_len(if (panel == "acc-tinyp") 10 else 3)]
  covs <- grep("^(Q|E)[0-9]+$", names(pheno), value = TRUE)[seq_len(covariate_count(panel))]
  out <- vector("list", nrow(geno) * length(traits))
  k <- 0
  calls_all <- as.matrix(geno[, -(1:11)])
  for (m in seq_len(nrow(geno))) {
    calls <- calls_all[m, ]
    for (trait in traits) {
      y <- pheno[[trait]][rows]
      x <- as.data.frame(pheno[rows, ..covs])
      keep <- !is.na(y) & calls != "N" & stats::complete.cases(x)
      g <- calls[keep]
      lv <- class_order(unique(g))
      d <- data.frame(y = y[keep], x[keep, , drop = FALSE])
      total <- sum((d$y - mean(d$y))^2)
      k <- k + 1
      if (length(lv) < 2) {
        out[[k]] <- data.table(trait = trait, marker = geno[[1]][m], obs = sum(keep), df = 0, error_df = NA_real_,
                               marker_ss = NA_real_, error_ss = NA_real_, F = NA_real_, log10p = NA_real_, rsq = NA_real_)
        next
      }
      d$g <- factor(g, levels = lv)
      contrasts(d$g) <- contr.treatment(length(lv), base = length(lv))
      form <- if (length(covs) > 0) as.formula(paste("y ~", paste(covs, collapse = " + "), "+ g")) else y ~ g
      fit <- lm(form, data = d)
      a <- anova(fit)
      gi <- which(rownames(a) == "g")
      ri <- which(rownames(a) == "Residuals")
      if (length(gi) == 0) {
        out[[k]] <- data.table(trait = trait, marker = geno[[1]][m], obs = sum(keep), df = 0, error_df = a$Df[ri],
                               marker_ss = NA_real_, error_ss = a[ri, "Sum Sq"], F = NA_real_, log10p = NA_real_, rsq = NA_real_)
        next
      }
      f <- a[gi, "F value"]
      co <- coef(fit)
      eff <- paste0(lv, "=", c(unname(co[paste0("g", seq_len(length(lv) - 1))]), 0), collapse = ",")
      out[[k]] <- data.table(
        trait = trait, marker = geno[[1]][m], obs = sum(keep), df = a$Df[gi], error_df = a$Df[ri],
        marker_ss = a[gi, "Sum Sq"], error_ss = a[ri, "Sum Sq"], F = f,
        log10p = pf(f, a$Df[gi], a$Df[ri], lower.tail = FALSE, log.p = TRUE) / log(10),
        rsq = a[gi, "Sum Sq"] / total, effects = eff
      )
    }
  }
  rbindlist(out, fill = TRUE)
}

# --- implementation dumps ---------------------------------------------------------------------------------------------

read_t6 <- function(prefix) {
  f <- paste0(prefix, ".records.tsv")
  if (!file.exists(f)) return(NULL)
  r <- fread(f, na.strings = c("NaN", "NA"))
  r <- r[test %in% c("Genotype", "Additive")]
  # The genotype encoding also writes add/dom records; keep the omnibus one per (trait, marker).
  r <- r[, .SD[1], by = .(trait, marker)]
  r[, .(trait, marker, obs, df, error_df, marker_ss = marker_ms * df, error_ss = error_ms * error_df, F,
        log10p, rsq)]
}

read_t5 <- function(prefix) {
  f <- paste0(prefix, ".0.tsv")
  if (!file.exists(f)) return(NULL)
  s <- fread(f, na.strings = c("NaN", "NA"))
  if ("r2" %in% names(s)) {
    # Fast Association: Trait, Marker, Chr, Pos, df, r2, p. F follows from r2 and the error df (n - base df - 1).
    return(s[, .(trait = Trait, marker = Marker, r2 = r2, p = p)])
  }
  s[, .(trait = Trait, marker = Marker, obs = NA_integer_, df = marker_df, error_df = error_df,
        marker_ss = marker_MS * marker_df, error_ss = error_MS * error_df, F = marker_F,
        log10p = ifelse(p > 0, log10(p), -Inf), rsq = marker_Rsq)]
}

read_hp <- function(path) {
  h <- fread(path, na.strings = c("NaN", "NA"))
  h[, ref_log10p := ifelse(df > 0 & error_df > 0, pf(F, df, error_df, lower.tail = FALSE, log.p = TRUE) / log(10), NA_real_)]
  h
}

# Class effects as (trait, marker, allele, estimate): non-reference classes only (the reference is 0 everywhere).
hp_effects <- function(h) {
  e <- h[df > 0 & !is.na(effects), .(trait, marker, effects)]
  if (nrow(e) == 0) return(data.table(trait = character(), marker = character(), allele = character(), estimate = numeric()))
  e[, .(pair = unlist(strsplit(effects, ","))), by = .(trait, marker)][
    , .(trait, marker, allele = sub("=.*", "", pair), estimate = as.numeric(sub(".*=", "", pair)))]
}

read_effects <- function(impl, panel) {
  if (impl == "t5-glm") {
    f <- file.path(acc_dir, paste0(panel, ".t5-glm.1.tsv"))
    if (!file.exists(f)) return(NULL)
    e <- fread(f)
    return(e[, .(trait = Trait, marker = Marker, allele = Allele, estimate = Estimate)])
  }
  suffix <- c("t6-ref" = "t6-ref", "t6-fast" = "t6-fast", "t6-fast@max" = "t6-fast-par", "t6-fast-pattern" = "t6-fast-pattern")
  if (!(impl %in% names(suffix))) return(NULL)
  f <- file.path(acc_dir, paste0(panel, ".", suffix[[impl]], ".effects.tsv"))
  if (!file.exists(f)) return(NULL)
  e <- fread(f, na.strings = c("NaN", "NA"), colClasses = list(character = "allele"))
  e[, .(trait, marker, allele, estimate)]
}

compare_effects <- function(panel, impl, x, ref) {
  m <- merge(ref, x, by = c("trait", "marker", "allele"), suffixes = c(".hp", ""))
  m <- m[estimate.hp != 0]
  m[, .(panel, impl, effects = .N,
        max_err_effect = max(rel(estimate, estimate.hp)[abs(estimate.hp) >= 1e-3], na.rm = TRUE),
        median_err_effect = median(rel(estimate, estimate.hp)[abs(estimate.hp) >= 1e-3], na.rm = TRUE))]
}

rel <- function(a, b) ifelse(a == b, 0, abs(a - b) / pmax(abs(a), abs(b)))

compare <- function(panel, impl, x, hp) {
  m <- merge(hp, x, by = c("trait", "marker"), suffixes = c(".hp", ""), all.x = TRUE)
  tested <- m[df.hp > 0 & error_df.hp > 0]
  tested[, `:=`(
    panel = panel, impl = impl,
    df_match = !is.na(df) & df == df.hp & error_df == error_df.hp,
    err_F = rel(F, F.hp),
    err_marker_ss = rel(marker_ss, marker_ss.hp),
    err_error_ss = rel(error_ss, error_ss.hp),
    err_rsq = rel(rsq, rsq.hp),
    err_log10p = rel(log10p, ref_log10p)
  )]
  tested[, .(panel, impl, trait, marker, F_hp = F.hp, df_hp = df.hp, error_df_hp = error_df.hp, F, df, error_df,
             df_match, err_F, err_marker_ss, err_error_ss, err_rsq, err_log10p, ref_log10p, log10p)]
}

summarize <- function(rec) {
  rec[, .(
    tested = .N,
    df_mismatch = sum(!df_match, na.rm = TRUE) + sum(is.na(df_match)),
    F_missing = sum(is.na(F)),
    max_err_F = max(err_F[df_match], na.rm = TRUE),
    median_err_F = median(err_F[df_match], na.rm = TRUE),
    q99_err_F = quantile(err_F[df_match], 0.99, na.rm = TRUE, names = FALSE),
    max_err_marker_ss = max(err_marker_ss[df_match], na.rm = TRUE),
    max_err_error_ss = max(err_error_ss[df_match], na.rm = TRUE),
    max_err_rsq = max(err_rsq[df_match], na.rm = TRUE),
    max_err_log10p = max(err_log10p[df_match & is.finite(log10p)], na.rm = TRUE),
    p_underflow = sum(df_match & !is.finite(log10p) & is.finite(ref_log10p), na.rm = TRUE),
    min_ref_log10p = min(ref_log10p, na.rm = TRUE)
  ), by = .(panel, impl)]
}

all_records <- list()
lm_tables <- list()
effect_rows <- list()
for (panel in panels) {
  message("accuracy: ", panel)
  hp <- read_hp(file.path(acc_dir, paste0(panel, ".hp.tsv")))
  input <- read_panel(panel)
  lmr <- lm_panel(panel, input)
  lm_tables[[panel]] <- cbind(panel = panel, lmr)
  impls <- list(
    "t5-glm" = read_t5(file.path(acc_dir, paste0(panel, ".t5-glm"))),
    "t6-ref" = read_t6(file.path(acc_dir, paste0(panel, ".t6-ref"))),
    "t6-fast" = read_t6(file.path(acc_dir, paste0(panel, ".t6-fast"))),
    "t6-fast@max" = read_t6(file.path(acc_dir, paste0(panel, ".t6-fast-par"))),
    "t6-fast-pattern" = read_t6(file.path(acc_dir, paste0(panel, ".t6-fast-pattern"))),
    "r-lm" = lmr
  )
  for (impl in names(impls)) {
    if (is.null(impls[[impl]])) next
    all_records[[paste(panel, impl)]] <- compare(panel, impl, impls[[impl]], hp)
  }
  hpe <- hp_effects(hp)
  for (impl in setdiff(names(impls), "r-lm")) {
    x <- read_effects(impl, panel)
    if (!is.null(x)) effect_rows[[paste(panel, impl)]] <- compare_effects(panel, impl, x, hpe)
  }
  effect_rows[[paste(panel, "r-lm")]] <- compare_effects(panel, "r-lm", hp_effects(lmr[, .(trait, marker, df, effects)]), hpe)
  # Fast Association vs the additive test, complete genotypes only.
  if (panel == "acc-complete") {
    hpa <- read_hp(file.path(acc_dir, paste0(panel, ".hp-additive.tsv")))
    for (impl in c("t6-fast-additive", "t6-ref-additive")) {
      x <- read_t6(file.path(acc_dir, paste0(panel, ".", impl)))
      if (!is.null(x)) all_records[[paste(panel, impl)]] <- compare(panel, impl, x, hpa)
      # The additive effect (per minor-allele copy) and its standard error, against the refit's last coefficient
      # (per copy of the second allele: the same magnitude, the sign depends on which allele is minor).
      r <- fread(file.path(acc_dir, paste0(panel, ".", impl, ".records.tsv")), na.strings = c("NaN", "NA"))
      r <- r[test == "Additive" & status == "Ok", .(trait, marker, effect, se)]
      j <- merge(hpa[df > 0, .(trait, marker, hp_effect = as.numeric(effects), hp_se = se_last)], r, by = c("trait", "marker"))
      effect_rows[[paste(panel, impl)]] <- j[, .(panel, impl, effects = .N,
        max_err_effect = max(rel(abs(effect), abs(hp_effect))[abs(hp_effect) >= 1e-3]),
        median_err_effect = median(rel(abs(effect), abs(hp_effect))[abs(hp_effect) >= 1e-3]),
        max_err_se = max(rel(se, hp_se)), median_err_se = median(rel(se, hp_se)))]
    }
    fa <- read_t5(file.path(acc_dir, paste0(panel, ".t5-fast")))
    if (!is.null(fa)) {
      j <- merge(hpa[df > 0], fa, by = c("trait", "marker"))
      j[, F_fast := r2 / (1 - r2) * error_df]
      x <- j[, .(trait, marker, obs, df = 1, error_df, marker_ss = NA_real_, error_ss = NA_real_, F = F_fast,
                 log10p = ifelse(p > 0, log10(p), -Inf), rsq = NA_real_)]
      all_records[[paste(panel, "t5-fast")]] <- compare(panel, "t5-fast", x, hpa)
    }
  }
}

records <- rbindlist(all_records, fill = TRUE)
summary <- summarize(records)
setorder(summary, panel, impl)
fwrite(summary, file.path(results, "accuracy-summary.tsv"), sep = "\t")
fwrite(records, file.path(results, "accuracy-records.tsv.gz"), sep = "\t")
fwrite(rbindlist(lm_tables), file.path(results, "accuracy-lm.tsv.gz"), sep = "\t")
effects_summary <- rbindlist(effect_rows, fill = TRUE)
setorder(effects_summary, panel, impl)
fwrite(effects_summary, file.path(results, "accuracy-effects.tsv"), sep = "\t")
print(effects_summary)
print(summary[, .(panel, impl, tested, df_mismatch, max_err_F = signif(max_err_F, 2), q99 = signif(q99_err_F, 2),
                  med = signif(median_err_F, 2), log10p = signif(max_err_log10p, 2), underflow = p_underflow)])
