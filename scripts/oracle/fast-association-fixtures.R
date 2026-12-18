# Independent OLS fixtures for TASSEL 5's FastAssociation (tassel-6#244) and its additive + dominance scan (tassel-6#248), ADR-0029 kind 2.
#
# Usage: Rscript fast-association-fixtures.R OUT_DIR TESTDATA_DIR
#
# For every trait and marker of the unfiltered fast-association goldens (testdata/golden/fast-association-tutorial/
# *.max-p-1 and fast-association-synthetic/*.max-p-1) this fits, with base R lm() and anova() and no TASSEL code,
#
#   y ~ factors + covariates + x
#
# and reports the marker's partial R^2 = SS(x) / (SS(x) + SSE), F = SS(x) / (SSE / error df), and its upper-tail p,
# where SS(x) is the sequential sum of squares of x after the base model. x is the marker coded as TASSEL 5 codes it:
# the copies of the major allele / 2 minus the major-allele frequency, a missing call imputed at that frequency (x = 0),
# and every other allele counted as zero copies. The major allele and its frequency are counted over the non-missing
# alleles of the joined genotype table, which is the phenotyped taxa for an intersect join and every genotyped taxon
# for a union join; ties go to TASSEL's nucleotide order (A, C, G, T, then the rest). That coding is the behavior under
# test, written from its description; the fit is independent of it. On complete biallelic data (columns missing = 0,
# alleles = 2) any affine coding of allele copies gives the same fit, so there the fixture is the textbook partial F
# test. A marker whose x has no component outside the base model (residual norm below 1e-10, TASSEL 5's cut) is not
# tested and has no row.
#
# Observations are the taxa with a genotype and every trait, factor, and covariate value: none is missing in these
# inputs. Trait and covariate values are rounded to 32-bit floats first, as TASSEL stores them (ADR-0023); Q3 is left out
# of the population structure (-excludeLastTrait). Every number is written with %.17g so reruns of the same image are
# byte-identical.
args <- commandArgs(trailingOnly = TRUE)
out <- args[[1]]
testdata <- args[[2]]
dir.create(out, recursive = TRUE, showWarnings = FALSE)

fmt <- function(x) ifelse(is.na(x), "NA", sprintf("%.17g", x))
write_tsv <- function(frame, name) {
  lines <- c(paste(names(frame), collapse = "\t"),
             apply(frame, 1, function(r) paste(r, collapse = "\t")))
  writeLines(lines, file.path(out, name), sep = "\n", useBytes = TRUE)
}
to_float <- function(x) readBin(writeBin(as.numeric(x), raw(), size = 4), "numeric", size = 4, n = length(x))
path <- function(...) file.path(testdata, ...)
clean <- function(lines) sub("\r$", "", lines)

# --- TASSEL text formats ------------------------------------------------------------------------------------

# A HapMap as a list of sites: name, chromosome, position, and the calls of every taxon as two-character strings
# ("NN" when missing). Calls are written either as two characters (AC, ++, NN) or as one IUPAC code (A, R, N).
iupac <- c(A = "AA", C = "CC", G = "GG", T = "TT", R = "AG", Y = "CT", S = "CG", W = "AT", K = "GT", M = "AC",
           N = "NN", "+" = "++", "-" = "--", "0" = "+-")
read_hapmap <- function(file) {
  lines <- clean(readLines(path(file)))
  rows <- strsplit(lines, "\t")
  taxa <- rows[[1]][-(1:11)]
  sites <- lapply(rows[-1], function(r) {
    calls <- r[-(1:11)]
    one <- nchar(calls) == 1
    calls[one] <- iupac[calls[one]]
    names(calls) <- taxa
    list(name = r[[1]], chr = r[[3]], pos = r[[4]], calls = calls)
  })
  list(taxa = taxa, sites = sites)
}

# '<Trait>' and '<Covariate>' files (names after the tag) and '<Phenotype>' files (a types line and a names line).
read_phenotype <- function(file) {
  lines <- clean(readLines(path(file)))
  lines <- lines[nzchar(trimws(lines))]
  header <- if (tolower(trimws(lines[[1]])) == "<phenotype>") 3 else which(startsWith(lines, "<Trait>"))[[1]]
  names <- strsplit(trimws(lines[[header]]), "\t")[[1]]
  names[[1]] <- "taxon"
  rows <- strsplit(trimws(lines[(header + 1):length(lines)]), "\t")
  frame <- as.data.frame(do.call(rbind, lapply(rows, `[`, seq_along(names))), stringsAsFactors = FALSE)
  names(frame) <- names
  frame
}

# --- TASSEL 5's marker coding -------------------------------------------------------------------------------

allele_order <- c("A", "C", "G", "T", "+", "-")
# The major allele over the non-missing alleles of `calls`, and its frequency.
major_allele <- function(calls) {
  alleles <- unlist(strsplit(calls, ""))
  alleles <- alleles[alleles != "N"]
  if (length(alleles) == 0) return(list(allele = NA_character_, freq = 0))
  counts <- table(alleles)
  order <- order(-as.numeric(counts), match(names(counts), allele_order))
  list(allele = names(counts)[order[[1]]], freq = max(counts) / length(alleles))
}
code_marker <- function(calls, major) {
  missing <- grepl("N", calls)
  copies <- (substr(calls, 1, 1) == major$allele) + (substr(calls, 2, 2) == major$allele)
  ifelse(missing, 0, copies / 2 - major$freq)
}

# --- the fits -----------------------------------------------------------------------------------------------

# run: the golden's name; genotype: a read_hapmap() result; d: one row per observation with a taxon column, the traits,
# factors, and covariates; frequency_taxa: the taxa the major allele is counted over.
scan <- function(run, genotype, d, traits, factors, covariates, frequency_taxa) {
  for (f in factors) d[[f]] <- factor(d[[f]])
  base <- paste(c("1", factors, covariates), collapse = " + ")
  rows <- list()
  for (site in genotype$sites) {
    major <- major_allele(site$calls[frequency_taxa])
    calls <- site$calls[d$taxon]
    d$x <- code_marker(calls, major)
    residual <- residuals(lm(as.formula(paste("x ~", base)), data = d))
    if (sqrt(sum(residual^2)) < 1e-10) next
    observed <- unlist(strsplit(calls[!grepl("N", calls)], ""))
    for (trait in traits) {
      a <- anova(lm(as.formula(paste(trait, "~", base, "+ x")), data = d))
      ss <- a["x", "Sum Sq"]
      sse <- a["Residuals", "Sum Sq"]
      df <- a["Residuals", "Df"]
      f <- ss / (sse / df)
      rows[[length(rows) + 1]] <- data.frame(
        run = run, trait = trait, marker = site$name, chr = site$chr, pos = site$pos, n = fmt(nrow(d)),
        missing = fmt(sum(grepl("N", calls))), alleles = fmt(length(unique(observed))), error_df = fmt(df),
        r2 = fmt(ss / (ss + sse)), F = fmt(f), p = fmt(pf(f, 1, df, lower.tail = FALSE)),
        log10p = fmt(pf(f, 1, df, lower.tail = FALSE, log.p = TRUE) / log(10)), stringsAsFactors = FALSE)
    }
  }
  do.call(rbind, rows)
}

float_columns <- function(frame, columns) {
  for (c in columns) frame[[c]] <- to_float(as.numeric(frame[[c]]))
  frame
}

# The tutorial runs: mdp_traits_nomissing with Q1 and Q2, intersect-joined with a chr 9 and 10 HapMap.
traits <- read_phenotype("phenotype/mdp_traits_nomissing.txt")
structure <- read_phenotype("tutorial/mdp_population_structure.txt")[, c("taxon", "Q1", "Q2")]
tutorial_traits <- c("EarHT", "dpoll", "EarDia")
tutorial <- merge(traits, structure, by = "taxon", sort = FALSE)
tutorial <- float_columns(tutorial, c(tutorial_traits, "Q1", "Q2"))
results <- list()
for (run in list(c("complete", "association/mdp_genotype_chr9_10_nomissing.hmp.txt"),
                 c("missing", "tutorial/mdp_genotype_chr9_10.hmp.txt"))) {
  genotype <- read_hapmap(run[[2]])
  d <- tutorial[tutorial$taxon %in% genotype$taxa, , drop = FALSE]
  stopifnot(!anyNA(d[, c(tutorial_traits, "Q1", "Q2")]))
  results[[run[[1]]]] <- scan(paste0("fast-association-tutorial/", run[[1]], ".max-p-1"), genotype, d,
                              tutorial_traits, character(0), c("Q1", "Q2"), d$taxon)
}

# The synthetic runs: fast_synthetic_traits (36 of the 40 genotyped taxa) with the GLM synthetic genotypes.
genotype <- read_hapmap("association/glm_synthetic.hmp.txt")
synthetic <- float_columns(read_phenotype("association/fast_synthetic_traits.txt"), c("y1", "y2", "y3", "c1", "c2"))
stopifnot(all(synthetic$taxon %in% genotype$taxa))
for (join in c("intersect", "union")) {
  frequency_taxa <- if (join == "intersect") synthetic$taxon else genotype$taxa
  results[[join]] <- scan(paste0("fast-association-synthetic/", join, ".max-p-1"), genotype, synthetic,
                          c("y1", "y2", "y3"), "grp", c("c1", "c2"), frequency_taxa)
}

write_tsv(do.call(rbind, results), "fast-association.tests.tsv")

# --- additive + dominance (TASSEL 5's EqtlAssociationPlugin, tassel-6#248) -----------------------------------------
#
# For every trait and marker of the unfiltered fast-association-dominance goldens this fits, with lm() and anova(),
#
#   y ~ factors + covariates + add (+ dom)
#
# and reports the marker's df, partial R^2 = SS(marker) / (SS(marker) + SSE), F = (SS(marker) / df) / (SSE / error df),
# and its upper-tail p, where SS(marker) is the sequential sum of squares of add and dom after the base model. The
# columns are coded as EqtlAssociationPlugin codes them: add is the copies of the major allele / 2, with a call N/N set
# to the mean of the other observations' add (not the joined taxa's frequency); dom is 1 when the call's two alleles
# differ, a half call such as AN included, and 0 otherwise, NN included. The major allele is counted as above. add is
# not tested when its residual after the base model has a norm below 1e-10, and dom is left out, giving 1 df, when its
# residual after the base model and add does: TASSEL 5's cut. The df is the TASSEL 5 behavior under test that its report
# does not show (it writes 1 on every row); the fit is independent of TASSEL. File columns: as fast-association.tests.tsv,
# plus half (calls with one allele missing), classes (distinct unordered calls without N), hets (calls with two
# different alleles, half calls included), and marker_df.
code_dominance <- function(calls, major) {
  missing <- calls == "NN"
  add <- ((substr(calls, 1, 1) == major$allele) + (substr(calls, 2, 2) == major$allele)) / 2
  add[missing] <- mean(add[!missing])
  list(add = add, dom = as.numeric(substr(calls, 1, 1) != substr(calls, 2, 2)))
}
residual_norm <- function(formula, d) sqrt(sum(residuals(lm(as.formula(formula), data = d))^2))

scan_dominance <- function(run, genotype, d, traits, factors, covariates, frequency_taxa) {
  for (f in factors) d[[f]] <- factor(d[[f]])
  base <- paste(c("1", factors, covariates), collapse = " + ")
  rows <- list()
  for (site in genotype$sites) {
    major <- major_allele(site$calls[frequency_taxa])
    calls <- site$calls[d$taxon]
    if (is.na(major$allele) || all(calls == "NN")) next
    coded <- code_dominance(calls, major)
    d$add <- coded$add
    d$dom <- coded$dom
    if (residual_norm(paste("add ~", base), d) < 1e-10) next
    terms <- if (residual_norm(paste("dom ~", base, "+ add"), d) < 1e-10) "add" else c("add", "dom")
    half <- grepl("N", calls) & calls != "NN"
    called <- calls[!grepl("N", calls)]
    classes <- unique(vapply(strsplit(called, ""), function(a) paste(sort(a), collapse = ""), ""))
    for (trait in traits) {
      a <- anova(lm(as.formula(paste(trait, "~", base, "+", paste(terms, collapse = " + "))), data = d))
      stopifnot(all(terms %in% rownames(a)))
      ss <- sum(a[terms, "Sum Sq"])
      marker_df <- sum(a[terms, "Df"])
      sse <- a["Residuals", "Sum Sq"]
      df <- a["Residuals", "Df"]
      f <- (ss / marker_df) / (sse / df)
      rows[[length(rows) + 1]] <- data.frame(
        run = run, trait = trait, marker = site$name, chr = site$chr, pos = site$pos, n = fmt(nrow(d)),
        missing = fmt(sum(calls == "NN")), half = fmt(sum(half)), classes = fmt(length(classes)),
        hets = fmt(sum(coded$dom)), marker_df = fmt(marker_df), error_df = fmt(df), r2 = fmt(ss / (ss + sse)),
        F = fmt(f), p = fmt(pf(f, marker_df, df, lower.tail = FALSE)),
        log10p = fmt(pf(f, marker_df, df, lower.tail = FALSE, log.p = TRUE) / log(10)), stringsAsFactors = FALSE)
    }
  }
  do.call(rbind, rows)
}

dominance <- list()
for (run in list(c("complete", "association/mdp_genotype_chr9_10_nomissing.hmp.txt"),
                 c("missing", "tutorial/mdp_genotype_chr9_10.hmp.txt"))) {
  genotype <- read_hapmap(run[[2]])
  d <- tutorial[tutorial$taxon %in% genotype$taxa, , drop = FALSE]
  dominance[[run[[1]]]] <- scan_dominance(paste0("fast-association-dominance-tutorial/", run[[1]], ".max-p-1"),
                                          genotype, d, tutorial_traits, character(0), c("Q1", "Q2"), d$taxon)
}
genotype <- read_hapmap("association/glm_synthetic.hmp.txt")
for (join in c("intersect", "union")) {
  frequency_taxa <- if (join == "intersect") synthetic$taxon else genotype$taxa
  dominance[[join]] <- scan_dominance(paste0("fast-association-dominance-synthetic/", join, ".max-p-1"), genotype,
                                      synthetic, c("y1", "y2", "y3"), "grp", c("c1", "c2"), frequency_taxa)
}
edges <- read_hapmap("association/fast_dominance_edges.hmp.txt")
stopifnot(all(synthetic$taxon %in% edges$taxa))
dominance[["edges"]] <- scan_dominance("fast-association-dominance-synthetic/edges.max-p-1", edges, synthetic,
                                       c("y1", "y2", "y3"), "grp", c("c1", "c2"), synthetic$taxon)

write_tsv(do.call(rbind, dominance), "fast-association-dominance.tests.tsv")
