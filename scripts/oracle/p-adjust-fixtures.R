# R reference fixtures for multiple-testing corrections and genomic inflation (tassel-6#207, ADR-0029).
#
# Usage: Rscript p-adjust-fixtures.R OUT_DIR TESTDATA_DIR
#
# TESTDATA_DIR is testdata/. Everything is computed with base R's p.adjust() and qchisq(), never with TASSEL code:
#
#   p-adjust.tsv               families of p-values made here (seed 207): uniform, a mixture of null and strong
#                              signals, values spread over 1e-300 to 1, ties (repeated values, several p = 1), a single
#                              test, and untested markers (NA, which p.adjust leaves out of n); each p with its
#                              Bonferroni and Benjamini-Hochberg adjustments.
#   p-adjust.lambda.tsv        lambda GC of each family: qchisq(median(p), 1, lower.tail = FALSE) / qchisq(0.5, 1),
#                              the median over the tested markers.
#   glm-tutorial.p-adjust.tsv  the p column of the TASSEL 5 GLM tutorial golden
#                              (golden/glm-tutorial/mdp_traits.stats.full.txt) adjusted trait by trait over the markers
#                              with a p, as a user of TASSEL 5's report would; NaN (a monomorphic marker) is untested.
#   glm-tutorial.lambda.tsv    each tutorial trait's lambda GC from the same p column.
#
# Every number is written with %.17g so the files are byte-identical across runs of the same image, and a p made here
# reads back as the same double.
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
lambda_gc <- function(p) qchisq(median(p, na.rm = TRUE), 1, lower.tail = FALSE) / qchisq(0.5, 1)

adjusted <- function(family, p) {
  data.frame(
    family = family,
    index = as.character(seq_along(p)),
    p = fmt(p),
    bonferroni = fmt(p.adjust(p, "bonferroni")),
    bh = fmt(p.adjust(p, "BH")),
    stringsAsFactors = FALSE
  )
}
inflation <- function(family, p) {
  data.frame(
    family = family,
    tests = as.character(sum(!is.na(p))),
    median_p = fmt(median(p, na.rm = TRUE)),
    lambda = fmt(lambda_gc(p)),
    stringsAsFactors = FALSE
  )
}

# --- families made here ---------------------------------------------------------------------------------------

set.seed(207, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
missing <- runif(60)
missing[sample(60, 15)] <- NA
families <- list(
  uniform = runif(500),
  signal = c(runif(400), 10^-runif(100, 2, 40)),
  tiny = 10^-runif(200, 0, 300),
  ties = c(rep(c(0.001, 0.01, 0.05, 0.2, 0.5), times = c(3, 7, 2, 10, 4)), rep(1, 6), runif(20)),
  single = 0.003,
  missing = missing
)
# The families are shuffled so no file lists its p sorted.
families <- lapply(families, function(p) p[sample.int(length(p))])

write_tsv(do.call(rbind, Map(adjusted, names(families), families)), "p-adjust.tsv")
write_tsv(do.call(rbind, Map(inflation, names(families), families)), "p-adjust.lambda.tsv")

# --- the TASSEL 5 GLM tutorial golden ---------------------------------------------------------------------------

golden <- read.delim(file.path(testdata, "golden/glm-tutorial/mdp_traits.stats.full.txt"),
                     stringsAsFactors = FALSE, check.names = FALSE)
traits <- unique(golden$Trait)
tutorial <- do.call(rbind, lapply(traits, function(trait) {
  rows <- golden[golden$Trait == trait, ]
  p <- as.numeric(rows$p)
  data.frame(
    Trait = trait,
    Marker = rows$Marker,
    p = fmt(p),
    bonferroni = fmt(p.adjust(p, "bonferroni")),
    bh = fmt(p.adjust(p, "BH")),
    stringsAsFactors = FALSE
  )
}))
write_tsv(tutorial, "glm-tutorial.p-adjust.tsv")
write_tsv(do.call(rbind, lapply(traits, function(trait) {
  inflation(trait, as.numeric(golden$p[golden$Trait == trait]))
})), "glm-tutorial.lambda.tsv")
