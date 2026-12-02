# Independent REML fixtures for the MLM null model (tassel-6#196, ADR-0028, ADR-0029 kind 2).
#
# Usage: Rscript mlm-fixtures.R OUT_DIR TESTDATA_DIR
#
# For every null model of TASSEL 5's MLM goldens (testdata/golden/mlm-p3d, mlm-replicates, mlm-synthetic) this fits
# y = X b + Z u + e, u ~ N(0, sigma_g^2 K), e ~ N(0, sigma_e^2 I) by restricted maximum likelihood, written from the
# textbook definition in base R and nothing else: at each delta = sigma_e^2 / sigma_g^2 it factors
# H = Z K Z' + delta I by Cholesky, whitens y and X, and evaluates the REML log-likelihood of n - q orthonormal error
# contrasts with sigma_g^2 profiled out,
#
#   l(delta) = -(m log(2 pi s2) + log|H| + log|X' H^-1 X| - log|X' X| + m) / 2,   m = n - q,  s2 = y' P y / m.
#
# No eigendecomposition and no TASSEL code. delta is found by scanning 1001 values of log10(delta) evenly spaced on
# [-5, 5] (TASSEL 5's search interval) and polishing the best with optimize() between its neighbors; when the best is
# an end of the interval the end itself is reported, with boundary = low or high. Where H is not positive definite
# (an indefinite kinship at small delta) the likelihood is undefined and written as NA.
#
# Inputs follow TASSEL 5's null-model setup (CompressedMLMusingDoubleMatrix): the observations with the trait, every
# covariate and factor, a genotype (HapMap header taxon), and a kinship row; Q3 is left out of the population
# structure (-excludeLastTrait). Phenotype and kinship values are rounded to 32-bit floats first, as TASSEL stores
# them (ADR-0020, ADR-0023). Every number is written with %.17g so reruns of the same image are byte-identical.
#
# Files: mlm-null.tsv, one row per null model; mlm-null-profile.tsv, l(delta) for each model at delta = 10^-5,
# 10^-4, ..., 10^5, for checking the likelihood function itself.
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
to_float <- function(x) {
  result <- rep(NA_real_, length(x))
  ok <- !is.na(x)
  result[ok] <- readBin(writeBin(as.numeric(x[ok]), raw(), size = 4), "numeric", size = 4, n = sum(ok))
  result
}
path <- function(...) file.path(testdata, ...)

# --- TASSEL text formats ------------------------------------------------------------------------------------

# Square matrix: '##key=value' annotations, the taxa count, then one row per taxon (name, then every value).
read_kinship <- function(file) {
  lines <- readLines(path(file))
  lines <- lines[nzchar(trimws(lines)) & !startsWith(lines, "##")]
  count <- as.integer(trimws(lines[[1]]))
  cells <- strsplit(trimws(lines[2:(count + 1)]), "[ \t]+")
  names <- vapply(cells, `[`, "", 1)
  values <- t(vapply(cells, function(cell) as.numeric(cell[2:(count + 1)]), numeric(count)))
  values[] <- to_float(values)
  dimnames(values) <- list(names, names)
  values
}

# TASSEL phenotype files: '<Trait>' and '<Covariate>' files (names after the tag) and '<Phenotype>' files (a types
# line and a names line). Missing values are -999, NA, or NaN. Values stay text until a column is used.
read_phenotype <- function(file) {
  lines <- readLines(path(file))
  lines <- lines[nzchar(trimws(lines))]
  if (tolower(trimws(lines[[1]])) == "<phenotype>") {
    header <- 3
  } else {
    header <- which(startsWith(lines, "<Trait>"))[[1]]
  }
  names <- strsplit(trimws(lines[[header]]), "\t")[[1]]
  names[[1]] <- "taxon"
  rows <- strsplit(trimws(lines[(header + 1):length(lines)]), "\t")
  frame <- as.data.frame(do.call(rbind, lapply(rows, `[`, seq_along(names))), stringsAsFactors = FALSE)
  names(frame) <- names
  frame
}
numeric_column <- function(values) {
  values[values %in% c("-999", "NA", "NaN")] <- NA
  to_float(as.numeric(values))
}
hapmap_taxa <- function(file) strsplit(readLines(path(file), n = 1), "\t")[[1]][-(1:11)]

# --- REML ------------------------------------------------------------------------------------------------------

# The REML log-likelihood at delta, or NA where Z K Z' + delta I is not positive definite.
reml <- function(delta, y, X, A) {
  n <- length(y)
  m <- n - ncol(X)
  H <- A
  diag(H) <- diag(H) + delta
  R <- tryCatch(chol(H), error = function(e) NULL)
  if (is.null(R)) return(NA_real_)
  Xw <- backsolve(R, X, transpose = TRUE)
  yw <- backsolve(R, y, transpose = TRUE)
  qx <- qr(Xw)
  s2 <- sum(qr.resid(qx, yw)^2) / m
  log_det_h <- 2 * sum(log(diag(R)))
  log_det_xhx <- 2 * sum(log(abs(diag(qr.R(qx)))))
  log_det_xx <- 2 * sum(log(abs(diag(qr.R(qr(X))))))
  -(m * log(2 * pi * s2) + log_det_h + log_det_xhx - log_det_xx + m) / 2
}

fit_null <- function(label, y, X, Z, K) {
  A <- Z %*% K %*% t(Z)
  n <- length(y)
  m <- n - ncol(X)
  steps <- seq(-5, 5, length.out = 1001)
  values <- vapply(10^steps, function(delta) reml(delta, y, X, A), 0)
  best <- which.max(values)
  lower <- steps[max(1, best - 1)]
  upper <- steps[min(length(steps), best + 1)]
  if (is.na(values[max(1, best - 1)])) lower <- steps[best]
  polished <- optimize(function(s) reml(10^s, y, X, A), c(lower, upper), maximum = TRUE, tol = 1e-12)
  delta <- 10^polished$maximum
  value <- polished$objective
  boundary <- "none"
  for (end in c(1, length(steps))) {
    if (best == end && values[end] >= value) {
      delta <- 10^steps[end]
      value <- values[end]
      boundary <- if (end == 1) "low" else "high"
    }
  }
  H <- A
  diag(H) <- diag(H) + delta
  R <- chol(H)
  Xw <- backsolve(R, X, transpose = TRUE)
  yw <- backsolve(R, y, transpose = TRUE)
  genetic <- sum(qr.resid(qr(Xw), yw)^2) / m
  list(
    row = data.frame(
      model = label, observations = as.character(n), taxa = as.character(ncol(Z)),
      rank = as.character(qr(X)$rank), delta = fmt(delta),
      genetic_variance = fmt(genetic), residual_variance = fmt(delta * genetic),
      heritability = fmt(genetic / (genetic + delta * genetic)), log_likelihood = fmt(value), boundary = boundary,
      stringsAsFactors = FALSE
    ),
    profile = data.frame(
      model = label, delta = sprintf("1e%d", -5:5),
      log_likelihood = fmt(vapply(10^(-5:5), function(delta) reml(delta, y, X, A), 0)),
      stringsAsFactors = FALSE
    )
  )
}

# --- The null models of TASSEL 5's MLM goldens -----------------------------------------------------------------

results <- list()
add <- function(result) results[[length(results) + 1]] <<- result

# Tutorial traits (golden/mlm-p3d): two kinships, with and without Q1 and Q2.
traits <- read_phenotype("tutorial/mdp_traits.txt")
population <- read_phenotype("tutorial/mdp_population_structure.txt")
tutorial_taxa <- hapmap_taxa("tutorial/mdp_genotype_chr9_10.hmp.txt")
for (kinship_name in c("mdp_kinship", "centered_ibs")) {
  K <- read_kinship(if (kinship_name == "mdp_kinship") "tutorial/mdp_kinship.txt" else "golden/kinship/centered_ibs.txt")
  for (with_q in c(TRUE, FALSE)) {
    for (trait in c("EarHT", "dpoll", "EarDia")) {
      frame <- data.frame(taxon = traits$taxon, y = numeric_column(traits[[trait]]), stringsAsFactors = FALSE)
      if (with_q) {
        q <- population[match(frame$taxon, population$taxon), ]
        frame$q1 <- numeric_column(q$Q1)
        frame$q2 <- numeric_column(q$Q2)
      }
      keep <- complete.cases(frame) & frame$taxon %in% tutorial_taxa & frame$taxon %in% rownames(K)
      frame <- frame[keep, ]
      X <- if (with_q) cbind(1, frame$q1, frame$q2) else matrix(1, nrow(frame), 1)
      label <- sprintf("%s.%s.%s", kinship_name, if (with_q) "q" else "noq", trait)
      add(fit_null(label, frame$y, X, diag(nrow(frame)), K[frame$taxon, frame$taxon]))
    }
  }
}

# Replicated taxa (golden/mlm-replicates): earht with the rep factor, tutorial kinship, Z maps observations to taxa.
replicates <- read_phenotype("phenotype/earht_with_rep.txt")
K <- read_kinship("tutorial/mdp_kinship.txt")
frame <- data.frame(taxon = replicates$taxon, rep = replicates$rep, y = numeric_column(replicates$earht),
                    stringsAsFactors = FALSE)
frame <- frame[!is.na(frame$y) & frame$taxon %in% tutorial_taxa & frame$taxon %in% rownames(K), ]
taxa <- unique(frame$taxon)
Z <- outer(frame$taxon, taxa, "==") * 1
levels <- sort(unique(frame$rep))
X <- cbind(1, vapply(levels[-length(levels)], function(level) as.numeric(frame$rep == level), numeric(nrow(frame))))
add(fit_null("replicates.earht", frame$y, X, Z, K[taxa, taxa]))

# Synthetic traits (golden/mlm-synthetic): a full-rank and a rank-deficient kinship, covariate c1.
synthetic <- read_phenotype("association/mlm_synthetic_traits.txt")
synthetic_taxa <- hapmap_taxa("association/glm_synthetic.hmp.txt")
for (kinship_name in c("kinship", "kinship_singular")) {
  K <- read_kinship(sprintf("association/mlm_synthetic_%s.txt", kinship_name))
  for (trait in c("y_upper", "y_lower", "y_mid")) {
    frame <- data.frame(taxon = synthetic$taxon, y = numeric_column(synthetic[[trait]]),
                        c1 = numeric_column(synthetic$c1), stringsAsFactors = FALSE)
    frame <- frame[complete.cases(frame) & frame$taxon %in% synthetic_taxa & frame$taxon %in% rownames(K), ]
    add(fit_null(sprintf("synthetic.%s.%s", kinship_name, trait), frame$y, cbind(1, frame$c1),
                 diag(nrow(frame)), K[frame$taxon, frame$taxon]))
  }
}

write_tsv(do.call(rbind, lapply(results, `[[`, "row")), "mlm-null.tsv")
write_tsv(do.call(rbind, lapply(results, `[[`, "profile")), "mlm-null-profile.tsv")
