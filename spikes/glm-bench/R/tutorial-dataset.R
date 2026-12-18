#!/usr/bin/env Rscript
# The TASSEL tutorial panel (281 taxa x 3,093 sites, testdata/tutorial) in the benchmark's layout: a one-letter HapMap
# and a <Phenotype> file with traits y1 = EarHT, y2 = dpoll, y3 = EarDia and covariates Q1, Q2 (Q3 dropped, as
# -excludeLastTrait does). Taxa are those in both phenotype files, as -intersect keeps. Values are written as the
# exact double of the float both tools store.
#
# Usage: Rscript tutorial-dataset.R TESTDATA_TUTORIAL_DIR OUT_DIR
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
src <- args[1]
out <- args[2]
dir.create(out, showWarnings = FALSE, recursive = TRUE)

as_float <- function(x) readBin(writeBin(as.numeric(x), raw(), size = 4), "double", size = 4, n = length(x))
cell <- function(x) ifelse(is.na(x), "NaN", sprintf("%.17g", as_float(x)))

traits <- fread(file.path(src, "mdp_traits.txt"), skip = 1, header = FALSE, na.strings = "-999", fill = TRUE)
traits <- traits[, 1:4]
setnames(traits, c("Taxon", "y1", "y2", "y3"))
q <- fread(file.path(src, "mdp_population_structure.txt"), skip = 2, header = FALSE, fill = TRUE)
q <- q[, 1:3]
setnames(q, c("Taxon", "Q1", "Q2"))
p <- merge(traits, q, by = "Taxon", sort = FALSE)
lines <- c("<Phenotype>", "taxa\tdata\tdata\tdata\tcovariate\tcovariate", "Taxon\ty1\ty2\ty3\tQ1\tQ2",
           p[, paste(Taxon, cell(y1), cell(y2), cell(y3), cell(Q1), cell(Q2), sep = "\t")])
writeLines(lines, file.path(out, "pheno.txt"))

iupac <- c(AA = "A", CC = "C", GG = "G", TT = "T", NN = "N", AC = "M", CA = "M", AG = "R", GA = "R", AT = "W",
           TA = "W", CG = "S", GC = "S", CT = "Y", TC = "Y", GT = "K", TG = "K")
h <- readLines(file.path(src, "mdp_genotype.hmp.txt"))
h <- sub("[\r\t ]+$", "", h)
body <- strsplit(h[-1], "\t", fixed = TRUE)
conv <- vapply(body, function(f) {
  calls <- iupac[f[-(1:11)]]
  stopifnot(!anyNA(calls))
  paste(c(f[1:11], calls), collapse = "\t")
}, character(1))
writeLines(c(h[1], conv), file.path(out, "geno.hmp.txt"))
writeLines(c("source\ttestdata/tutorial (mdp_genotype.hmp.txt, mdp_traits.txt, mdp_population_structure.txt)",
             "traits\ty1=EarHT,y2=dpoll,y3=EarDia", "covariateNames\tQ1,Q2",
             paste0("taxa\t", length(strsplit(h[1], "\t")[[1]]) - 11), paste0("markers\t", length(conv))),
           file.path(out, "dataset.tsv"))
message("wrote ", out)
