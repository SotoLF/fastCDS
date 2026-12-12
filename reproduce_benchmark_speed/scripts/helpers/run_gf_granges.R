#!/usr/bin/env Rscript
# Single-threaded GenomicFeatures (GRangesList) proteinToGenome runner.
args <- commandArgs(trailingOnly = TRUE)
enst_path <- args[1]
rds_path <- args[2]

suppressPackageStartupMessages({
  library(GenomicFeatures)
  library(ensembldb)
  library(GenomicRanges)
  library(IRanges)
})

cgl <- readRDS(rds_path)
ensts <- readLines(enst_path, warn = FALSE)
ensts <- ensts[nzchar(ensts)]
ir <- IRanges(start = rep(1L, length(ensts)), end = rep(50L, length(ensts)))
names(ir) <- ensts

gf <- getMethod("proteinToGenome", "GRangesList")
res <- suppressWarnings(gf(ir, cgl))
mapped <- sum(vapply(res, function(g) !is.null(g) && length(g) > 0L && all(start(g) > 0L), logical(1)))
cat(sprintf("genomicfeatures mapped %d / %d\n", mapped, length(ensts)))
