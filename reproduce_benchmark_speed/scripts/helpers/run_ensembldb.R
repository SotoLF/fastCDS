#!/usr/bin/env Rscript
# Single-threaded ensembldb::proteinToGenome runner for matched speed/RAM benchmark.
args <- commandArgs(trailingOnly = TRUE)
ids_path <- args[1]
sqlite_path <- args[2]

suppressPackageStartupMessages({
  library(ensembldb)
  library(IRanges)
})

edb <- EnsDb(sqlite_path)
ids <- readLines(ids_path, warn = FALSE)
ids <- ids[nzchar(ids)]
ir <- IRanges(start = rep(1L, length(ids)), end = rep(50L, length(ids)))
names(ir) <- ids

res <- suppressWarnings(proteinToGenome(ir, edb, idType = "protein_id"))
mapped <- sum(vapply(res, function(g) length(g) > 0L && all(start(g) > 0L), logical(1)))
cat(sprintf("ensembldb mapped %d / %d\n", mapped, length(ids)))
