#!/usr/bin/env Rscript
# Pre-build the full human GRCh38 CDS-by-transcript GRangesList from EnsDb v113
# for the GenomicFeatures (GRanges) speed benchmark.

args <- commandArgs(trailingOnly = TRUE)
sqlite_path <- args[1]
out_rds <- args[2]

suppressPackageStartupMessages({
  library(ensembldb)
  library(GenomicFeatures)
})

t0 <- proc.time()
edb <- EnsDb(sqlite_path)
cgl <- cdsBy(edb, by = "tx")
saveRDS(cgl, out_rds)
cat(sprintf("Saved %s (%d transcripts) in %.2f s\n",
            out_rds, length(cgl), (proc.time() - t0)[["elapsed"]]))
