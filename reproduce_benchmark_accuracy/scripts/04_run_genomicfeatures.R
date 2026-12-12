#!/usr/bin/env Rscript
# Run GenomicFeatures (GRangesList proteinToGenome) directly on the GRCh38
# RefSeq GTF for all 176 discordant transcripts (20,649 tiles).
#
# Important: GenomicFeatures' proteinToGenome(GRangesList) throws an
# "out-of-bounds indices" error for an entire IRanges batch if ANY query in
# that batch extends past the GTF CDS length (common in Category B transcripts
# where the RefSeq protein has extra bases absent from the primary chromosome).
# We therefore filter out-of-range tiles cleanly per transcript (with a per-tile
# tryCatch fallback) so in-bounds tiles are mapped accurately and out-of-bounds
# tiles are recorded as `out_of_range`.
#
# Usage:
#   Rscript scripts/04_run_genomicfeatures.R <discordant_refseq.gtf> <discordant_tiles_tx.tsv> <out.tsv>

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) {
  stop("usage: 04_run_genomicfeatures.R <gtf> <queries_tx.tsv> <out.tsv>")
}
gtf_path <- args[1]
queries_path <- args[2]
out_path <- args[3]

suppressPackageStartupMessages({
  library(txdbmaker)
  library(GenomicFeatures)
  library(ensembldb)
  library(GenomicRanges)
  library(IRanges)
  library(parallel)
})

t0 <- proc.time()
cat("Building TxDb from RefSeq GTF:", gtf_path, "\n")
txdb <- suppressWarnings(makeTxDbFromGFF(gtf_path, format = "gtf"))
cgl <- cdsBy(txdb, by = "tx", use.names = TRUE)
cds_lens <- sum(width(cgl))
cat(sprintf("Built cdsBy GRangesList: %d transcripts in %.2f s\n",
            length(cgl), (proc.time() - t0)[["elapsed"]]))

q <- read.table(queries_path, header = FALSE, sep = "\t", stringsAsFactors = FALSE,
                col.names = c("tx", "aa_start", "aa_end", "query_id"))
in_cgl <- q$tx %in% names(cgl)
missing_tx <- setdiff(unique(q$tx), names(cgl))
cat(sprintf("Loaded %d tile queries (%d unique transcripts, %d in TxDb cdsBy; dropped by makeTxDbFromGFF: %s)\n",
            nrow(q), length(unique(q$tx)), sum(unique(q$tx) %in% names(cgl)),
            paste(missing_tx, collapse = ", ")))

gf_map <- getMethod("proteinToGenome", "GRangesList")

by_tx <- split(seq_len(nrow(q)), q$tx)

map_one_tx <- function(tx_id) {
  idx <- by_tx[[tx_id]]
  out_lines <- character(0)
  if (!(tx_id %in% names(cgl))) {
    return(list(
      lines = paste(q$query_id[idx], "NA", "NA", "NA", "NA", "not_in_txdb", sep = "\t"),
      ok = 0L, fail = length(idx)
    ))
  }
  clen <- cds_lens[[tx_id]]
  sub_q <- q[idx, , drop = FALSE]
  in_bounds <- (sub_q$aa_start >= 1L) & (sub_q$aa_end * 3L <= clen)
  sub_cgl <- cgl[tx_id]

  res_list <- vector("list", nrow(sub_q))
  if (any(in_bounds)) {
    ib_idx <- which(in_bounds)
    ir <- IRanges(start = sub_q$aa_start[ib_idx], end = sub_q$aa_end[ib_idx])
    names(ir) <- rep(tx_id, length(ib_idx))
    batch_res <- suppressWarnings(tryCatch(
      gf_map(ir, sub_cgl),
      error = function(e) NULL
    ))
    if (!is.null(batch_res)) {
      for (k in seq_along(ib_idx)) res_list[[ib_idx[k]]] <- batch_res[[k]]
    } else {
      # Per-tile fallback if any single tile errored inside this transcript
      for (k in ib_idx) {
        ir1 <- IRanges(start = sub_q$aa_start[k], end = sub_q$aa_end[k])
        names(ir1) <- tx_id
        r1 <- suppressWarnings(tryCatch(gf_map(ir1, sub_cgl)[[1]], error = function(e) NULL))
        res_list[[k]] <- r1
      }
    }
  }

  ok <- 0L
  fail <- 0L
  lines <- vector("list", nrow(sub_q))
  for (k in seq_len(nrow(sub_q))) {
    qid <- sub_q$query_id[k]
    if (!in_bounds[k]) {
      lines[[k]] <- paste(qid, "NA", "NA", "NA", "NA", "out_of_range", sep = "\t")
      fail <- fail + 1L
      next
    }
    gr <- res_list[[k]]
    if (is.null(gr) || length(gr) == 0 || any(start(gr) < 1L) || any(end(gr) < 1L)) {
      lines[[k]] <- paste(qid, "NA", "NA", "NA", "NA", "no_result", sep = "\t")
      fail <- fail + 1L
      next
    }
    lines[[k]] <- paste(qid, as.character(seqnames(gr)), start(gr), end(gr),
                        as.character(strand(gr)), "ok", sep = "\t")
    ok <- ok + 1L
  }
  list(lines = unlist(lines, use.names = FALSE), ok = ok, fail = fail)
}

ncores <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = "8"))
if (is.na(ncores) || ncores < 1L) ncores <- 8L
t1 <- proc.time()
tx_names <- unique(q$tx)
parts <- mclapply(tx_names, map_one_tx, mc.cores = ncores)
cat(sprintf("GenomicFeatures proteinToGenome(GRangesList) finished in %.2f s\n",
            (proc.time() - t1)[["elapsed"]]))

con <- file(out_path, open = "w")
writeLines("query_id\tchrom\tstart\tend\tstrand\tstatus", con)
n_ok <- 0L
n_fail <- 0L
for (p in parts) {
  writeLines(p$lines, con)
  n_ok <- n_ok + p$ok
  n_fail <- n_fail + p$fail
}
close(con)
cat(sprintf("Wrote %s (ok=%d, fail/out_of_range/not_in_txdb=%d)\n", out_path, n_ok, n_fail))
