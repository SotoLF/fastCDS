#!/usr/bin/env Rscript
# Run ensembldb::proteinToGenome on the GRCh38 discordant-transcript tiles
# (mapped from RefSeq NM/NP -> Ensembl ENSP via work/crossrefs.tsv).
#
# Supports optional sharding for SLURM job arrays:
#   Rscript scripts/05_run_ensembldb.R <ensdb_source> <queries_ensp.tsv> <out.tsv> [shard_idx num_shards]

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3 || length(args) > 5) {
  stop("usage: 05_run_ensembldb.R <ensdb_source> <queries_ensp.tsv> <out.tsv> [shard_idx num_shards]")
}
ensdb_src <- args[1]
queries_path <- args[2]
out_path <- args[3]
shard_idx <- if (length(args) >= 4) as.integer(args[4]) else 1L
num_shards <- if (length(args) >= 5) as.integer(args[5]) else 1L

suppressPackageStartupMessages({
  library(ensembldb)
  library(IRanges)
  library(GenomicRanges)
  library(parallel)
})

cache_dir <- Sys.getenv("ANNOTATION_HUB_CACHE",
                        unset = "/data1/peerd/sotougl/fastCDS/reproduce_benchmark_accuracy/data/ah_cache")

if (ensdb_src == "EnsDb.Hsapiens.v86") {
  sqlite_path <- system.file("extdata/EnsDb.Hsapiens.v86.sqlite", package = "EnsDb.Hsapiens.v86")
} else if (grepl("^AH[0-9]+$", ensdb_src)) {
  suppressPackageStartupMessages(library(AnnotationHub))
  ah <- AnnotationHub(cache = cache_dir)
  edb0 <- ah[[ensdb_src]]
  sqlite_path <- dbconn(edb0)@dbname
} else {
  sqlite_path <- ensdb_src
}
cat(sprintf("Shard %d/%d using EnsDb SQLite: %s\n", shard_idx, num_shards, sqlite_path))

q <- read.table(queries_path, header = TRUE, sep = "\t", stringsAsFactors = FALSE,
                na.strings = "", quote = "", comment.char = "")
has_ensp <- !is.na(q$ensp_base) & nzchar(q$ensp_base)

# Shard evenly by row index so even large transcripts are balanced across shards
q_rows <- seq_len(nrow(q))
keep <- ((q_rows - 1L) %% num_shards) == (shard_idx - 1L)
q <- q[keep, , drop = FALSE]
has_ensp <- has_ensp[keep]
cat(sprintf("Shard %d/%d: %d tiles (%d with ENSP xref)\n", shard_idx, num_shards, nrow(q), sum(has_ensp)))

# Further split into chunks for parallel cores within this shard
ncores <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = "4"))
if (is.na(ncores) || ncores < 1L) ncores <- 4L

# Group by ENSP inside this shard (each group small because tiles were round-robin sharded!)
q$grp <- ifelse(has_ensp, q$ensp_base, "__NO_XREF__")
by_grp <- split(seq_len(nrow(q)), q$grp)

run_one_grp <- function(grp_name) {
  idx <- by_grp[[grp_name]]
  sub_q <- q[idx, , drop = FALSE]
  if (grp_name == "__NO_XREF__") {
    return(list(
      lines = paste(sub_q$query_id, "NA", "NA", "NA", "NA", "no_ensembl_xref", sep = "\t"),
      ok = 0L, fail = nrow(sub_q)
    ))
  }
  edb <- EnsDb(sqlite_path)
  ir <- IRanges(start = sub_q$aa_start, end = sub_q$aa_end)
  names(ir) <- rep(grp_name, nrow(sub_q))
  res <- suppressWarnings(tryCatch(
    proteinToGenome(ir, edb, idType = "protein_id"),
    error = function(e) vector("list", nrow(sub_q))
  ))
  ok <- 0L
  fail <- 0L
  lines <- vector("list", nrow(sub_q))
  for (k in seq_len(nrow(sub_q))) {
    qid <- sub_q$query_id[k]
    gr <- res[[k]]
    if (is.null(gr) || length(gr) == 0 || (is.list(gr) && all(sapply(gr, length) == 0))) {
      lines[[k]] <- paste(qid, "NA", "NA", "NA", "NA", "no_result", sep = "\t")
      fail <- fail + 1L
      next
    }
    starts <- start(gr)
    ends <- end(gr)
    if (any(starts < 1L) || any(ends < 1L)) {
      lines[[k]] <- paste(qid, "NA", "NA", "NA", "NA", "out_of_range", sep = "\t")
      fail <- fail + 1L
      next
    }
    lines[[k]] <- paste(qid, as.character(seqnames(gr)), starts, ends,
                        as.character(strand(gr)), "ok", sep = "\t")
    ok <- ok + 1L
  }
  list(lines = unlist(lines, use.names = FALSE), ok = ok, fail = fail)
}

t0 <- proc.time()
parts <- mclapply(names(by_grp), run_one_grp, mc.cores = ncores)
cat(sprintf("Shard %d/%d finished in %.2f s\n", shard_idx, num_shards, (proc.time() - t0)[["elapsed"]]))

con <- file(out_path, open = "w")
if (shard_idx == 1L) {
  writeLines("query_id\tchrom\tstart\tend\tstrand\tstatus", con)
}
n_ok <- 0L
n_fail <- 0L
for (p in parts) {
  writeLines(p$lines, con)
  n_ok <- n_ok + p$ok
  n_fail <- n_fail + p$fail
}
close(con)
cat(sprintf("Wrote %s (ok=%d, fail/no_xref=%d)\n", out_path, n_ok, n_fail))
