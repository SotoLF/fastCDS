#!/usr/bin/env Rscript
# Install Bioconductor 3.22 packages needed for ensembldb and GenomicFeatures
# benchmarks into the active fastcds_bench conda environment.

repos <- "https://cloud.r-project.org"
options(repos = c(CRAN = repos))

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager", repos = repos)
}

BiocManager::install(version = "3.22", ask = FALSE, update = FALSE)

pkgs <- c(
  "ensembldb",
  "GenomicFeatures",
  "txdbmaker",
  "rtracklayer",
  "AnnotationHub",
  "EnsDb.Hsapiens.v86"
)

BiocManager::install(pkgs, ask = FALSE, update = FALSE, Ncpus = 8)

cat("\nInstalled Bioconductor package versions:\n")
for (p in pkgs) {
  cat(sprintf("  %-22s %s\n", p, as.character(packageVersion(p))))
}
