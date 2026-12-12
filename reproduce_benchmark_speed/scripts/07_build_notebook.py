#!/usr/bin/env python3
"""Build and execute notebooks/speed_and_memory_benchmark.ipynb with printed
tables and embedded figures."""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
NB_DIR = ROOT / "notebooks"


def md_cell(src: str) -> dict:
    return {
        "cell_type": "markdown",
        "metadata": {},
        "source": [line + "\n" for line in src.strip("\n").split("\n")],
    }


def code_cell(src: str) -> dict:
    return {
        "cell_type": "code",
        "execution_count": None,
        "metadata": {},
        "outputs": [],
        "source": [line + "\n" for line in src.strip("\n").split("\n")],
    }


def main() -> None:
    cells = [
        md_cell("""
# Speed and Memory Benchmark: Laptop (4 CPUs, 16 GB RAM) vs. Standard HPC Job (16 CPUs, 64 GB RAM)

This notebook compares **runtime (wall clock)** and **peak memory usage (RAM)** across the same protein-to-genome mapping tools evaluated in the accuracy benchmark:

- **fastCDS map** (1 thread and multi-thread)
- **fastCDS map + validate (internal)** (built-in transcript alignment, primary chromosome)
- **fastCDS map + validate (BAM, no patches)** (NCBI BAM, `--no-placements`)
- **fastCDS map + validate (BAM + patches)** (NCBI BAM including alternate/patch loci)
- **GenomicFeatures (GRanges)** (`proteinToGenome` on an in-memory `cdsBy` `GRangesList`)
- **ensembldb** (`proteinToGenome` on Ensembl 113 SQLite `EnsDb`)
- **geneplot** (`gffutils` per-gene transcript-to-genome mapping)
- **TransVar (span-only)** (`transvar panno`)
- **Ensembl REST API** (`/map/translation`, serial web API)
- **UniProt Proteins API** (EBI `/coordinates`, serial web API)

Every tool was run end-to-end on the **same human GRCh38 query ladder** ($N = 100$ to $1{,}000{,}000$), measuring wall-clock time from process launch to output completion (including index or database loading) and peak resident set size via `wait4()`.

Two standard CPU job profiles were compared (no GPUs):
- **Laptop profile:** 4 CPU cores, 16 GB RAM limit.
- **Standard HPC job:** 16 CPU cores, 64 GB RAM limit.
"""),
        code_cell("""
from pathlib import Path
import pandas as pd
from IPython.display import Image, display

ROOT = Path("..").resolve()
TABLES = ROOT / "tables"
FIGURES_MAIN = ROOT / "figures" / "main"
FIGURES_SUPP = ROOT / "figures" / "supp"

pd.set_option("display.max_columns", 20)
pd.set_option("display.width", 140)

scaling = pd.read_csv(TABLES / "scaling_all_tools.tsv", sep="\\t")
summary = pd.read_csv(TABLES / "summary_table_speed_memory.tsv", sep="\\t")
grid = pd.read_csv(TABLES / "fastcds_threads_batch_grid.tsv", sep="\\t")
modes = pd.read_csv(TABLES / "fastcds_4modes_laptop_vs_hpc.tsv", sep="\\t")

print("Summary table (reference N per tool):")
display(summary[[
    "label", "ref_n",
    "laptop_wall_s", "laptop_qps", "laptop_rss_mb",
    "hpc_wall_s", "hpc_qps", "hpc_rss_mb",
]])
"""),
        md_cell("## 1. Main Fig 1A — Single-Thread Wall Time Scaling (Laptop Profile)"),
        code_cell("""
display(Image(filename=str(FIGURES_MAIN / "Fig1A_wall_time_scaling.png"), width=640))
"""),
        md_cell("## 2. Supplementary Fig S2 — Single-Thread Peak RAM Scaling (Laptop Profile)"),
        code_cell("""
display(Image(filename=str(FIGURES_SUPP / "FigS2_peak_ram_scaling.png"), width=640))
"""),
        md_cell("""
## 3. Supplementary Fig S2 — fastCDS Parallelism and Memory Control at 1,000,000 Queries

At $N = 1{,}000{,}000$ queries, `--threads` controls runtime while `--batch-size` bounds peak RAM by streaming chunks to disk. On a 16 GB laptop, chunked batching (`--batch-size 10000` or `50000`) keeps peak memory well below 16 GB with virtually no loss in speed.
"""),
        code_cell("""
display(Image(filename=str(FIGURES_SUPP / "FigS2_threads_batch_scaling.png"), width=940))
display(grid[["profile", "threads", "batch_label", "wall_s", "peak_rss_mb", "queries_per_s", "ok"]])
"""),
        md_cell("""
## 4. Supplementary Fig S2 — Speed and Peak RAM Boxplots (Laptop Profile)

Boxplots of speed (queries/s) and peak RAM (MB) for the **Laptop-constrained profile (4 CPUs, 16 GB RAM)** across all measured query sizes ($N$) per tool. Black dots show individual measured query sizes; red diamonds mark the mean.
"""),
        code_cell("""
display(Image(filename=str(FIGURES_SUPP / "FigS2_speed_and_ram_boxplots.png"), width=960))
mean_sum = pd.read_csv(TABLES / "mean_speed_ram_across_N.tsv", sep="\\t")
display(mean_sum[mean_sum["profile"] == "laptop_16g"][[
    "label", "n_points", "n_min", "n_max",
    "qps_mean", "qps_median", "qps_max",
    "rss_mean_mb", "rss_median_mb", "rss_max_mb",
]].round(2))
"""),
    ]

    nb = {
        "cells": cells,
        "metadata": {
            "kernelspec": {
                "display_name": "Python 3 (fastcds_bench)",
                "language": "python",
                "name": "python3",
            },
            "language_info": {"name": "python", "version": "3.10"},
        },
        "nbformat": 4,
        "nbformat_minor": 5,
    }
    NB_DIR.mkdir(parents=True, exist_ok=True)
    nb_path = NB_DIR / "speed_and_memory_benchmark.ipynb"
    with open(nb_path, "w") as f:
        json.dump(nb, f, indent=1)

    print(f"Executing {nb_path} ...", file=sys.stderr)
    subprocess.run(
        [
            "jupyter", "nbconvert",
            "--to", "notebook",
            "--execute",
            "--inplace",
            "--ExecutePreprocessor.timeout=300",
            str(nb_path),
        ],
        check=True,
    )
    print(f"Executed {nb_path} successfully.", file=sys.stderr)


if __name__ == "__main__":
    main()
