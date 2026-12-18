# Speed and Memory Benchmark: Laptop (16 GB RAM) vs. Standard HPC Job (64 GB RAM)

This folder measures **runtime (wall time)** and **peak memory (RAM)** for the same protein-to-genome mapping tools evaluated in [`../reproduce_benchmark_accuracy/`](../reproduce_benchmark_accuracy/), comparing two standard CPU job setups (no GPUs):

- **Laptop profile:** 4 CPU cores, 16 GB RAM limit.
- **Standard HPC job:** 16 CPU cores, 64 GB RAM limit.

Every tool was timed end-to-end (from process start until all outputs were written, including loading its index or database) using `wait4()` to record wall-clock time and exact peak RAM.

---

## Summary Results

### 1. All tools across Laptop (4 CPUs, 16 GB) vs. HPC (16 CPUs, 64 GB)

| Tool | Reference N | Laptop time (s) | Laptop speed (q/s) | Laptop RAM (MB) | HPC time (s) | HPC speed (q/s) | HPC RAM (MB) |
|---|---:|---:|---:|---:|---:|---:|---:|
| **fastCDS map (multi-thread)** | 1,000,000 | **7.13** *(4T)* | **140,272** | **583** | **4.71** *(16T)* | **212,314** | **616** |
| **fastCDS map (1 thread)** | 10,000 | **0.62** | **16,077** | **279** | **0.52** | **19,342** | **279** |
| **fastCDS map + validate (internal)** | 10,000 | 13.21 | 757 | 820 | 15.51 | 645 | 823 |
| **fastCDS map + validate (BAM, no patches)** | 10,000 | 16.02 | 624 | 849 | 18.41 | 543 | 846 |
| **fastCDS map + validate (BAM + patches)** | 10,000 | 20.01 | 500 | 993 | 21.99 | 455 | 997 |
| **TransVar (span-only)** | 1,000 | 1.63 | 612 | 151 | 1.65 | 606 | 152 |
| **geneplot** | 1,000 | 9.36 | 107 | 76 | 9.73 | 103 | 76 |
| **GenomicFeatures (GRanges)** | 10,000 | 373.66 | 26.8 | 1,501 | 341.34 | 29.3 | 1,505 |
| **ensembldb** *(Ensembl 113)* | 10,000 | 1,620.90 | 6.2 | 1,251 | 1,794.49 | 5.6 | 1,286 |
| **Ensembl REST API** *(serial)* | 1,000 | 1,240.55 | 0.81 | 23 | 1,238.58 | 0.81 | 23 |
| **UniProt Proteins API** *(serial)* | 100\* | 158.33 | 0.63 | 32 | 174.24 | 0.57 | 34 |

*\*UniProt API at N = 1,000 exceeded the 60-minute job limit in both profiles (~1.6 s/query including server retries).*

### 2. All four `fastCDS` modes at N = 100,000 queries (RefSeq GRCh38)

| Mode | Laptop time (4 CPUs) | Laptop RAM | HPC time (16 CPUs) | HPC RAM |
|---|---:|---:|---:|---:|
| **fastCDS map** | 1.09 s | 420 MB | 1.00 s | 420 MB |
| **fastCDS map + validate (internal)** | 64.00 s | 2.24 GB | 66.88 s | 2.24 GB |
| **fastCDS map + validate (BAM, no patches)** | 67.79 s | 2.39 GB | 75.42 s | 2.39 GB |
| **fastCDS map + validate (BAM + patches)** | 83.16 s | 3.06 GB | 86.40 s | 3.06 GB |

### 3. All four `fastCDS` modes on the 20,649 GRCh38 discordant tiles

| Mode | Laptop time (4 CPUs, 16 GB) | Laptop RAM | HPC time (16 CPUs, 64 GB) | HPC RAM |
|---|---:|---:|---:|---:|
| **fastCDS map** | 0.75 s | 264 MB | 0.54 s | 272 MB |
| **fastCDS map + validate (internal)** | 17.40 s | 928 MB | 13.39 s | 927 MB |
| **fastCDS map + validate (BAM, no patches)** | 17.69 s | 928 MB | 13.78 s | 927 MB |
| **fastCDS map + validate (BAM + patches)** | 24.36 s | 926 MB | 18.68 s | 927 MB |

### Main Takeaways

1. **Fits comfortably on a 16 GB laptop:** Even for **1,000,000 queries**, `fastCDS Map` finishes in **7.1 s** using **583 MB RAM** (`--batch-size 50000`) or **7.5 s** using **400 MB RAM** (`--batch-size 10000`), compared to **5.1 GB** in one-shot mode (`--batch-size 0`). All four validation modes (`Internal`, `BAM`, `BAM + patches`) run 100,000 queries in ~1 minute using **≤ 3.1 GB RAM**, and complete the 20,649 GRCh38 discordant tiles in **< 25 s** using **< 1 GB RAM**.
2. **HPC vs. Laptop:** Single-threaded tools (`GenomicFeatures`, `ensembldb`, `geneplot`, `TransVar`) and web APIs (`Ensembl REST`, `UniProt API`) show essentially the same runtime on a 16-CPU HPC job as on a 4-CPU laptop. `fastCDS Map` scales with threads, cutting 1,000,000 queries from **12.4 s** (1 thread) to **7.1 s** (4 threads, laptop) and **4.25 s** (16 threads, HPC, `--batch-size 10000`).
3. **Speed advantage:** At N = 10,000 queries (1 thread), `fastCDS Map` (0.62 s) is **~600× faster** than `GenomicFeatures` (374 s) and **~2,600× faster** than `ensembldb` (1,621 s). Even full `fastCDS BAM + patches` validation (20.0 s at N = 10,000) is **18× faster** than `GenomicFeatures` and **81× faster** than `ensembldb`.

---

## Folder Structure

```text
reproduce_benchmark_speed/
├── README.md
├── scripts/
│   ├── 01_prepare_speed_inputs.py              # Builds matched query ladder (N = 100..1,000,000) & indexes
│   ├── 02_build_gf_rds.R                       # Precomputes cdsBy(EnsDb v113) GRangesList for GenomicFeatures
│   ├── 03_run_tool_timing.py                   # wait4() wall-time + peak-RAM harness for all tools
│   ├── 04_run_fastcds_grid.py                  # fastCDS --threads x --batch-size grid at N = 1,000,000
│   ├── 05_run_fastcds_modes_20k.py             # fastCDS 4 modes on the 20,649 GRCh38 discordant tiles
│   ├── 05b_run_fastcds_validate_scaling.py     # fastCDS 4 modes scaling ladder (N = 100..100,000)
│   ├── 06_analyze_and_plot.py                  # Builds summary tables and Supplementary Fig S3 (threads/batch scaling)
│   ├── 07_build_notebook.py                    # Builds and executes the analysis notebook
│   ├── 09_make_fig1_laptop_illustrator.py      # Illustrator-editable Main Fig 1A (wall time scaling)
│   ├── submit_all_slurm.sh                     # Submits all Laptop & HPC SLURM jobs
│   ├── slurm_*.sbatch                          # Per-profile SLURM scripts (Laptop: 4 CPU/16 GB; HPC: 16 CPU/64 GB)
│   └── helpers/                                # Single-threaded per-tool runners (R and Python)
├── tables/
│   ├── scaling_all_tools.tsv                   # Full scaling data across both profiles
│   ├── summary_table_speed_memory.tsv          # Reference-N speed & RAM summary table
│   ├── mean_speed_ram_across_N.tsv             # Mean/median speed & RAM across measured N points
│   ├── fastcds_threads_batch_grid.tsv          # N = 1,000,000 threads x batch-size grid
│   └── fastcds_4modes_laptop_vs_hpc.tsv        # 4 fastCDS modes on the 20,649 GRCh38 discordant tiles
├── figures/
│   ├── main/
│   │   └── Fig1A_wall_time_scaling.{png,pdf}        # Main Fig 1A: single-thread wall time scaling (Laptop, Illustrator-ready)
│   └── supp/
│       └── FigS3_threads_batch_scaling.{png,pdf}    # Supp Fig S3: fastCDS threads x batch-size at 1M queries (Laptop vs. HPC)
├── notebooks/
│   └── speed_and_memory_benchmark.ipynb        # Executed notebook with tables and inline figures
├── results/                                    # Raw per-job timing TSVs
└── work/                                       # Query ladders, binary indexes, logs
```

---

## How to Reproduce

Uses the same conda environment (`fastcds_bench`) created in [`../reproduce_benchmark_accuracy/environment.yml`](../reproduce_benchmark_accuracy/environment.yml).

Before running, make sure the reference files are available (large files are excluded from git):
- Ensembl 115 human GTF: defaults to `../reproduce_isoform_results/data/Homo_sapiens.GRCh38.115.gtf.gz` (override with `ENS115_GTF_GZ`).
- Uncompressed `chr`-prefixed GRCh38 genome FASTA for TransVar (`data/GRCh38.primary_assembly.genome.fa`, or override with `GENOME_FA`):
  ```bash
  mkdir -p data
  curl -L https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_49/GRCh38.primary_assembly.genome.fa.gz | gunzip > data/GRCh38.primary_assembly.genome.fa
  ```
- Activate `conda activate fastcds_bench` before submitting jobs from inside `reproduce_benchmark_speed/`.

```bash
# 1. Build shared query ladders and tool indexes (SLURM)
PREP_ID=$(sbatch --parsable scripts/slurm_prep.sbatch)

# 2. Run all Laptop (4 CPUs, 16 GB) and HPC (16 CPUs, 64 GB) jobs in parallel
bash scripts/submit_all_slurm.sh "$PREP_ID"

# 3. Once all SLURM jobs finish, generate tables, figures, and executed notebook
conda activate fastcds_bench
python scripts/06_analyze_and_plot.py
python scripts/09_make_fig1_laptop_illustrator.py
python scripts/07_build_notebook.py
```
