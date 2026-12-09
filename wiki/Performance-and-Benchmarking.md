# Performance and benchmarking

Summary of fastCDS speed, memory scaling, and accuracy against existing protein-to-genome tools. All scripts and notebooks to reproduce these numbers live in [`reproduce_benchmarking_figures/`](https://github.com/SotoLF/fastCDS/tree/main/reproduce_benchmarking_figures) and [`benchmark_genome_wide/`](https://github.com/SotoLF/fastCDS/tree/main/benchmark_genome_wide).

---

## Speed and memory

Measured on the human GENCODE v49 index (3.17 GB GTF -> ~298 MB `.idx`).

### Single-threaded scaling

Median of 3 runs on 1 thread:

| Queries | Wall time (`all`) | Peak RAM (`all`) | Wall time (`isoform`) | Peak RAM (`isoform`) |
|---:|---:|---:|---:|---:|
| 100 | 1.7 s | 847 MB | 1.6 s | 847 MB |
| 1,000 | 2.1 s | 858 MB | 1.7 s | 859 MB |
| 10,000 | 5.5 s | 974 MB | 3.3 s | 974 MB |
| 100,000 | 37.0 s | 2,126 MB | 17.6 s | 2,125 MB |

Small runs are dominated by the one-time ~1.5 s index load; above that, runtime scales linearly with query count.

### Multi-threading and memory cap (`--threads` and `--batch-size`)

- `--threads N` parallelizes query mapping and file output (cuts wall time).
- `--batch-size N` streams results to disk in chunks of `N` and frees each chunk (caps peak RAM with identical output).

**Wall time (seconds)** for **1,000,000 queries** (`--output coding`):

| Threads | One-shot (no batch) | `--batch-size 100000` | `--batch-size 50000` | `--batch-size 10000` |
|---:|---:|---:|---:|---:|
| 1 | 22.9 | 18.7 | 18.4 | 19.0 |
| 2 | 15.6 | 15.4 | 15.1 | 15.1 |
| 4 | 12.6 | 13.2 | 13.2 | 13.1 |
| 8 | 11.2 | 12.2 | 12.3 | 12.3 |
| 16 | **10.8** | 12.1 | 12.0 | 12.0 |
| **Peak RAM** | **13.3 GB** | **2.4 GB** | **1.6 GB** | **0.9 GB** |

Peak RAM depends only on `--batch-size`, not on `--threads`. Using `--batch-size 10000` cuts memory ~14x (0.9 GB vs 13.3 GB) for only ~10–15% extra runtime:

```bash
fastCDS map --index human.idx --bed queries.bed --out-dir results --threads 8 --batch-size 10000
```

---

## Accuracy vs other tools

### Stratified 5,000-query cross-validation

To test edge cases rather than only easy transcripts, 5,000 queries were sampled across 9 categories (single-exon, multi-exon, codons split across exons, `+` and `-` strands, incomplete CDS, selenoproteins, single-exon genes, and >20-exon genes). fastCDS was indexed on each comparator's matching Ensembl release so annotation drift is excluded.

| Comparator (Ensembl release) | Exact agreement | Notes |
|---|---|---|
| **ensembldb** (v86) | **100.00%** (5,000 / 5,000) | Zero off-by-one or structural mismatches across all 9 categories |
| **GenomicFeatures** (v86) | **100.00%** (5,000 / 5,000) | Exact pairwise match with fastCDS and ensembldb |
| **TransVar** (v95) | **100.00%** (single-exon) | TransVar outputs one outer span only, so multi-exon blocks cannot be compared directly |
| **Ensembl REST** (v115) | **99.06%** (4,953 / 5,000) | 100% exact on all 8 complete-CDS categories; 37 differences (<= 2 nt) occur only on 5'-incomplete CDS due to phase-offset convention (10 queries errored on REST) |

**Why incomplete CDS differs from Ensembl REST:** For `cds_start_NF` models, fastCDS, ensembldb, and TransVar all anchor residue 1 at the first annotated CDS base and agree 100%. Ensembl REST shifts by the GTF CDS phase (1–2 nt).

### Genome-wide RefSeq validation (`fastCDS validate`)

To test how well `fastCDS` handles real differences between transcripts and the reference genome, we evaluated all human RefSeq coding transcripts on **GRCh38** (69,633 transcripts) and **GRCh37** (67,161 transcripts) against NCBI's official transcript-to-genome alignments.

Most transcripts match the genome with no differences (**69,457** on GRCh38 and **64,908** on GRCh37); on these, all modes match NCBI on **99.999%** of whole proteins (69,456/69,457 on GRCh38; 64,907/64,908 on GRCh37; the single exception is `NM_001424184.1`, whose stop codon is completed by a poly-A tail).

The remaining transcripts (**176** on GRCh38; **2,253** on GRCh37) have sequence differences or special translation rules. Each protein is split into overlapping 20-amino-acid tiles. Tiles whose sequence is missing from both the main chromosome and every genome patch cannot be placed by anyone (including NCBI) and are excluded before scoring:

```text
GRCh38: 69,633 human RefSeq coding transcripts (0 excluded)
├── 69,457 matching the genome (99.75%) ──► 1 whole-protein check each (69,456 / 69,457 exact)
└── 176 with differences (0.25%) [A1=88, A2=18, B=56, C=3, D=11] ──► 20,649 tiles (20 aa, step 10 aa)
    ├── 83 unresolvable tiles (0.40%) [missing from main chromosome and every patch: 20 partial, 63 completely absent]
    │   └── excluded from test (even NCBI has no complete coordinates in GRCh38.p14)
    └── 20,566 resolvable tiles (99.60%) ◄── test set (all 176 transcripts have ≥1 resolvable tile)
        ├── 19,232 complete on the main chromosome
        └──  1,334 complete only on a genome patch or alternate region (283 partial + 1,051 absent on main chromosome)

GRCh37: 67,161 human RefSeq coding transcripts (0 excluded)
├── 64,908 matching the genome (96.65%) ──► 1 whole-protein check each (64,907 / 64,908 exact)
└── 2,253 with differences (3.35%) [A1=1,669, A2=158, B=369, C=46, D=11] ──► 188,629 tiles (20 aa, step 10 aa)
    ├── 2,779 unresolvable tiles (1.47%) [missing from main chromosome and every patch: 780 partial, 1,999 completely absent]
    │   └── excluded from test (includes 3 transcripts with 0 resolvable tiles anywhere in GRCh37.p13)
    └── 185,850 resolvable tiles (98.53%) ◄── test set (2,250 of 2,253 transcripts have ≥1 resolvable tile)
        ├── 184,076 complete on the main chromosome
        └──   1,774 complete only on a genome patch or alternate region (427 partial + 1,347 absent on main chromosome)
```

Four modes are compared on the resolvable test set:
- **Map**: maps directly from the gene annotation file.
- **Internal**: checks and corrects coordinates with fastCDS's built-in alignment (no BAM file, main chromosome only).
- **BAM (no placements)**: uses NCBI's alignment on the main chromosome only (no patches or alternate regions).
- **BAM + placements**: uses NCBI's alignment on the main chromosome and also checks genome patches and alternate regions.

#### GRCh38 (20,566 resolvable tiles; 83 unresolvable tiles excluded)

| Category | Resolvable tiles (excluded) | Map | Internal | BAM (no placements) | BAM + placements |
|---|---:|---:|---:|---:|---:|
| **A1** (substitutions only) | 5,722 *(0)* | 5,722 (100.00%) | 5,722 (100.00%) | 5,722 (100.00%) | 5,722 (100.00%) |
| **A2** (extra bases in genome) | 1,361 *(0)* | 1,228 (90.23%) | 1,361 (100.00%) | 1,361 (100.00%) | 1,361 (100.00%) |
| **B** (extra bases in transcript) | 13,033 *(83)* | 8,442 (64.77%) | 10,346 (79.38%) | 11,708 (89.83%) | 13,033 (100.00%) |
| **C** (coding start outside chromosome) | 66 *(0)* | 0 (0.00%) | 0 (0.00%) | 57 (86.36%) | 66 (100.00%) |
| **D** (special translation rules: frameshifts / readthrough) | 384 *(0)* | 384 (100.00%) | 384 (100.00%) | 384 (100.00%) | 384 (100.00%) |
| **All resolvable tiles** | **20,566** *(83)* | **15,776 (76.71%)** | **17,813 (86.61%)** | **19,232 (93.51%)** | **20,566 (100.00%)** |
| **Transcripts (all resolvable tiles exact)** | **176** *(0)* | **113 (64.20%)** | **123 (69.89%)** | **124 (70.45%)** | **176 (100.00%)** |

#### GRCh37 (185,850 resolvable tiles; 2,779 unresolvable tiles and 3 fully unresolvable transcripts excluded)

| Category | Resolvable tiles (excluded) | Map | Internal | BAM (no placements) | BAM + placements |
|---|---:|---:|---:|---:|---:|
| **A1** (substitutions only) | 134,491 *(0)* | 134,491 (100.00%) | 134,491 (100.00%) | 134,491 (100.00%) | 134,491 (100.00%) |
| **A2** (extra bases in genome) | 11,015 *(0)* | 9,971 (90.52%) | 11,004 (99.90%) | 11,015 (100.00%) | 11,015 (100.00%) |
| **B** (extra bases in transcript) | 37,672 *(2,583)* | 18,643 (49.49%) | 34,270 (90.97%) | 36,423 (96.68%) | 37,672 (100.00%) |
| **C** (coding start outside chromosome) | 2,288 *(196)* | 0 (0.00%) | 0 (0.00%) | 1,763 (77.05%) | 2,288 (100.00%) |
| **D** (special translation rules: frameshifts / readthrough) | 384 *(0)* | 384 (100.00%) | 384 (100.00%) | 384 (100.00%) | 384 (100.00%) |
| **All resolvable tiles** | **185,850** *(2,779)* | **163,489 (87.97%)** | **180,149 (96.93%)** | **184,076 (99.05%)** | **185,850 (100.00%)** |
| **Transcripts (all resolvable tiles exact)** | **2,250** *(3)* | **1,815 (80.67%)** | **2,030 (90.22%)** | **2,111 (93.82%)** | **2,250 (100.00%)** |

Both BAM modes read the same NCBI alignment used to build the reference, so their numbers show exact projection fidelity (main chromosome only without placements, and main chromosome plus patches with placements). See [`benchmark_genome_wide/`](https://github.com/SotoLF/fastCDS/tree/main/benchmark_genome_wide) for scripts and full tables.

---

## Speed vs other tools

End-to-end single-threaded comparison (process start to output written, including index loading) on Ensembl v86:

| Metric | fastCDS | ensembldb | Ensembl REST |
|---|---|---|---|
| Exact agreement | Reference | 100.00% (5,000 / 5,000) | 99.06% (4,953 / 5,000) |
| Runtime (1 thread) | **1.70 s** (N = 10,000) | 1,672 s (N = 10,000) | 773 s (N = 1,000) |
| Peak RAM | 808 MB (N = 10,000) | 1,191 MB (N = 10,000) | 28 MB (client only) |
| Throughput | **5,886 q/s** | 6.0 q/s | 1.3 q/s |
| Multi-threading | Yes (OpenMP) | No | N/A |
| Disk index / DB size | 87 MB (`.idx`) | 333 MB (SQLite) | Remote |

At N = 10,000 on 1 thread, fastCDS is **~980x faster than ensembldb** and **~4,560x faster than Ensembl REST**.

### Scaling vs ensembldb (1 thread)

| Queries | fastCDS time | fastCDS RAM | ensembldb time | ensembldb RAM |
|---:|---:|---:|---:|---:|
| 100 | 1.54 s | 661 MB | 23.8 s | 1,152 MB |
| 1,000 | 1.49 s | 673 MB | 187.3 s | 1,160 MB |
| 10,000 | 1.70 s | 808 MB | 1,671.9 s | 1,191 MB |
| 100,000 | 5.23 s | 1,927 MB | — | — |
| 1,000,000 | 204.4 s | 7,972 MB | — | — |

### Comparison with `GenomicFeatures::proteinToGenome` (N = 1,000, 1 thread)

| Tool | Setup / load | Map (1,000) | Total | Peak RAM |
|---|---:|---:|---:|---:|
| **fastCDS** | 1.19 s | **0.014 s** | **1.20 s** | 674 MB |
| GenomicFeatures | 5.99 s | 37.71 s | 43.70 s | 1,364 MB |
| ensembldb | — | 160.12 s | 160.12 s | 1,163 MB |

**geneplot** (Python, `gffutils` + BioPython) maps one gene at a time from a SQLite database at ~14 genes/s and is aimed at single-gene figures rather than proteome-scale batches.

---

Next: [Architecture](Architecture) or [FAQ](FAQ).
