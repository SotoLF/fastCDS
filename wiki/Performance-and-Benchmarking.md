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

`benchmark_genome_wide/` evaluates `map` and `validate` across all human RefSeq transcripts on GRCh38 and GRCh37 against NCBI's transcript alignments (`knownrefseq_alns.bam`), including transcripts with mRNA/genome indels and substitutions. See [`benchmark_genome_wide/`](https://github.com/SotoLF/fastCDS/tree/main/benchmark_genome_wide) for scripts and full tables.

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
