# Performance and benchmarking

Summary of fastCDS speed, memory scaling, and accuracy against existing protein-to-genome tools. All scripts and notebooks to reproduce these numbers live in [`reproduce_benchmark_speed/`](https://github.com/SotoLF/fastCDS/tree/main/reproduce_benchmark_speed), [`reproduce_benchmark_accuracy/`](https://github.com/SotoLF/fastCDS/tree/main/reproduce_benchmark_accuracy), and [`reproduce_grch37_grch38_results/`](https://github.com/SotoLF/fastCDS/tree/main/reproduce_grch37_grch38_results).

---

## Speed and memory

Every tool was timed end-to-end (from process start until all outputs were written, including loading its index or database) using `wait4()` across two CPU profiles: **Laptop** (4 CPU cores, 16 GB RAM) and **Standard HPC job** (16 CPU cores, 64 GB RAM). See [`reproduce_benchmark_speed/README.md`](https://github.com/SotoLF/fastCDS/blob/main/reproduce_benchmark_speed/README.md).

### All tools across Laptop (4 CPUs, 16 GB) vs. HPC (16 CPUs, 64 GB)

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
| **UniProt Proteins API** *(serial)* | 100 | 158.33 | 0.63 | 32 | 174.24 | 0.57 | 34 |

- At N = 10,000 queries on 1 thread, `fastCDS map` (0.62 s) is **~600× faster** than `GenomicFeatures` (374 s) and **~2,600× faster** than `ensembldb` (1,621 s).
- Even at **1,000,000 queries**, `--batch-size 50000` caps peak RAM at **583 MB** (4 threads, 7.13 s) vs. 5.1 GB in one-shot mode (`--batch-size 0`):

```bash
fastCDS map --index human.idx --bed queries.bed --out-dir results --threads 4 --batch-size 50000
```

---

## Accuracy vs other tools

### Multi-tool GRCh38 benchmark (`reproduce_benchmark_accuracy/`)

All tools were evaluated on **69,457 concordant** and **176 discordant** human GRCh38 RefSeq coding transcripts (**20,566 resolvable 20-aa tiles**) against NCBI's official RefSeq transcript-to-genome alignments:

| Tool | Concordant (69,457) | All discordant tiles A–E (20,566) | Discordant tx all-exact (176) |
|---|---:|---:|---:|
| **fastCDS map + validate (BAM + patches)** | 99.999% | **20,566 (100.00%)** | **176 (100.00%)** |
| **fastCDS map + validate (BAM, no patches)** | 99.999% | 19,232 (93.51%) | 124 (70.45%) |
| **fastCDS map + validate (internal)** | 99.999% | 17,813 (86.61%) | 123 (69.89%) |
| **fastCDS map** | 99.999% | 15,776 (76.71%) | 113 (64.20%) |
| **geneplot** *(RefSeq GTF)* | 99.999% | 15,776 (76.71%) | 113 (64.20%) |
| **GenomicFeatures (GRanges)** *(RefSeq GTF)* | **100.000%** | 15,438 (75.07%) | 103 (58.52%) |
| **TransVar (exon-level)** *(RefSeq GTF)* | 5.808% | 11,451 (55.68%) | 13 (7.39%) |
| **Ensembl REST** *(live, rel. 116)* | 71.50% *(1k; 96.6% of xref)* | 14,313 (69.60%) *(100% if seq-id)* | 103 (58.52%) |
| **ensembldb** *(EnsDb v113)* | 60.112% *(99.4% in v113)* | 13,821 (67.20%) *(93.7% if seq-id)* | 93 (52.84%) |
| **UniProt API** *(Proteins API `/coordinates`)* | — | 13,153 (63.96%) *(80.4% if seq-id)* | 86 (48.86%) |

See [`reproduce_benchmark_accuracy/README.md`](https://github.com/SotoLF/fastCDS/blob/main/reproduce_benchmark_accuracy/README.md) for category-by-category breakdowns, the `GenomicFeatures` ribosomal-frameshift drop, and the TransVar exon-vs-span analysis.

### Genome-wide RefSeq validation (`fastCDS validate`)

To test how well `fastCDS` handles real differences between transcripts and the reference genome, we evaluated all human RefSeq coding transcripts on **GRCh38** (69,633 transcripts) and **GRCh37** (67,161 transcripts) against NCBI's official transcript-to-genome alignments.

Most transcripts match the genome with no differences (**69,457** on GRCh38 and **64,908** on GRCh37); on these, all modes match NCBI on **99.999%** of whole proteins (69,456/69,457 on GRCh38; 64,907/64,908 on GRCh37; the single exception is `NM_001424184.1`, whose stop codon is completed by a poly-A tail).

The remaining transcripts (**176** on GRCh38; **2,253** on GRCh37) have sequence differences or special translation rules. Each protein is split into overlapping 20-amino-acid tiles. Tiles whose sequence is missing from both the main chromosome and every genome patch cannot be placed by anyone (including NCBI) and are excluded before scoring:

```text
GRCh38: 69,633 human RefSeq coding transcripts (0 excluded)
├── 69,457 matching the genome (99.75%) ──► 1 whole-protein check each (69,456 / 69,457 exact)
└── 176 with differences (0.25%) [A=88, B=18, C=56, D=3, E=11] ──► 20,649 tiles (20 aa, step 10 aa)
    ├── 83 unresolvable tiles (0.40%) [missing from main chromosome and every patch: 20 partial, 63 completely absent]
    │   └── excluded from test (even NCBI has no complete coordinates in GRCh38.p14)
    └── 20,566 resolvable tiles (99.60%) ◄── test set (all 176 transcripts have ≥1 resolvable tile)
        ├── 19,232 complete on the main chromosome
        └──  1,334 complete only on a genome patch or alternate region (283 partial + 1,051 absent on main chromosome)

GRCh37: 67,161 human RefSeq coding transcripts (0 excluded)
├── 64,908 matching the genome (96.65%) ──► 1 whole-protein check each (64,907 / 64,908 exact)
└── 2,253 with differences (3.35%) [A=1,669, B=158, C=369, D=46, E=11] ──► 188,629 tiles (20 aa, step 10 aa)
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
| **A** (substitutions only) | 5,722 *(0)* | 5,722 (100.00%) | 5,722 (100.00%) | 5,722 (100.00%) | 5,722 (100.00%) |
| **B** (extra bases in genome) | 1,361 *(0)* | 1,228 (90.23%) | 1,361 (100.00%) | 1,361 (100.00%) | 1,361 (100.00%) |
| **C** (extra bases in transcript) | 13,033 *(83)* | 8,442 (64.77%) | 10,346 (79.38%) | 11,708 (89.83%) | 13,033 (100.00%) |
| **D** (coding start outside chromosome) | 66 *(0)* | 0 (0.00%) | 0 (0.00%) | 57 (86.36%) | 66 (100.00%) |
| **E** (special translation rules: frameshifts / readthrough) | 384 *(0)* | 384 (100.00%) | 384 (100.00%) | 384 (100.00%) | 384 (100.00%) |
| **All resolvable tiles** | **20,566** *(83)* | **15,776 (76.71%)** | **17,813 (86.61%)** | **19,232 (93.51%)** | **20,566 (100.00%)** |
| **Transcripts (all resolvable tiles exact)** | **176** *(0)* | **113 (64.20%)** | **123 (69.89%)** | **124 (70.45%)** | **176 (100.00%)** |

#### GRCh37 (185,850 resolvable tiles; 2,779 unresolvable tiles and 3 fully unresolvable transcripts excluded)

| Category | Resolvable tiles (excluded) | Map | Internal | BAM (no placements) | BAM + placements |
|---|---:|---:|---:|---:|---:|
| **A** (substitutions only) | 134,491 *(0)* | 134,491 (100.00%) | 134,491 (100.00%) | 134,491 (100.00%) | 134,491 (100.00%) |
| **B** (extra bases in genome) | 11,015 *(0)* | 9,971 (90.52%) | 11,004 (99.90%) | 11,015 (100.00%) | 11,015 (100.00%) |
| **C** (extra bases in transcript) | 37,672 *(2,583)* | 18,643 (49.49%) | 34,270 (90.97%) | 36,423 (96.68%) | 37,672 (100.00%) |
| **D** (coding start outside chromosome) | 2,288 *(196)* | 0 (0.00%) | 0 (0.00%) | 1,763 (77.05%) | 2,288 (100.00%) |
| **E** (special translation rules: frameshifts / readthrough) | 384 *(0)* | 384 (100.00%) | 384 (100.00%) | 384 (100.00%) | 384 (100.00%) |
| **All resolvable tiles** | **185,850** *(2,779)* | **163,489 (87.97%)** | **180,149 (96.93%)** | **184,076 (99.05%)** | **185,850 (100.00%)** |
| **Transcripts (all resolvable tiles exact)** | **2,250** *(3)* | **1,815 (80.67%)** | **2,030 (90.22%)** | **2,111 (93.82%)** | **2,250 (100.00%)** |

Both BAM modes read the same NCBI alignment used to build the reference, so their numbers show exact projection fidelity (main chromosome only without placements, and main chromosome plus patches with placements). See [`reproduce_grch37_grch38_results/`](https://github.com/SotoLF/fastCDS/tree/main/reproduce_grch37_grch38_results) for scripts and full tables.

---

Next: [Architecture](Architecture) or [FAQ](FAQ).
