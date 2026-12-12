# GRCh38 Discordant RefSeq Transcripts: Multi-Tool Accuracy Benchmark

This directory benchmarks **fastCDS** (all four modes from [`../reproduce_grch37_grch38_results/`](../reproduce_grch37_grch38_results/)) against external protein-to-genome coordinate mapping software across all **176 human GRCh38 discordant RefSeq coding transcripts** (**20,649** sliding-window tiles of 20 aa with step 10 aa; **20,566 resolvable tiles** and **83 unresolvable tiles** excluded because even NCBI has no complete placement in GRCh38.p14).

Ground truth is taken directly from NCBI's official RefSeq transcript-to-genome alignments (`GCF_000001405.40_GRCh38.p14_knownrefseq_alns.bam`) built independently in `../reproduce_grch37_grch38_results/grch38/truth/`.

---

## Main Results (GRCh38 — 69,457 Concordant + 176 Discordant Transcripts / 20,566 Resolvable Tiles)

Categories of GRCh38 human RefSeq coding transcripts (**Concordant** baseline + five exclusive discordance categories **A–E**):
- **Concordant** (*n* = 69,457 tx; 99.75%): exact match to the primary chromosome (1 whole-protein query each; `Ensembl REST` evaluated on a fixed random sample of 1,000 concordant transcripts; `UniProt /coordinates` temporarily unavailable due to live EBI HTTP 500 outage).
- **A** (*n* = 88 tx; 5,722 tiles): single-base substitutions only.
- **B** (*n* = 18 tx; 1,361 tiles): extra bases in the genome (absent from transcript).
- **C** (*n* = 56 tx; 13,033 resolvable tiles, 83 excluded): extra bases in the transcript (absent from primary chromosome; includes patch-only exons).
- **D** (*n* = 3 tx; 66 tiles): coding sequence starts outside the primary chromosome.
- **E** (*n* = 11 tx; 384 tiles): translation exceptions (programmed ribosomal frameshifts in *OAZ1–3* and *PEG10*, plus stop-codon readthrough in *VEGFA*).

| Tool | Concordant (69,457) | A (5,722) | B (1,361) | C (13,033) | D (66) | E (384) | All discordant tiles A–E (20,566) | Discordant tx all-exact (176) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **fastCDS map + validate (BAM + patches)†** | 99.999% | **100.00%** | **100.00%** | **100.00%** | **100.00%** | **100.00%** | **20,566 (100.00%)** | **176 (100.00%)** |
| **fastCDS map + validate (BAM, no patches)†** | 99.999% | 100.00% | 100.00% | 89.83% | 86.36% | 100.00% | 19,232 (93.51%) | 124 (70.45%) |
| **fastCDS map + validate (internal)** | 99.999% | 100.00% | 100.00% | 79.38% | 0.00% | 100.00% | 17,813 (86.61%) | 123 (69.89%) |
| **fastCDS map** | 99.999% | 100.00% | 90.23% | 64.77% | 0.00% | 100.00% | 15,776 (76.71%) | 113 (64.20%) |
| **geneplot** *(RefSeq GTF)* | 99.999% | 100.00% | 90.23% | 64.77% | 0.00% | 100.00% | 15,776 (76.71%) | 113 (64.20%) |
| **GenomicFeatures (GRanges)** *(RefSeq GTF)* | **100.000%** | 100.00% | 90.23% | 64.77% | 0.00% | 11.98% | 15,438 (75.07%) | 103 (58.52%) |
| **Ensembl REST‡** *(live, rel. 116)* | 71.50% *(1k; 96.6% of xref)* | 79.38% | 69.73% | 65.30% | **100.00%** | 64.06% | 14,313 (69.60%) | 103 (58.52%) |
| **ensembldb‡** *(EnsDb v113, AH119325)* | 60.112% *(99.4% in v113)* | 70.94% | 69.29% | 65.30% | **100.00%** | 63.28% | 13,821 (67.20%) | 93 (52.84%) |
| **UniProt API‡** *(Proteins API `/coordinates`)* | — | 66.76% | 69.21% | 62.01% | **100.00%** | 63.28% | 13,153 (63.96%) | 86 (48.86%) |
| **TransVar (exon-level)** *(RefSeq GTF)* | 5.808% | 64.63% | 61.79% | 52.08% | 0.00% | 32.55% | 11,451 (55.68%) | 13 (7.39%) |
| **TransVar (span-only)\*** *(RefSeq GTF)* | 99.374% | 100.00% | 90.23% | 64.77% | 0.00% | 38.54% | 15,540 (75.56%) | 103 (58.52%) |
| **TransVar HGVS (span-only)\*** *(RefSeq GTF)* | — | 99.90% | 89.79% | 63.86% | 0.00% | 37.50% | 15,405 (74.91%) | 95 (53.98%) |

*†`fastCDS` BAM modes read NCBI's official RefSeq alignment BAM used to build the ground truth (measuring projection fidelity); `map` and `internal` do not use the BAM.*
*‡Ensembl and UniProt tools require RefSeq → ENSP/UniProt cross-references (`gene2ensembl`) and map within their own catalogs. Patch contig names (`HG*_PATCH`) are normalized to RefSeq `NW_*`/`NT_*` accessions before scoring. Conditional on identical protein sequence in the tool's catalog (`seq_identical = 1`, `tables/t6_catalog_conditional_accuracy.tsv`), `Ensembl REST` achieves **100.00%** (6,832/6,832), `ensembldb v113` **93.65%** (6,398/6,832), and `UniProt API` **80.44%** (6,837/8,499).*
*\*TransVar emits only a single enclosing genomic span (`g.START_END`), not per-exon CDS intervals; on concordant whole proteins, only single-exon genes (4,034 / 69,457 = 5.81%) match at exon level. See the TransVar investigation below.*

### Key Findings

1. **Concordant baseline (`69,457` transcripts):** On normal RefSeq transcripts matching GRCh38, all three local RefSeq-GTF exon mappers achieve near-100% exact accuracy (`GenomicFeatures` `100.000%`, `fastCDS` and `geneplot` `99.999%`, differing only on `NM_001424184.1` whose stop codon is completed by a poly-A tail). By contrast, `TransVar (exon-level)` drops to `5.81%` (single-exon genes only). Among Ensembl-backed tools, accuracy is high when a matching ID exists (`Ensembl REST` **96.62%** among 740/1,000 with a `gene2ensembl` xref; `ensembldb v113` **99.41%** among 42,001 present in `EnsDb v113`), but end-to-end RefSeq accuracy drops to **71.50%** and **60.11%** because **25.1%** of RefSeq transcripts lack a `gene2ensembl` `ENSP` xref and AnnotationHub's newest `EnsDb` (`v113`) lags live Ensembl (`v116`), missing another **14.4%** of RefSeq transcripts.
2. **GTF-only ceiling on discordant transcripts (`76.71%`):** Local GTF-based projectors (`fastCDS map`, `geneplot`, `GenomicFeatures`) cannot exceed 76.71% on discordant transcripts because a primary-chromosome GTF alone cannot correct genome insertions (**B**), transcript insertions/patch-only exons (**C**), or off-chromosome CDS starts (**D**).
3. **`GenomicFeatures` ribosomal-slippage drop (`11.98%` on Category E):** `txdbmaker::makeTxDbFromGFF()` enforces at most 1 CDS per exon, so it drops all 3 *PEG10* isoforms (`-1` frameshift, 2 overlapping CDS in Exon 2) and deletes CDS 2b (87 bp) on all 7 *OAZ1–3* isoforms (`+1` frameshift, 2 CDS in Exon 2), succeeding only on *VEGFA* (stop-codon readthrough). See `figures/supp/FigS_genomicfeatures_frameshift_bug.{png,pdf}`.
4. **Ensembl / UniProt catalog-locked trade-off (`63.96%–69.60%` end-to-end; `80.44%–100.00%` on matched proteins):** Once GRCh38 patch contig names (`HG*_PATCH`) are normalized to RefSeq `NW_*`/`NT_*` accessions, all three tools achieve **100.00% on Category D** (since Ensembl annotates those genes directly on GRCh38 fix patches) and `Ensembl REST` achieves **100.00% (6,832/6,832)** whenever Ensembl contains the identical RefSeq protein (`seq_identical = 1`). However, because **100/176** discordant RefSeq transcripts (**66.8% of tiles**) have no identical protein sequence in Ensembl, end-to-end RefSeq accuracy drops to **69.60%** (`Ensembl REST`), **67.20%** (`ensembldb v113`), and **63.96%** (`UniProt API`) — highlighting the practical advantage of GTF-native tools (`fastCDS`) that require zero cross-referencing or catalog lock-in.
5. **Progressive recovery by `fastCDS`:** `76.71%` (`map`) → `86.61%` (`map + validate internal`, cutting incorrect tiles ~4× from `17.6%` to `4.6%` with no BAM) → `93.51%` (`map + validate BAM, no patches`) → **`100.00%`** (`map + validate BAM + patches`, 176/176 transcripts exact).

---

## TransVar Investigation: Does TransVar Extract Genomic Coordinates?

Verified directly in `transvar/region.py` (`annotate_region_protein_transcript1`) and empirically across all 20,566 resolvable tiles (`tables/t4_transvar_analysis.tsv`):

- **Yes, but only as a single enclosing genomic span (`chrom:g.START_END`), never per-exon CDS intervals.** When a query spans multiple exons, TransVar merges all intervening introns into one `[min_pos, max_pos]` span (e.g., `MYO5A` `NM_000259.3:p.1_50` is 150 bp of CDS across exons 1–3, yet TransVar outputs a single 100,249 bp span `NC_000015.10:g.52428558_52528806`). Even a single codon split across a splice junction spans the full intron.
- **Exon-level accuracy on multi-exon tiles (`n = 5,786`):** **0 / 5,786 (`0.00%`)** exact. Only single-exon tiles (`n = 14,780`) can match at exon level (`77.48%`, yielding `55.68%` overall and only `13/176` transcripts fully exact).
- **Span-only accuracy:** Even when scored leniently on the outer envelope, TransVar reaches `75.56%` (`103/176` transcripts) — failing on B, C, D, patches, and Category E (`38.54%`) because its internal `(cds_beg, cds_end)` model cannot represent ribosomal frameshifts.
- **Standard HGVS endpoint verification:** Supplying RefSeq endpoint amino acids (`p.<AA_s><start>_<AA_e><end>`) causes TransVar to reject **5,127 tiles** (vs. 1,269 in position-only `p.<start>_<end>` mode) whenever the RefSeq protein disagrees with the translated reference genome.

---

## Directory Layout

```text
reproduce_benchmark_accuracy/
├── README.md                                        # This document
├── environment.yml                                  # Conda environment (R 4.5.2, Python 3.10, geneplot, transvar)
├── scripts/
│   ├── 01_prepare_inputs.py                         # Extracts 176 discordant transcripts, 20,649 tiles, GTF, FASTA, truth
│   ├── 02_install_bioc.R                            # Installs Bioconductor 3.22 (ensembldb, GenomicFeatures, txdbmaker, AnnotationHub, EnsDb v86)
│   ├── 03_build_crossrefs.py                        # RefSeq -> Ensembl (gene2ensembl + Ensembl REST) & UniProt ID mapping
│   ├── 04_run_genomicfeatures.R                     # GenomicFeatures (GRangesList proteinToGenome) on RefSeq GTF
│   ├── 05_run_ensembldb.R                           # ensembldb::proteinToGenome (EnsDb v113 AH119325, shard-aware)
│   ├── 06_run_geneplot.py                           # geneplot (gffutils + _transcriptpos_to_genomepos) on RefSeq GTF
│   ├── 07_run_ensembl_rest.py                       # Live Ensembl REST /map/translation client (checkpointed, rate-limited)
│   ├── 08_run_uniprot_api.py                        # Live EBI UniProt Proteins API /coordinates client (exact isoform ENSP lookup)
│   ├── 09_run_transvar.py                           # TransVar panno on RefSeq GTF (position-only + HGVS modes)
│   ├── 10_evaluate_all.py                           # Unified evaluator matching reproduce_grch37_grch38_results scoring rules
│   ├── 11_make_figures.py                           # Generates figures/supp/FigS_accuracy_benchmark.{png,pdf} (workflow + 2-panel breakdown)
│   ├── 12_build_notebooks.py                        # Builds and executes the analysis notebooks
│   ├── 13_plot_genomicfeatures_bug.py               # Generates figures/supp/FigS_genomicfeatures_frameshift_bug.{png,pdf}
│   ├── slurm_genomicfeatures.sbatch                 # SLURM wrapper for GenomicFeatures (16 CPUs)
│   └── slurm_ensembldb.sbatch                       # SLURM job array wrapper for ensembldb (16 shards x 4 CPUs)
├── tables/
│   ├── t0_concordant_control_all_tools.tsv          # Concordant control accuracy (69,457 full + 1,000 sample)
│   ├── t1_resolvable_by_type_all_tools.tsv          # Main discordant accuracy table across all tools and A–E
│   ├── t2_error_breakdown_all_tools.tsv             # Correct / partial / incorrect / no_result counts & reasons
│   ├── t3_transcript_level_accuracy.tsv             # Transcripts (out of 176) with 100% resolvable tiles exact
│   ├── t4_transvar_analysis.tsv                     # TransVar single-exon vs multi-exon, exon vs span, pos vs HGVS
│   ├── t5_crossref_coverage.tsv                     # RefSeq -> Ensembl/UniProt xref & protein sequence identity
│   ├── t6_catalog_conditional_accuracy.tsv          # End-to-end vs seq_identical conditional accuracy for Ensembl/UniProt
│   └── per_tile_evaluation.tsv.gz                   # Per-tile outcomes for all 20,566 resolvable tiles
├── figures/
│   └── supp/
│       ├── FigS_accuracy_benchmark.{png,pdf}                # Workflow + Concordant (69,457) & Discordant tiles (20,566) breakdown
│       └── FigS_genomicfeatures_frameshift_bug.{png,pdf}    # Why GenomicFeatures fails on OAZ1–3 (+1) and PEG10 (-1) frameshifts
├── notebooks/
│   ├── 01_GRCh38_multi_tool_accuracy_benchmark.ipynb # Executed main analysis notebook (tables + inline figures)
│   └── 02_TransVar_and_crossref_diagnostics.ipynb    # Executed TransVar & cross-reference diagnostic notebook
├── results/                                         # Standardized 6-column raw outputs (*_raw.tsv) from each external tool
├── work/                                            # Derived RefSeq subset GTF/GFF3/FASTA, crossrefs, API caches
└── data/                                            # Downloaded external databases (gene2ensembl.gz, AnnotationHub cache)
```

---

## Reproduction Instructions

### 1. Create the conda environment and install Bioconductor 3.22

```bash
mamba env create -y -f environment.yml
conda activate fastcds_bench
Rscript scripts/02_install_bioc.R
```

Installed software versions used in this benchmark:
- `fastCDS` `2.5.0` (from `../reproduce_grch37_grch38_results/grch38/results/tiles/`)
- `R` `4.5.2`, Bioconductor `3.22` (`GenomicFeatures 1.62.0`, `txdbmaker 1.62.0`, `ensembldb 2.34.0`, `rtracklayer 1.70.1`, `AnnotationHub 4.0.0`, `EnsDb` Ensembl 113 `AH119325`)
- `Python` `3.10.22`, `geneplot` (PyPI, `gffutils` + `biopython 1.88`), `transvar 2.5.10.20211024`
- Live APIs: Ensembl REST (`rest.ensembl.org`, release 116) and EBI UniProt Proteins API (`www.ebi.ac.uk/proteins/api/coordinates`)

### 2. Prepare GRCh38 discordant inputs and cross-references

```bash
python scripts/01_prepare_inputs.py
python scripts/03_build_crossrefs.py
```

### 3. Run all external tools

```bash
# Local Python tools
python scripts/06_run_geneplot.py
python scripts/09_run_transvar.py

# Web API tools
python scripts/08_run_uniprot_api.py
python scripts/07_run_ensembl_rest.py --qps 12 --workers 12

# Bioconductor tools (either SLURM or local Rscript)
sbatch scripts/slurm_genomicfeatures.sbatch
sbatch scripts/slurm_ensembldb.sbatch
# Once the 16 ensembldb shards finish:
cat work/ensembldb_shards/shard_{1..16}.tsv > results/ensembldb_raw.tsv
```

### 4. Evaluate, generate figures, and execute notebooks

```bash
python scripts/10_evaluate_all.py
python scripts/11_make_figures.py
python scripts/13_plot_genomicfeatures_bug.py
python scripts/12_build_notebooks.py
```

---

## Exact Commands / Invocations for Each Software

Below is the exact underlying command, R/Python call, or API request used for every tool in this benchmark:

### 1. `fastCDS` (all 4 modes)
```bash
# Build binary CDS index from NCBI RefSeq GRCh38.p14 GTF
fastCDS index \
  --gtf GCF_000001405.40_GRCh38.p14_genomic.gtf \
  --out grch38_v5.idx

# Mode 1 — fastCDS map (GTF-only projection)
fastCDS map \
  --index grch38_v5.idx \
  --bed queries_discordant_w20_s10.tsv \
  --out-dir out_map \
  --output coding \
  --threads 16 \
  --batch-size 50000

# Mode 2 — fastCDS map + validate (internal aligner, no BAM, no patches)
python validate_and_correct.py \
  --results out_map \
  --genome GCF_000001405.40_GRCh38.p14_genomic.fna \
  --transcripts GCF_000001405.40_GRCh38.p14_rna.fna \
  --proteins GCF_000001405.40_GRCh38.p14_protein.faa \
  --index grch38_v5.idx \
  --out-dir out_internal \
  --no-placements

# Mode 3 — fastCDS map + validate (BAM, no patches)
python validate_and_correct.py \
  --results out_map \
  --genome GCF_000001405.40_GRCh38.p14_genomic.fna \
  --transcripts GCF_000001405.40_GRCh38.p14_rna.fna \
  --proteins GCF_000001405.40_GRCh38.p14_protein.faa \
  --index grch38_v5.idx \
  --alignments GCF_000001405.40_GRCh38.p14_knownrefseq_alns.bam \
  --out-dir out_bam \
  --no-placements

# Mode 4 — fastCDS map + validate (BAM + patches / alternative placements)
python validate_and_correct.py \
  --results out_map \
  --genome GCF_000001405.40_GRCh38.p14_genomic.fna \
  --transcripts GCF_000001405.40_GRCh38.p14_rna.fna \
  --proteins GCF_000001405.40_GRCh38.p14_protein.faa \
  --index grch38_v5.idx \
  --alignments GCF_000001405.40_GRCh38.p14_knownrefseq_alns.bam \
  --out-dir out_bamplacements
```

### 2. `GenomicFeatures (GRanges)` (R / Bioconductor 3.22)
```r
# Wrapper: Rscript scripts/04_run_genomicfeatures.R work/discordant_refseq.gtf work/discordant_tiles_tx.tsv results/genomicfeatures_raw.tsv
library(txdbmaker); library(GenomicFeatures); library(ensembldb); library(IRanges)
txdb <- makeTxDbFromGFF("work/discordant_refseq.gtf", format = "gtf")
cgl  <- cdsBy(txdb, by = "tx", use.names = TRUE)
ir   <- IRanges(start = aa_start, end = aa_end, names = transcript_id)
res  <- getMethod("proteinToGenome", "GRangesList")(ir, cgl)
```

### 3. `ensembldb` (R / Bioconductor 3.22, EnsDb Ensembl 113 `AH119325`)
```r
# Wrapper: Rscript scripts/05_run_ensembldb.R AH119325 work/discordant_tiles_ensp.tsv results/ensembldb_raw.tsv
library(AnnotationHub); library(ensembldb); library(IRanges)
edb <- AnnotationHub()[["AH119325"]]   # Ensembl 113 GRCh38 EnsDb
ir  <- IRanges(start = aa_start, end = aa_end, names = ensp_id)
res <- proteinToGenome(ir, edb, idType = "protein_id")
```

### 4. `geneplot` (Python)
```python
# Wrapper: python scripts/06_run_geneplot.py
# Input: work/discordant_refseq.gtf converted to GFF3 + 13-col InterProScan .ipr table of tiles
import geneplot as gp
genome = gp.genome("work/geneplot_discordant.gff3", iprfile="work/geneplot_tiles.ipr", vcffiles="./")
g = genome.gene(mRNAid="transcript:" + transcript_id, proteinid=transcript_id)
g._proteindoms("work/geneplot_tiles.ipr", transcript_id)
g._transcriptpos_to_genomepos()
```

### 5. `TransVar` (`transvar 2.5.10.20211024`)
```bash
# Wrapper: python scripts/09_run_transvar.py
# 1) Index RefSeq GTF (with transcript_biotype "mRNA" -> "protein_coding")
transvar index --ensembl work/discordant_refseq_tv.gtf
transvar config -k reference -v GCF_000001405.40_GRCh38.p14_genomic.fna --refversion hg38

# 2) Annotate protein ranges (columns: 1=gene_symbol, 2=transcript_id, 3=p.<start>_<end> or p.<AA_s><start>_<AA_e><end>)
transvar panno \
  -l queries_transvar.tsv \
  -g 1 -t 2 -m 3 \
  --refversion hg38 \
  --ensembl work/discordant_refseq_tv.gtf.transvardb \
  --noheader
```

### 6. `Ensembl REST API` (release 116)
```bash
# Wrapper: python scripts/07_run_ensembl_rest.py --qps 12 --workers 12
curl -H "Accept: application/json" \
  "https://rest.ensembl.org/map/translation/${ENSP_ID}/${AA_START}..${AA_END}?content-type=application/json"
```

### 7. `UniProt Proteins API` (`/coordinates`)
```bash
# Wrapper: python scripts/08_run_uniprot_api.py
# Exact isoform lookup by cross-referenced Ensembl ENSP (fallback: /coordinates/${UNIPROT_ACC})
curl -H "Accept: application/json" \
  "https://www.ebi.ac.uk/proteins/api/coordinates?size=1&ensembl=${ENSP_ID}"
```
