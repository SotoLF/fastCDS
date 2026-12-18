# Human protein domains across isoforms

This folder reproduces the human protein-domain isoform results (**Main Figs 1C–1F** and **Supplementary length-controlled figure**) using Ensembl GRCh38 (release 115), ClinVar (GRCh38), and `fastCDS`.

Only **complete protein-coding isoforms** (full annotated coding sequences, excluding partial transcript models) are included so missing annotation ends are not mistaken for alternative splicing.

## What is in this folder

| Folder / file | Contents |
|---|---|
| `scripts/` | Pipeline scripts (`00`–`07`) to pull Pfam domains, classify catalytic families, build the complete-CDS isoform universe, map & validate coordinates with `fastCDS`, and generate all Main (`1C`–`1F`) and Supplementary figures. |
| `notebooks/` | Two self-contained, executed Jupyter notebooks reproducing all analyses and figures: `01_domain_fates_and_exon_architecture.ipynb` (Main 1C–1E + Supp) and `02_clinvar_pfam_clans.ipynb` (Main 1F). |
| `figures/main/` | Main manuscript figures (`Fig1C_domain_fate_scheme`, `Fig1C_intact_skipped_trimmed`, `Fig1D_two_modes_scatter`, `Fig1E_internal_vs_terminal`, `Fig1F_clinvar_clans`) in 300 dpi PNG and Illustrator-editable TrueType PDF (`pdf.fonttype = 42`). |
| `figures/supp/` | Supplementary Figure S4 (`FigS4_length_controlled_exons`) in 300 dpi PNG and Illustrator-editable TrueType PDF. |
| `tables/` | Core isoform/domain tables (`genes.tsv`, `isoforms.tsv`, `domain_isoform_master.tsv`, `domain_genomic_intervals.tsv`) and summary tables (`summary_stats.tsv`, `fig1f_clinvar_clans.tsv`). |
| `pfam_catalytic.tsv` | List of catalytic (enzyme) Pfam families (used for Fig 1F Panel A). |

## Main results

Domain fates across alternative isoforms are classified with **zero arbitrary thresholds** using exact coding-nucleotide counts (`domain_bp`, `covered_bp`, `inframe_bp`) from `fastCDS`:
- **Intact:** `inframe_bp == domain_bp` (100% of domain coding bases retained in-frame)
- **Trimmed:** `0 < covered_bp == inframe_bp < domain_bp` (strictly in-frame partial retention)
- **Skipped:** `covered_bp == 0` (0% coding-base overlap)
- **Frameshifted:** `covered_bp > inframe_bp` (≥1 retained coding base translated out-of-frame)

### Main figures (`figures/main/`)
- **Fig 1C (`Fig1C_domain_fate_scheme`, `Fig1C_intact_skipped_trimmed`):** Across 430,239 domain–isoform comparisons (42,195 Pfam-A domains across 15,771 genes within the 16,505 multi-isoform complete-CDS gene universe), **78.7%** (338,788) are intact, **14.4%** (62,157) are partially trimmed in-frame (median **81.0%** retained, IQR **59.6%–93.1%**), **5.9%** (25,561) are completely skipped, and **0.9%** (3,733) are frameshifted.
- **Fig 1D (`Fig1D_two_modes_scatter`):** Single-exon domains are predominantly skipped whole (**91.0%** of altered pairs), whereas multi-exon domains are predominantly trimmed already from 2 exons (**40.6%** skipped vs. **55.1%** trimmed), dropping to **6.1%** at 10+ exons (Spearman *r* = −0.81, *p* = 2.0 × 10⁻³⁶ across 151 Pfam families / 19,900 variable domains).
- **Fig 1E (`Fig1E_internal_vs_terminal`):** Internal exons carrying a cleanly skipped single-exon domain preserve the reading frame (`length % 3 == 0`) **70.3%** of the time (vs. **41.8%** genome-wide background, OR = 3.30, *p* = 2.7 × 10⁻¹³⁴), whereas terminal exons do not (**33.7%** vs. **46.3%**, OR = 0.59, *p* = 3.8 × 10⁻¹⁴).
- **Fig 1F (`Fig1F_clinvar_clans`):**
  - *Panel A (Inside vs. outside Pfam):* ClinVar pathogenic missense variants concentrate inside Pfam domains compared with non-Pfam coding regions of the same genes (median **45%** vs. **15%** across 823 Pfam families; **78%** above diagonal, paired Wilcoxon *p* = 4.8 × 10⁻⁸³), with catalytic families showing the highest pathogenicity.
  - *Panel B (Within-gene clan comparison):* Using gene-matched Cochran–Mantel–Haenszel (CMH) precision weighting across 98 Pfam clans (≥5 paired multi-domain genes, effective weight ≥30), **46 clans** deviate significantly from co-occurring Pfam domains in the same genes (BH FDR < 0.05): **29 enriched** (predominantly multi-exon catalytic, channel, and DNA/actin-binding cores) vs. **17 depleted** (predominantly modular repeats, scaffolds, and accessory interaction domains). Within-gene pathogenicity enrichment correlates positively with mean exons per domain (*r* = +0.35, *p* = 4.1 × 10⁻⁴) and negatively with whole-domain skipping among altered isoforms (*r* = −0.27, *p* = 8.2 × 10⁻³).

### Supplementary figure (`figures/supp/`)
- **Supplementary Fig S4 — Length-controlled exon architecture (`FigS4_length_controlled_exons`):** Controlling for domain amino-acid length confirms that exon count—not domain size—drives whole-domain skipping vs. trimming (partial Spearman *ρ* = −0.36 for exons given length vs. *ρ* = −0.05 for length given exons; among 60–120 aa domains, skipping drops from **86.2%** in 1 exon to **40.9%** in 2 exons and **15.0%** in 5+ exons).

## How to run

Download the large public reference files into `data/` (excluded from git):

```bash
mkdir -p data && cd data
curl -LO https://ftp.ensembl.org/pub/release-115/gtf/homo_sapiens/Homo_sapiens.GRCh38.115.gtf.gz
curl -LO https://ftp.ensembl.org/pub/release-115/fasta/homo_sapiens/pep/Homo_sapiens.GRCh38.pep.all.fa.gz
curl -LO https://ftp.ebi.ac.uk/pub/databases/Pfam/releases/Pfam38.1/Pfam-A.clans.tsv.gz && gunzip Pfam-A.clans.tsv.gz
curl -L -o clinvar_GRCh38.vcf.gz https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz
# Also supply an uncompressed GRCh38 genome FASTA (e.g. Ensembl Homo_sapiens.GRCh38.dna.primary_assembly.fa)
cd ..
```

Then run:

```bash
# 1. Build the fastCDS index
fastCDS index --gtf data/Homo_sapiens.GRCh38.115.gtf.gz --out data/ensembl_v115_human.idx

# 2. Pull Pfam domains (Ensembl 115 archive)
python scripts/00_pull_biomart_pfam.py \
  --out-meta data/pfam_human_v115_meta.tsv --out-bed data/pfam_human_v115.bed

# 3. Build the complete-CDS isoform tables
python scripts/02_build_isoform_universe.py \
  --gtf data/Homo_sapiens.GRCh38.115.gtf.gz \
  --out-isoforms tables/isoforms.tsv --out-genes tables/genes.tsv

# 4. Map domains, validate against genome + reference peptides, and score pairs
python scripts/03_domain_isoform_master.py \
  --isoforms tables/isoforms.tsv --genes tables/genes.tsv \
  --pfam-meta data/pfam_human_v115_meta.tsv --clans data/Pfam-A.clans.tsv \
  --index data/ensembl_v115_human.idx \
  --genome "$GENOME_FA" --proteins "$ENSEMBL_PEP_FA_GZ" \
  --out-val-dir data/validation \
  --out-master tables/domain_isoform_master.tsv \
  --out-intervals tables/domain_genomic_intervals.tsv

# 5. Generate all Main (1C–1F) and Supplementary figures via scripts...
python scripts/04_make_figures.py \
  --master tables/domain_isoform_master.tsv \
  --intervals tables/domain_genomic_intervals.tsv \
  --gtf data/Homo_sapiens.GRCh38.115.gtf.gz \
  --out-fig-dir figures \
  --out-stats tables/summary_stats.tsv \
  --label "Complete CDS only" \
  --complete-cds-only
python scripts/05_make_fate_scheme.py
python scripts/06_make_fig1e_internal_vs_terminal.py
python scripts/07_make_fig1f_clinvar_clans.py

# ...or reproduce everything interactively via the two notebooks:
jupyter nbconvert --to notebook --execute --inplace notebooks/*.ipynb
```
