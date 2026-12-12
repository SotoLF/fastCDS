#!/usr/bin/env python3
"""Build and execute the two analysis notebooks in reproduce_benchmark_accuracy/notebooks/."""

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


def make_nb(cells: list[dict]) -> dict:
    return {
        "cells": cells,
        "metadata": {
            "kernelspec": {
                "display_name": "Python 3 (fastcds_bench)",
                "language": "python",
                "name": "python3",
            },
            "language_info": {
                "name": "python",
                "version": "3.10",
            },
        },
        "nbformat": 4,
        "nbformat_minor": 5,
    }


def build_nb1() -> Path:
    cells = [
        md_cell("""
# GRCh38 Discordant RefSeq Transcripts: Multi-Tool Coordinate Accuracy Benchmark

This notebook evaluates **10 protein-to-genome coordinate mapping approaches** across all **176 GRCh38 discordant human RefSeq coding transcripts** (**20,649** sliding-window tiles of 20 aa with step 10 aa; **20,566 resolvable tiles** and **83 unresolvable tiles** excluded because even NCBI cannot place them on any primary chromosome or patch in GRCh38.p14).

### Methods compared
1. **fastCDS (4 modes):**
   - `fastCDS Map` (GTF-only projection)
   - `fastCDS Internal` (built-in transcript-to-genome alignment, no BAM, primary chromosome)
   - `fastCDS BAM` (NCBI alignment BAM, primary chromosome only)
   - `fastCDS BAM + patches` (NCBI alignment BAM including genome patches / alternate loci)
2. **Local GTF-based tools (indexed directly on the exact GRCh38.p14 RefSeq GTF):**
   - `GenomicFeatures (GRanges)` (`txdbmaker::makeTxDbFromGFF` + `cdsBy` + `proteinToGenome,GRangesList`)
   - `geneplot` (`gffutils` GFF3 database + `_transcriptpos_to_genomepos`)
3. **Ensembl / UniProt database & web API tools (mapped via official RefSeq → Ensembl / UniProt cross-references):**
   - `ensembldb` (`EnsDb` Ensembl 113 via Bioconductor `AnnotationHub` `AH119325`)
   - `Ensembl REST` (`/map/translation` live API, Ensembl release 116)
   - `UniProt API` (EBI Proteins API `/coordinates` with exact isoform `ENSP` lookup)
4. **Variant / region annotator:**
   - `TransVar` (`transvar panno` indexed on the exact GRCh38.p14 RefSeq GTF + genome FASTA, evaluated at both **exon level** and **span-only** level, in position-only and standard HGVS modes)
"""),
        code_cell("""
from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from IPython.display import Image, display

ROOT = Path("..").resolve()
TABLES = ROOT / "tables"
FIGURES_SUPP = ROOT / "figures" / "supp"
WORK = ROOT / "work"

pd.set_option("display.max_columns", 30)
pd.set_option("display.width", 140)

tx_df = pd.read_csv(WORK / "discordant_transcripts.tsv", sep="\\t")
t1 = pd.read_csv(TABLES / "t1_resolvable_by_type_all_tools.tsv", sep="\\t")
t2 = pd.read_csv(TABLES / "t2_error_breakdown_all_tools.tsv", sep="\\t")
t3 = pd.read_csv(TABLES / "t3_transcript_level_accuracy.tsv", sep="\\t")

print(f"Discordant transcripts: {len(tx_df)}")
print(tx_df.groupby("type")[["transcript_id", "n_tiles", "n_resolvable", "n_unresolvable"]].agg({
    "transcript_id": "count",
    "n_tiles": "sum",
    "n_resolvable": "sum",
    "n_unresolvable": "sum",
}).rename(columns={"transcript_id": "n_transcripts"}))
"""),
        md_cell("""
## 1. Headline Accuracy Table (Resolvable Tiles by Category & Transcript Completeness)

Categories of GRCh38 RefSeq transcripts (Concordant baseline + five discordant categories A–E):
- **Concordant** (*n* = 69,457 tx): exact match to the primary chromosome (1 whole-protein query each).
- **A** (*n* = 88 tx; 5,722 tiles): single-nucleotide substitutions only.
- **B** (*n* = 18 tx; 1,361 tiles): extra bases in the genome (absent from transcript).
- **C** (*n* = 56 tx; 13,033 resolvable tiles, 83 excluded): extra bases in the transcript (absent from primary chromosome; includes patch-only exons).
- **D** (*n* = 3 tx; 66 tiles): coding sequence starts outside the primary chromosome.
- **E** (*n* = 11 tx; 384 tiles): translation exceptions (programmed ribosomal frameshifts in *OAZ1–3* and *PEG10*, plus stop-codon readthrough in *VEGFA*).
"""),
        code_cell("""
TOOL_ORDER = [
    ("fastcds_bamplacements", "fastCDS map + validate (BAM + patches)†"),
    ("fastcds_bam",           "fastCDS map + validate (BAM, no patches)†"),
    ("fastcds_internal",      "fastCDS map + validate (internal)"),
    ("fastcds_map",           "fastCDS map"),
    ("geneplot",              "geneplot (RefSeq GTF)"),
    ("genomicfeatures",       "GenomicFeatures (RefSeq GTF)"),
    ("ensembl_rest",          "Ensembl REST API (rel. 116)‡"),
    ("ensembldb",             "ensembldb (EnsDb v113)‡"),
    ("uniprot_api",           "UniProt Proteins API‡"),
    ("transvar_exon",         "TransVar (exon-level)"),
    ("transvar_span",         "TransVar (span-only)*"),
    ("transvar_hgvs_span",    "TransVar HGVS (span-only)*"),
]

conc_p = TABLES / "t0_concordant_control_all_tools.tsv"
conc_map = {}
if conc_p.exists():
    cdf = pd.read_csv(conc_p, sep="\\t")
    for _, cr in cdf.iterrows():
        if pd.notna(cr["pct_full"]):
            conc_map[cr["tool"]] = f"{cr['pct_full']:.3f}%"
        elif pd.notna(cr["pct_sample1k"]):
            conc_map[cr["tool"]] = f"{cr['pct_sample1k']:.2f}% (1k)"

t1_idx = t1.set_index("row")
summary_rows = []
for key, label in TOOL_ORDER:
    row_d = {"Tool": label}
    if conc_map:
        row_d["Concordant (69,457)"] = conc_map.get(key, "—")
    row_d.update({
        "A (5,722)":  f"{t1_idx.loc['A', f'{key}_pct']:.2f}%",
        "B (1,361)":  f"{t1_idx.loc['B', f'{key}_pct']:.2f}%",
        "C (13,033)": f"{t1_idx.loc['C', f'{key}_pct']:.2f}%",
        "D (66)":     f"{t1_idx.loc['D', f'{key}_pct']:.2f}%",
        "E (384)":    f"{t1_idx.loc['E', f'{key}_pct']:.2f}%",
        "All discordant (20,566)": f"{int(t1_idx.loc['all', f'{key}_correct']):,} ({t1_idx.loc['all', f'{key}_pct']:.2f}%)",
        "Discordant tx (176)": f"{int(t1_idx.loc['transcripts_all_exact', f'{key}_correct'])}/176 ({t1_idx.loc['transcripts_all_exact', f'{key}_pct']:.2f}%)",
    })
    summary_rows.append(row_d)
summary_df = pd.DataFrame(summary_rows)
display(summary_df)
"""),
        md_cell("## 2. Workflow & Outcome Breakdown: Concordant (69,457) & Discordant Tiles (20,566) (Supplementary Figure)"),
        code_cell("""
display(Image(filename=str(FIGURES_SUPP / "FigS_accuracy_benchmark.png"), width=980))

# Print exact error breakdown table across all 20,566 resolvable tiles
err_all = t2[t2["type"] == "all"][[
    "tool_label", "correct", "correct_pct", "partial", "incorrect", "incorrect_pct", "no_result", "no_result_pct"
]].copy()
display(err_all.reset_index(drop=True))
"""),
        md_cell("""
## 3. Why `GenomicFeatures (GRanges)` Drops to 12.0% on Category E (Translation Exceptions)

Unlike `fastCDS` and `geneplot`, Bioconductor's `txdbmaker::makeTxDbFromGFF()` fails on **all 10 programmed ribosomal frameshift transcripts** (*PEG10* and *OAZ1–3*), succeeding only on *VEGFA* (stop-codon readthrough):
- **PEG10 (-1 frameshift, 3 isoforms):** the two CDS intervals overlap by 1 nt, causing `makeTxDbFromGFF` to **drop all 3 transcripts** from `cdsBy()` (`not_in_txdb`).
- **OAZ1–3 (+1 frameshift, 7 isoforms):** the 1-nt frameshift gap within a single exon causes `TxDb` CDS assembly to lose/shift downstream coding coordinates, so only the pre-frameshift N-terminal tiles match while all downstream tiles are incorrect or out of range.
"""),
        code_cell("""
display(Image(filename=str(FIGURES_SUPP / "FigS_genomicfeatures_frameshift_bug.png"), width=940))
pt = pd.read_csv(TABLES / "per_tile_evaluation.tsv.gz", sep="\\t")
d_tiles = pt[pt["type"] == "E"].merge(
    tx_df[["transcript_id", "gene_symbol", "gtf_flags"]], on="transcript_id", how="left"
)
d_summary = (
    d_tiles.groupby(["transcript_id", "gene_symbol", "gtf_flags"])
    .agg(
        tiles=("query_id", "count"),
        fastCDS_Map=("fastcds_map", lambda s: (s == "correct").sum()),
        geneplot=("geneplot", lambda s: (s == "correct").sum()),
        GenomicFeatures=("genomicfeatures", lambda s: (s == "correct").sum()),
        Ensembl_REST=("ensembl_rest", lambda s: (s == "correct").sum()),
        ensembldb=("ensembldb", lambda s: (s == "correct").sum()),
        UniProt_API=("uniprot_api", lambda s: (s == "correct").sum()),
        TransVar_span=("transvar_span", lambda s: (s == "correct").sum()),
    )
    .reset_index()
)
display(d_summary)
"""),
    ]
    out = NB_DIR / "01_GRCh38_multi_tool_accuracy_benchmark.ipynb"
    NB_DIR.mkdir(parents=True, exist_ok=True)
    with open(out, "w") as f:
        json.dump(make_nb(cells), f, indent=1)
    return out


def build_nb2() -> Path:
    cells = [
        md_cell("""
# Diagnostic Deep-Dive: TransVar Coordinate Extraction & RefSeq Cross-Reference Concordance

This companion notebook investigates two key methodological questions from the GRCh38 discordant-transcript benchmark:
1. **Can TransVar (`transvar panno`) extract genomic coordinates for protein regions, and what are its limitations?**
2. **How do Ensembl- and UniProt-backed tools (`Ensembl REST`, `ensembldb`, `UniProt API`) perform end-to-end on RefSeq transcripts vs. conditionally when the exact protein exists in their catalog?**
"""),
        code_cell("""
from pathlib import Path
import pandas as pd
from IPython.display import display

ROOT = Path("..").resolve()
TABLES = ROOT / "tables"
WORK = ROOT / "work"

t0 = pd.read_csv(TABLES / "t0_concordant_control_all_tools.tsv", sep="\\t")
t4 = pd.read_csv(TABLES / "t4_transvar_analysis.tsv", sep="\\t")
t5 = pd.read_csv(TABLES / "t5_crossref_coverage.tsv", sep="\\t")
t6 = pd.read_csv(TABLES / "t6_catalog_conditional_accuracy.tsv", sep="\\t")
xr = pd.read_csv(WORK / "crossrefs.tsv", sep="\\t")

print("=== TransVar: Single-Exon vs Multi-Exon & Exon vs Span ===")
display(t4)
"""),
        md_cell("""
## 1. What TransVar Actually Does (Verified in `transvar/region.py`)

In `transvar/region.py` (`annotate_region_protein_transcript1`), `transvar panno` converts a protein interval `p.<start>_<end>` (or HGVS `p.<AA_s><start>_<AA_e><end>`) into cDNA nucleotide endpoints `tnuc_beg = beg*3 - 2`, `tnuc_end = end*3`, and calls:

```python
r.gnuc_beg, r.gnuc_end = t.tnuc_range2gnuc_range(tnuc_beg, tnuc_end)
r.gnuc_range = '%d_%d' % (r.gnuc_beg, r.gnuc_end)
```

**Three critical consequences observed empirically on our 20,566 resolvable tiles:**
1. **No exon-level coordinates (`0 / 5,786 = 0.00%` exact on multi-exon tiles):** TransVar emits only a single enclosing genomic span (`chr:g.START_END`), merging all intervening introns into the interval (for example, `MYO5A` `NM_000259.3:p.1_50` spans 150 bp of CDS across exons 1–3, yet TransVar outputs a single 100,249 bp span `NC_000015.10:g.52428558_52528806`). Even for a single codon split across a splice junction, `tnuc_range2gnuc_range` spans the entire intron.
2. **Span-only ceiling & ribosomal slippage failure (`38.54%` on Category E):** Even when scored leniently on the outer envelope (`min_start..max_end`), TransVar peaks at **75.56%** overall (`103/176` transcripts) — failing on B, C, D, patches, and programmed ribosomal frameshifts (Category E) because its transcript record stores only a single `(cds_beg, cds_end)` pair.
3. **HGVS endpoint rejection (`5,127` tiles unmapped vs `1,269` position-only):** When queried with standard HGVS protein notation (`p.<AA><start>_<AA><end>`) using RefSeq amino acids, TransVar translates the reference genome and rejects queries whenever the RefSeq endpoint amino acid differs from the genomic translation (a defining property of discordant RefSeq transcripts).
"""),
        md_cell("""
## 2. RefSeq → Ensembl & UniProt Cross-Reference Coverage, Release Lag, and Matched-Protein Accuracy

To be completely fair to catalog-locked tools (`Ensembl REST`, `ensembldb`, `UniProt API`) while accurately capturing real-world RefSeq workflow costs, we normalize GRCh38 patch contig names (`HG*_PATCH` ↔ `NW_*`/`NT_*`) and report **both** metrics:
1. **End-to-end RefSeq accuracy:** `Ensembl REST` **69.60%**, `ensembldb (v113)` **67.20%**, `UniProt API` **63.96%** on the 20,566 discordant tiles (all three reach **100.00% on Category D** because Ensembl annotates those genes directly on GRCh38 fix patches). On the 69,457 concordant RefSeq transcripts, `Ensembl REST` reaches **71.50%** (1k sample; 26% lack `gene2ensembl` xrefs) and `ensembldb (v113)` reaches **60.11%** (25.1% lack xrefs + 14.4% missing from AnnotationHub's newest `EnsDb v113` relative to live Ensembl 116).
2. **Conditional on catalog match:** When the identical protein exists in the tool's catalog (`seq_identical == 1`), `Ensembl REST` reaches **100.00%** (6,832/6,832 discordant tiles across A–E) and **96.62%** on xref-matched concordant transcripts; `ensembldb (v113)` reaches **93.65%** on discordant `seq_identical` tiles and **99.41%** on concordant transcripts present in `EnsDb v113`; `UniProt API` reaches **80.44%** on discordant `seq_identical` tiles.

Thus, the end-to-end accuracy gap for Ensembl/UniProt tools is driven by **cross-reference loss (`gene2ensembl`), Bioconductor `EnsDb` release lag, and RefSeq↔Ensembl isoform divergence** — practical bottlenecks that GTF-native tools like `fastCDS` avoid completely.
"""),
        code_cell("""
print("=== Concordant control: end-to-end vs xref-matched vs in-catalog ===")
display(t0[["tool_label", "pct_full", "pct_sample1k", "pct_of_xref", "pct_of_in_catalog"]])
print("\\n=== Discordant tiles: end-to-end vs seq_identical == 1 vs seq_identical == 0 ===")
display(t6[t6["type"] == "all"][["tool_label", "all_pct", "seq_id_n", "seq_id_pct", "seq_diff_n", "seq_diff_pct"]])
display(t5)

# Show representative discordant transcripts where RefSeq and Ensembl protein lengths/sequences diverge
divergent = xr[(xr["ensp_base"].notna()) & (xr["ens_seq_identical"] == 0)][[
    "transcript_id", "protein_id", "gene_symbol", "type", "refseq_len", "ensp_base", "ens_len", "uniprot_acc", "uniprot_len"
]].head(15)
print(f"Total discordant transcripts with Ensembl xref but non-identical protein sequence: "
      f"{len(xr[(xr['ensp_base'].notna()) & (xr['ens_seq_identical'] == 0)])} / {len(xr)}")
display(divergent)
"""),
    ]
    out = NB_DIR / "02_TransVar_and_crossref_diagnostics.ipynb"
    NB_DIR.mkdir(parents=True, exist_ok=True)
    with open(out, "w") as f:
        json.dump(make_nb(cells), f, indent=1)
    return out


def execute_nb(nb_path: Path) -> None:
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


def main() -> None:
    nb1 = build_nb1()
    nb2 = build_nb2()
    execute_nb(nb1)
    execute_nb(nb2)


if __name__ == "__main__":
    main()
