#!/usr/bin/env python3
"""Prepare inputs for the GRCh38 concordant transcripts control benchmark
(69,457 whole-protein RefSeq queries with exact NCBI ground truth, plus a fixed
1,000-transcript random sample for live Web APIs).

Outputs in work/concordant/:
  concordant_truth.tsv.gz          # All 69,457 concordant queries + expected_blocks + ENSP xref
  concordant_queries_tx.tsv        # 4-col (tx, aa_start, aa_end, query_id) for GenomicFeatures
  concordant_queries_ensp.tsv      # With ensp_base for ensembldb
  concordant_sample_1000.tsv       # Fixed seed=42 random sample of 1,000 concordant transcripts
  concordant_refseq.gtf            # Clean RefSeq GTF restricted to the exact (contig, tx_id) of all 69,457
  concordant_gene_symbols.tsv      # transcript_id -> gene_symbol (for TransVar)
"""

from __future__ import annotations

import csv
import gzip
import random
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
REPO = ROOT.parent
DATA = ROOT / "data"
OUT = ROOT / "work" / "concordant"

EXPECTED = REPO / "reproduce_grch37_grch38_results" / "grch38" / "truth" / "expected_w20_s10.tsv.gz"
FULL_GTF = REPO / "reproduce_grch37_grch38_results" / "data" / "grch38" / "GCF_000001405.40_GRCh38.p14_genomic.gtf"
GENE2ENS = DATA / "gene2ensembl.gz"

_TX_RE = re.compile(r'transcript_id "([^"]+)"')
_GENE_RE = re.compile(r'gene_id "([^"]+)"')


def load_gene2ensembl_human() -> tuple[dict[str, str], dict[str, str]]:
    """Map RefSeq NM (with & without version) and NP -> ENSP (base, no version)."""
    nm_to_ensp: dict[str, str] = {}
    np_to_ensp: dict[str, str] = {}
    with gzip.open(GENE2ENS, "rt") as f:
        hdr = f.readline()
        for line in f:
            if not line.startswith("9606\t"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 7:
                continue
            rna_acc, prot_acc, ensp = parts[3], parts[5], parts[6]
            if ensp == "-" or not ensp.startswith("ENSP"):
                continue
            ensp_base = ensp.split(".", 1)[0]
            if rna_acc != "-":
                nm_to_ensp.setdefault(rna_acc, ensp_base)
                nm_to_ensp.setdefault(rna_acc.split(".", 1)[0], ensp_base)
            if prot_acc != "-":
                np_to_ensp.setdefault(prot_acc, ensp_base)
                np_to_ensp.setdefault(prot_acc.split(".", 1)[0], ensp_base)
    return nm_to_ensp, np_to_ensp


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    print("Loading NCBI gene2ensembl (human 9606)...")
    nm_to_ensp, np_to_ensp = load_gene2ensembl_human()
    print(f"  Loaded {len(nm_to_ensp):,} NM keys, {len(np_to_ensp):,} NP keys")

    rows = []
    target_pairs: set[tuple[str, str]] = set()
    with gzip.open(EXPECTED, "rt") as f:
        rdr = csv.DictReader(f, delimiter="\t")
        for r in rdr:
            if r["category"] != "concordant_whole":
                continue
            tx = r["transcript_id"]
            prot = r["protein_id"]
            ensp = (
                np_to_ensp.get(prot)
                or np_to_ensp.get(prot.split(".", 1)[0])
                or nm_to_ensp.get(tx)
                or nm_to_ensp.get(tx.split(".", 1)[0])
                or ""
            )
            r["ensp_base"] = ensp
            rows.append(r)
            target_pairs.add((r["contig"], tx))

    n_total = len(rows)
    n_ensp = sum(1 for r in rows if r["ensp_base"])
    print(f"Loaded {n_total:,} concordant GRCh38 transcripts ({n_ensp:,} = {100*n_ensp/n_total:.1f}% with Ensembl ENSP xref)")

    # Write truth + query files
    with gzip.open(OUT / "concordant_truth.tsv.gz", "wt") as f:
        cols = ["query_id", "transcript_id", "protein_id", "contig", "strand", "aa_start", "aa_end", "ensp_base", "expected_blocks"]
        f.write("\t".join(cols) + "\n")
        for r in rows:
            f.write("\t".join(r[c] for c in cols) + "\n")

    with open(OUT / "concordant_queries_tx.tsv", "w") as f:
        for r in rows:
            f.write(f"{r['transcript_id']}\t{r['aa_start']}\t{r['aa_end']}\t{r['query_id']}\n")

    with open(OUT / "concordant_queries_ensp.tsv", "w") as f:
        f.write("query_id\ttranscript_id\tprotein_id\taa_start\taa_end\tensp_base\n")
        for r in rows:
            f.write(f"{r['query_id']}\t{r['transcript_id']}\t{r['protein_id']}\t{r['aa_start']}\t{r['aa_end']}\t{r['ensp_base']}\n")

    # Deterministic 1,000-transcript sample for Web APIs (and matched comparison)
    rng = random.Random(42)
    sample = rng.sample(rows, 1000)
    sample.sort(key=lambda r: r["query_id"])
    with open(OUT / "concordant_sample_1000.tsv", "w") as f:
        cols = ["query_id", "transcript_id", "protein_id", "contig", "strand", "aa_start", "aa_end", "ensp_base"]
        f.write("\t".join(cols) + "\n")
        for r in sample:
            f.write("\t".join(r[c] for c in cols) + "\n")
    s_ensp = sum(1 for r in sample if r["ensp_base"])
    print(f"Wrote concordant_sample_1000.tsv ({s_ensp}/1000 with ENSP xref)")

    # Filter full GRCh38 GTF to exact (contig, transcript_id) + parent gene rows
    print("Filtering full RefSeq GRCh38 GTF to exact 69,457 concordant transcripts...")
    gene_rows: dict[tuple[str, str], str] = {}
    needed_genes: set[tuple[str, str]] = set()
    tx_to_gene: dict[str, str] = {}
    kept_lines: list[str] = []

    with open(FULL_GTF) as fin:
        for line in fin:
            if line.startswith("#") or not line.strip():
                continue
            tab1 = line.find("\t")
            chrom = line[:tab1]
            # Quick feature check
            parts = line.split("\t", 8)
            ftype = parts[2]
            if ftype == "gene":
                m = _GENE_RE.search(parts[8])
                if m:
                    gene_rows[(chrom, m.group(1))] = line
            elif ftype in ("transcript", "exon", "CDS", "start_codon", "stop_codon"):
                mt = _TX_RE.search(parts[8])
                if mt and (chrom, mt.group(1)) in target_pairs:
                    kept_lines.append(line)
                    mg = _GENE_RE.search(parts[8])
                    if mg:
                        needed_genes.add((chrom, mg.group(1)))
                        tx_to_gene.setdefault(mt.group(1), mg.group(1))

    gtf_out = OUT / "concordant_refseq.gtf"
    with open(gtf_out, "w") as fout:
        for gk in sorted(needed_genes):
            if gk in gene_rows:
                fout.write(gene_rows[gk])
        for ln in kept_lines:
            fout.write(ln)

    with open(OUT / "concordant_gene_symbols.tsv", "w") as fg:
        fg.write("transcript_id\tgene_symbol\n")
        for tx, g in sorted(tx_to_gene.items()):
            fg.write(f"{tx}\t{g}\n")

    print(f"Wrote {gtf_out} ({len(needed_genes):,} genes, {len(kept_lines):,} feature lines, {len(tx_to_gene):,} tx symbols)")


if __name__ == "__main__":
    main()
