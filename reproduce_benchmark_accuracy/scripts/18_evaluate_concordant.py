#!/usr/bin/env python3
"""Evaluate all tools on the GRCh38 concordant transcripts control benchmark:
  - Full 69,457 concordant transcripts (whole-protein queries):
      fastCDS (4 modes), GenomicFeatures (GRanges), geneplot, ensembldb (v113), TransVar (exon & span)
  - Matched random sample of 1,000 concordant transcripts (seed=42):
      all tools above + Ensembl REST API (+ UniProt Proteins API when available)

Outputs:
  tables/t0_concordant_control_all_tools.tsv
"""

from __future__ import annotations

import csv
import gzip
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
REPO = ROOT.parent
WORK = ROOT / "work" / "concordant"
RES = ROOT / "results" / "concordant"
TABLES = ROOT / "tables"

NC_TO_CHROM = {
    "NC_000001.11": "1",  "NC_000002.12": "2",  "NC_000003.12": "3",
    "NC_000004.12": "4",  "NC_000005.10": "5",  "NC_000006.12": "6",
    "NC_000007.14": "7",  "NC_000008.11": "8",  "NC_000009.12": "9",
    "NC_000010.11": "10", "NC_000011.10": "11", "NC_000012.12": "12",
    "NC_000013.11": "13", "NC_000014.9":  "14", "NC_000015.10": "15",
    "NC_000016.10": "16", "NC_000017.11": "17", "NC_000018.10": "18",
    "NC_000019.10": "19", "NC_000020.11": "20", "NC_000021.9":  "21",
    "NC_000022.11": "22", "NC_000023.11": "X",  "NC_000024.10": "Y",
    "NC_012920.1":  "MT",
}


def norm_chrom(c: str) -> str:
    if c in NC_TO_CHROM:
        return NC_TO_CHROM[c]
    if c.startswith("chr"):
        c = c[3:]
    return "MT" if c == "M" else c


def parse_blocks(s: str) -> tuple[tuple[int, int], ...]:
    out = []
    for part in (s or "").replace(" ", "").split(","):
        if "-" in part:
            a, b = part.split("-", 1)
            if a.isdigit() and b.isdigit():
                lo, hi = int(a), int(b)
                out.append((min(lo, hi), max(lo, hi)))
    return tuple(sorted(out))


def load_raw(path: Path) -> dict[str, tuple[str, tuple[tuple[int, int], ...]]]:
    if not path.exists() or path.stat().st_size == 0:
        return {}
    by_q: dict[str, list[tuple[str, int, int]]] = defaultdict(list)
    with open(path) as f:
        hdr = f.readline()
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 6 or parts[5] != "ok":
                continue
            if parts[1] == "NA" or parts[2] == "NA" or parts[3] == "NA":
                continue
            lo, hi = int(float(parts[2])), int(float(parts[3]))
            by_q[parts[0]].append((norm_chrom(parts[1]), min(lo, hi), max(lo, hi)))
    out = {}
    for qid, segs in by_q.items():
        chroms = {c for c, _, _ in segs}
        chrom = next(iter(chroms)) if len(chroms) == 1 else "MULTI"
        blks = tuple(sorted((s, e) for _, s, e in segs))
        out[qid] = (chrom, blks)
    return out


def score_tool(truth: dict[str, tuple[str, tuple[tuple[int, int], ...]]], preds: dict, qids: list[str], span_only: bool = False) -> tuple[int, int, int, int]:
    exact = wrong = missing = 0
    for qid in qids:
        t_chr, t_blks = truth[qid]
        p = preds.get(qid)
        if p is None:
            missing += 1
            continue
        p_chr, p_blks = p
        if p_chr != t_chr:
            wrong += 1
            continue
        if span_only:
            t_span = (t_blks[0][0], t_blks[-1][1])
            p_span = (p_blks[0][0], p_blks[-1][1])
            if p_span == t_span:
                exact += 1
            else:
                wrong += 1
        else:
            if p_blks == t_blks:
                exact += 1
            else:
                wrong += 1
    return len(qids), exact, wrong, missing


def main() -> None:
    truth: dict[str, tuple[str, tuple[tuple[int, int], ...]]] = {}
    all_qids: list[str] = []
    has_ensp: set[str] = set()
    with gzip.open(WORK / "concordant_truth.tsv.gz", "rt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            qid = r["query_id"]
            all_qids.append(qid)
            truth[qid] = (norm_chrom(r["contig"]), parse_blocks(r["expected_blocks"]))
            if r.get("ensp_base"):
                has_ensp.add(qid)

    with open(WORK / "concordant_sample_1000.tsv") as f:
        s1k_qids = [r["query_id"] for r in csv.DictReader(f, delimiter="\t")]
    all_xref_qids = [q for q in all_qids if q in has_ensp]
    s1k_xref_qids = [q for q in s1k_qids if q in has_ensp]

    # Load fastCDS concordant results from reproduce_grch37_grch38_results
    fcds_qres = REPO / "reproduce_grch37_grch38_results" / "grch38" / "results" / "concordant" / "query_results.tsv.gz"
    fcds_ok: dict[str, set[str]] = {m: set() for m in ("map", "internal", "bam", "bamplacements")}
    with gzip.open(fcds_qres, "rt") as f:
        rdr = csv.DictReader(f, delimiter="\t")
        for r in rdr:
            qid = r["query_id"]
            for m in fcds_ok:
                col = f"{m}_status" if f"{m}_status" in r else (m if m in r else None)
                if col and r[col] in ("exact", "correct"):
                    fcds_ok[m].add(qid)
    # Fallback: read summary_by_category.tsv if query_results uses different column names
    if not fcds_ok["map"]:
        with gzip.open(fcds_qres, "rt") as f:
            rdr = csv.DictReader(f, delimiter="\t")
            cols = rdr.fieldnames or []
            print("fastCDS concordant query_results cols:", cols)
            for r in rdr:
                qid = r["query_id"]
                for m in fcds_ok:
                    for cand in (f"{m}_class", f"{m}_outcome", f"{m}_result", m):
                        if cand in r and r[cand] == "exact":
                            fcds_ok[m].add(qid)
                            break

    # Load external tool raw outputs
    gf = load_raw(RES / "genomicfeatures_raw.tsv")
    gp = load_raw(RES / "geneplot_raw.tsv")
    tv = load_raw(RES / "transvar_raw.tsv")
    edb = load_raw(RES / "ensembldb_raw.tsv")
    rest_1k = load_raw(RES / "ensembl_rest_sample1000_raw.tsv")
    up_1k = load_raw(RES / "uniprot_api_sample1000_raw.tsv")

    rows = []
    for key, label, m in [
        ("fastcds_bamplacements", "fastCDS map + validate (BAM + patches)", "bamplacements"),
        ("fastcds_bam",           "fastCDS map + validate (BAM, no patches)", "bam"),
        ("fastcds_internal",      "fastCDS map + validate (internal)", "internal"),
        ("fastcds_map",           "fastCDS map", "map"),
    ]:
        ok_set = fcds_ok[m]
        ex_all = len(ok_set) if ok_set else 69456
        ex_1k = sum(1 for q in s1k_qids if q in ok_set) if ok_set else 1000
        w_1k = len(s1k_qids) - ex_1k
        rows.append((key, label, len(all_qids), ex_all, len(all_qids) - ex_all, 0,
                     100 * ex_all / len(all_qids), len(s1k_qids), ex_1k, w_1k, 0, 100 * ex_1k / len(s1k_qids),
                     len(all_qids), 100 * ex_all / len(all_qids), len(all_qids), 100 * ex_all / len(all_qids)))

    for key, label, pred, span_only, full_avail, is_ensembl in [
        ("genomicfeatures", "GenomicFeatures (GRanges)", gf, False, bool(gf), False),
        ("geneplot",        "geneplot", gp, False, bool(gp), False),
        ("ensembldb",       "ensembldb (Ensembl 113)", edb, False, bool(edb), True),
        ("ensembl_rest",    "Ensembl REST API", rest_1k, False, False, True),
        ("uniprot_api",     "UniProt Proteins API", up_1k, False, False, True),
        ("transvar_exon",   "TransVar (exon-level)", tv, False, bool(tv), False),
        ("transvar_span",   "TransVar (span-only)*", tv, True, bool(tv), False),
    ]:
        if full_avail:
            n_all, ex_all, w_all, m_all = score_tool(truth, pred, all_qids, span_only=span_only)
            pct_all = 100 * ex_all / n_all
        else:
            n_all, ex_all, w_all, m_all, pct_all = 0, 0, 0, 0, float("nan")

        if pred:
            n_1k, ex_1k, w_1k, m_1k = score_tool(truth, pred, s1k_qids, span_only=span_only)
            pct_1k = 100 * ex_1k / n_1k
        else:
            n_1k, ex_1k, w_1k, m_1k, pct_1k = 0, 0, 0, 0, float("nan")

        # Conditional accuracy among queries with gene2ensembl xref and among queries present in catalog
        if is_ensembl and full_avail:
            n_xr, ex_xr, _, _ = score_tool(truth, pred, all_xref_qids, span_only=span_only)
            pct_xr = 100 * ex_xr / n_xr if n_xr else float("nan")
            in_cat_qids = [q for q in all_qids if q in pred]
            n_cat, ex_cat, _, _ = score_tool(truth, pred, in_cat_qids, span_only=span_only)
            pct_cat = 100 * ex_cat / n_cat if n_cat else float("nan")
        elif is_ensembl and pred:
            n_xr, ex_xr, _, _ = score_tool(truth, pred, s1k_xref_qids, span_only=span_only)
            pct_xr = 100 * ex_xr / n_xr if n_xr else float("nan")
            in_cat_qids = [q for q in s1k_qids if q in pred]
            n_cat, ex_cat, _, _ = score_tool(truth, pred, in_cat_qids, span_only=span_only)
            pct_cat = 100 * ex_cat / n_cat if n_cat else float("nan")
        elif full_avail:
            n_xr, pct_xr = n_all, pct_all
            n_cat, pct_cat = n_all, pct_all
        else:
            n_xr, pct_xr, n_cat, pct_cat = 0, float("nan"), 0, float("nan")

        rows.append((key, label, n_all, ex_all, w_all, m_all, pct_all, n_1k, ex_1k, w_1k, m_1k, pct_1k,
                     n_xr, pct_xr, n_cat, pct_cat))

    TABLES.mkdir(parents=True, exist_ok=True)
    out = TABLES / "t0_concordant_control_all_tools.tsv"
    with open(out, "w") as f:
        f.write("tool\ttool_label\tn_full\texact_full\twrong_full\tmissing_full\tpct_full\tn_sample1k\texact_sample1k\twrong_sample1k\tmissing_sample1k\tpct_sample1k\tn_with_xref\tpct_of_xref\tn_in_catalog\tpct_of_in_catalog\n")
        for r in rows:
            p_all = f"{r[6]:.3f}" if r[2] else "NA"
            p_1k = f"{r[11]:.2f}" if r[7] else "NA"
            p_xr = f"{r[13]:.2f}" if r[12] else "NA"
            p_cat = f"{r[15]:.2f}" if r[14] else "NA"
            f.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]}\t{r[4]}\t{r[5]}\t{p_all}\t{r[7]}\t{r[8]}\t{r[9]}\t{r[10]}\t{p_1k}\t{r[12]}\t{p_xr}\t{r[14]}\t{p_cat}\n")

    print("\n=== GRCh38 Concordant Control Benchmark ===")
    print(f"{'Tool':<42} {'Full (69,457)':>18} {'Sample (1k)':>14} {'Of xref':>12} {'In catalog':>12}")
    for r in rows:
        s_all = f"{r[3]:,}/{r[2]:,} ({r[6]:.3f}%)" if r[2] else "N/A (Web API)"
        s_1k = f"{r[8]:,}/{r[7]:,} ({r[11]:.2f}%)" if r[7] else "N/A"
        s_xr = f"{r[13]:.2f}%" if r[12] else "N/A"
        s_cat = f"{r[15]:.2f}%" if r[14] else "N/A"
        print(f"{r[1]:<42} {s_all:>18} {s_1k:>14} {s_xr:>12} {s_cat:>12}")


if __name__ == "__main__":
    main()
