#!/usr/bin/env python3
"""Unified accuracy evaluator for fastCDS (4 modes) and all external tools
on the GRCh38 discordant-transcript tile benchmark (176 transcripts; 20,649
tiles; 20,566 resolvable, 83 unresolvable).

Produces publication-ready summary tables in reproduce_benchmark_accuracy/tables/:
  - t1_resolvable_by_type_all_tools.tsv     Main accuracy table (A, B, C, D, E, All, Transcripts)
  - t2_error_breakdown_all_tools.tsv        Detailed correct / partial / incorrect / no_result counts
  - t3_transcript_level_accuracy.tsv        Transcripts with 100% resolvable tiles exact
  - t4_transvar_analysis.tsv                TransVar single-exon vs multi-exon, exon vs span, pos vs HGVS
  - t5_crossref_coverage.tsv                RefSeq -> Ensembl/UniProt xref & sequence concordance by type
  - per_tile_evaluation.tsv.gz              Per-tile class for every tool (for plotting & notebooks)
"""

from __future__ import annotations

import csv
import gzip
import json
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
REPO = ROOT.parent
WORK = ROOT / "work"
RESULTS = ROOT / "results"
TABLES = ROOT / "tables"
GRCH38_FNA = REPO / "reproduce_grch37_grch38_results" / "data" / "grch38" / "GCF_000001405.40_GRCh38.p14_genomic.fna"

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

TYPES = ["A", "B", "C", "D", "E"]


def load_patch_name_aliases(fna_path: Path) -> dict[str, str]:
    """Map GRC patch/alt contig names (e.g. HG2461_PATCH, HG126_PATCH, HSCHR...)
    from GRCh38.p14 genomic FASTA headers to RefSeq NW_/NT_ accessions."""
    aliases: dict[str, str] = {}
    if not fna_path.exists():
        return aliases
    with open(fna_path) as f:
        for line in f:
            if not line.startswith(">"):
                continue
            parts = line[1:].strip().split()
            if len(parts) < 2:
                continue
            acc = parts[0]
            for tok in parts[1:]:
                tc = tok.rstrip(",;")
                if "_PATCH" in tc or tc.startswith(("HSCHR", "CHR_HSCHR", "HG", "KI", "GL")):
                    aliases[tc] = acc
            aliases.setdefault(parts[-1].rstrip(",;"), acc)
    return aliases


PATCH_ALIASES: dict[str, str] = load_patch_name_aliases(GRCH38_FNA)


def norm_chrom(c: str) -> str:
    if c in NC_TO_CHROM:
        return NC_TO_CHROM[c]
    if c in PATCH_ALIASES:
        return PATCH_ALIASES[c]
    if c.startswith("chr"):
        c = c[3:]
    if c in PATCH_ALIASES:
        return PATCH_ALIASES[c]
    if c == "M":
        return "MT"
    return c


def parse_blocks_str(s: str) -> list[tuple[int, int]]:
    out = []
    for part in (s or "").replace(" ", "").split(","):
        if "-" in part:
            a, b = part.split("-", 1)
            if a.isdigit() and b.isdigit():
                out.append((int(a), int(b)))
    return out


def blocks_to_positions(blocks: list[tuple[int, int]]) -> set[int]:
    return {p for a, b in blocks for p in range(min(a, b), max(a, b) + 1)}


def load_external_tsv(path: Path) -> tuple[dict[str, dict[str, set[int]]], dict[str, str]]:
    """Return (qid -> {norm_chrom -> set of 1-based positions}, qid -> status)."""
    coords: dict[str, dict[str, set[int]]] = defaultdict(lambda: defaultdict(set))
    statuses: dict[str, str] = {}
    if not path.exists():
        return coords, statuses
    with open(path) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            qid = r["query_id"]
            st = r["status"]
            if st == "ok" and r["chrom"] != "NA" and r["start"] != "NA" and r["end"] != "NA":
                c = norm_chrom(r["chrom"])
                a, b = int(r["start"]), int(r["end"])
                coords[qid][c].update(range(min(a, b), max(a, b) + 1))
                statuses[qid] = "ok"
            else:
                statuses.setdefault(qid, st)
    return coords, statuses


def classify_tile_external(
    tool_by_chrom: dict[str, set[int]],
    status: str,
    primary_chrom: str,
    truth_state: str,
    truth_pos: set[int],
    placement_pos: dict[str, set[int]],
    span_only: bool = False,
) -> tuple[str, str]:
    """Return (class, detail_reason) on a resolvable tile."""
    if not tool_by_chrom:
        return "no_result", status or "no_result"
    if len(tool_by_chrom) > 1:
        return "incorrect", "multi_chrom"
    t_chrom, t_pos = next(iter(tool_by_chrom.items()))

    def eq_positions(pred: set[int], ref: set[int]) -> tuple[bool, bool]:
        if span_only:
            p_lo, p_hi = min(pred), max(pred)
            r_lo, r_hi = min(ref), max(ref)
            if p_lo == r_lo and p_hi == r_hi:
                return True, False
            if p_lo >= r_lo and p_hi <= r_hi:
                return False, True
            return False, False
        if pred == ref:
            return True, False
        if pred.issubset(ref):
            return False, True
        return False, False

    # Check primary chromosome truth first (if complete on primary)
    if truth_state == "complete" and truth_pos and t_chrom == primary_chrom:
        exact, partial = eq_positions(t_pos, truth_pos)
        if exact:
            return "correct", "primary_exact"
        if partial:
            return "partial", "primary_partial"
        return "incorrect", "primary_mismatch"

    # Check any complete patch placement (in case an external tool mapped to the patch)
    for pcontig, pset in placement_pos.items():
        if t_chrom == norm_chrom(pcontig):
            exact, partial = eq_positions(t_pos, pset)
            if exact:
                return "correct", "placement_exact"
            if partial:
                return "partial", "placement_partial"
            return "incorrect", "placement_mismatch"

    if truth_state != "complete" and t_chrom == primary_chrom:
        # Truth is only complete on a patch, yet tool emitted coordinates on primary chrom
        return "incorrect", "primary_instead_of_patch"

    return "incorrect", "wrong_chrom"


def main() -> None:
    TABLES.mkdir(parents=True, exist_ok=True)

    # Load unified tile truth
    tiles = list(csv.DictReader(gzip.open(WORK / "discordant_tiles.tsv.gz", "rt"), delimiter="\t"))
    print(f"Loaded {len(tiles):,} tiles ({sum(int(r['resolvable']) for r in tiles):,} resolvable)")

    # External tool definitions: (key, display_name, filename, span_only)
    ext_specs = [
        ("genomicfeatures", "GenomicFeatures (GRanges)", RESULTS / "genomicfeatures_raw.tsv", False),
        ("geneplot",        "geneplot",                  RESULTS / "geneplot_raw.tsv",        False),
        ("ensembldb",       "ensembldb",                 RESULTS / "ensembldb_raw.tsv",       False),
        ("ensembl_rest",    "Ensembl REST",              RESULTS / "ensembl_rest_raw.tsv",    False),
        ("uniprot_api",     "UniProt API",               RESULTS / "uniprot_api_raw.tsv",     False),
        ("transvar_exon",   "TransVar (exon)",           RESULTS / "transvar_raw.tsv",        False),
        ("transvar_span",   "TransVar (span)",           RESULTS / "transvar_raw.tsv",        True),
        ("transvar_hgvs_exon", "TransVar HGVS (exon)",   RESULTS / "transvar_hgvs_raw.tsv",   False),
        ("transvar_hgvs_span", "TransVar HGVS (span)",   RESULTS / "transvar_hgvs_raw.tsv",   True),
    ]

    # Cache loaded raw TSVs (avoid reloading transvar_raw.tsv twice)
    loaded_files: dict[Path, tuple[dict, dict]] = {}
    active_ext: list[tuple[str, str, Path, bool]] = []
    for key, label, path, span_only in ext_specs:
        if not path.exists():
            print(f"WARNING: missing {path}, skipping {label}")
            continue
        if path not in loaded_files:
            loaded_files[path] = load_external_tsv(path)
        active_ext.append((key, label, path, span_only))

    fastcds_modes = [
        ("fastcds_map",           "fastCDS Map"),
        ("fastcds_internal",      "fastCDS Internal"),
        ("fastcds_bam",           "fastCDS BAM"),
        ("fastcds_bamplacements", "fastCDS BAM + patches"),
    ]

    all_tool_keys = [k for k, _ in fastcds_modes] + [k for k, _, _, _ in active_ext]
    tool_labels = {k: l for k, l in fastcds_modes}
    tool_labels.update({k: l for k, l, _, _ in active_ext})

    # Counters
    # counts[tool][type][cls]
    counts: dict[str, dict[str, Counter]] = {k: defaultdict(Counter) for k in all_tool_keys}
    reasons: dict[str, dict[str, Counter]] = {k: defaultdict(Counter) for k in all_tool_keys}
    tx_resolvable: Counter = Counter()
    tx_type: dict[str, str] = {}
    tx_correct: dict[str, Counter] = {k: Counter() for k in all_tool_keys}
    type_resolvable: Counter = Counter()
    type_unresolvable: Counter = Counter()

    # Single-exon vs multi-exon truth block stats (especially for TransVar)
    tv_exon_stats: dict[str, dict[str, Counter]] = defaultdict(lambda: defaultdict(Counter))

    per_tile_rows = []
    for r in tiles:
        qid = r["query_id"]
        tid = r["transcript_id"]
        ttype = r["type"]
        tx_type[tid] = ttype
        resolvable = int(r["resolvable"]) == 1
        if not resolvable:
            type_unresolvable[ttype] += 1
            continue

        type_resolvable[ttype] += 1
        tx_resolvable[tid] += 1

        primary_chrom = r["chrom"]
        tstate = r["truth_state"]
        tblocks = parse_blocks_str(r["truth_blocks"])
        tpos = blocks_to_positions(tblocks)
        pdict_raw = json.loads(r["placement_truth_json"]) if r["placement_truth_json"] else {}
        ppos = {pc: blocks_to_positions(parse_blocks_str(bs)) for pc, bs in pdict_raw.items()}

        # Determine number of truth CDS blocks (from primary if complete, else first placement)
        if tstate == "complete" and tblocks:
            n_truth_blocks = len(tblocks)
        elif pdict_raw:
            first_bs = next(iter(pdict_raw.values()))
            n_truth_blocks = len(parse_blocks_str(first_bs))
        else:
            n_truth_blocks = 0
        exon_bucket = "single_exon" if n_truth_blocks == 1 else "multi_exon"

        out_row = {
            "query_id": qid,
            "transcript_id": tid,
            "protein_id": r["protein_id"],
            "type": ttype,
            "truth_state": tstate,
            "rescued_by_placement_only": r["rescued_by_placement_only"],
            "n_truth_blocks": n_truth_blocks,
        }

        # Score fastCDS 4 modes (exact match to reproduce_grch37_grch38_results t15e for correct counts,
        # and symmetric with external tools on patch-only tiles: emitted primary coords -> incorrect,
        # no coords -> no_result).
        for fk, col_cls, col_blks in [
            ("fastcds_map",           "fastcds_map_class",           "fastcds_map_blocks"),
            ("fastcds_internal",      "fastcds_internal_class",      "fastcds_internal_blocks"),
            ("fastcds_bam",           "fastcds_bam_class",           "fastcds_bam_blocks"),
            ("fastcds_bamplacements", "fastcds_bamplacements_class", "fastcds_bamplacements_blocks"),
        ]:
            reason = ""
            if fk == "fastcds_bamplacements":
                # In reproduce_grch37_grch38_results, bam+placements resolves primary OR patch placement
                if r[col_cls] == "correct":
                    cls, reason = "correct", "primary_exact"
                elif int(r["fastcds_any_placement_correct"]) == 1:
                    cls, reason = "correct", "placement_exact"
                else:
                    cls, reason = r[col_cls], r[col_cls]
            else:
                cls = r[col_cls]
                if cls == "not_evaluable":
                    # Symmetric with classify_tile_external(): if a primary-only mode emitted
                    # primary-chromosome coordinates for a patch-only tile, mark incorrect;
                    # if it abstained (no coordinates), mark no_result.
                    if parse_blocks_str(r[col_blks]):
                        cls, reason = "incorrect", "primary_instead_of_patch"
                    else:
                        cls, reason = "no_result", "no_primary_coords"
                else:
                    reason = "primary_exact" if cls == "correct" else cls
            counts[fk][ttype][cls] += 1
            counts[fk]["all"][cls] += 1
            reasons[fk][ttype][f"{cls}:{reason}"] += 1
            reasons[fk]["all"][f"{cls}:{reason}"] += 1
            if cls == "correct":
                tx_correct[fk][tid] += 1
            out_row[fk] = cls

        # Score external tools
        for key, _, path, span_only in active_ext:
            coords_map, st_map = loaded_files[path]
            cls, reason = classify_tile_external(
                coords_map.get(qid, {}),
                st_map.get(qid, "no_result"),
                primary_chrom,
                tstate,
                tpos,
                ppos,
                span_only=span_only,
            )
            counts[key][ttype][cls] += 1
            counts[key]["all"][cls] += 1
            reasons[key][ttype][f"{cls}:{reason}"] += 1
            reasons[key]["all"][f"{cls}:{reason}"] += 1
            if cls == "correct":
                tx_correct[key][tid] += 1
            out_row[key] = cls
            if key.startswith("transvar"):
                tv_exon_stats[key][exon_bucket][cls] += 1
                tv_exon_stats[key]["all"][cls] += 1

        per_tile_rows.append(out_row)

    # Write per_tile_evaluation.tsv.gz
    with gzip.open(TABLES / "per_tile_evaluation.tsv.gz", "wt", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(per_tile_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(per_tile_rows)

    # 1. Write t1_resolvable_by_type_all_tools.tsv
    t1_path = TABLES / "t1_resolvable_by_type_all_tools.tsv"
    with open(t1_path, "w", newline="") as f:
        hdr = ["row", "resolvable_tiles", "unresolvable_excluded"]
        for k in all_tool_keys:
            hdr.extend([f"{k}_correct", f"{k}_pct"])
        w = csv.writer(f, delimiter="\t")
        w.writerow(hdr)
        for ttype in TYPES + ["all"]:
            n_res = type_resolvable[ttype] if ttype != "all" else sum(type_resolvable.values())
            n_unres = type_unresolvable[ttype] if ttype != "all" else sum(type_unresolvable.values())
            row = [ttype, n_res, n_unres]
            for k in all_tool_keys:
                c = counts[k][ttype]["correct"]
                pct = 100.0 * c / n_res if n_res else 0.0
                row.extend([c, f"{pct:.2f}"])
            w.writerow(row)
        # Transcript-level row (all resolvable tiles exact out of 176)
        n_tx = len(tx_resolvable)
        tx_row = ["transcripts_all_exact", n_tx, 0]
        for k in all_tool_keys:
            c_tx = sum(1 for tid, n in tx_resolvable.items() if tx_correct[k][tid] == n)
            tx_row.extend([c_tx, f"{100.0 * c_tx / n_tx:.2f}"])
        w.writerow(tx_row)

    # 2. Write t2_error_breakdown_all_tools.tsv
    t2_path = TABLES / "t2_error_breakdown_all_tools.tsv"
    with open(t2_path, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow([
            "tool_key", "tool_label", "type", "resolvable_tiles",
            "correct", "correct_pct", "partial", "partial_pct",
            "incorrect", "incorrect_pct", "no_result", "no_result_pct",
            "top_reasons",
        ])
        for k in all_tool_keys:
            for ttype in TYPES + ["all"]:
                n_res = type_resolvable[ttype] if ttype != "all" else sum(type_resolvable.values())
                c = counts[k][ttype]
                top_r = "; ".join(f"{rk}={rv}" for rk, rv in reasons[k][ttype].most_common(5))
                w.writerow([
                    k, tool_labels[k], ttype, n_res,
                    c["correct"], f"{100.0 * c['correct'] / n_res:.2f}",
                    c["partial"], f"{100.0 * c['partial'] / n_res:.2f}",
                    c["incorrect"], f"{100.0 * c['incorrect'] / n_res:.2f}",
                    c["no_result"], f"{100.0 * c['no_result'] / n_res:.2f}",
                    top_r,
                ])

    # 3. Write t3_transcript_level_accuracy.tsv
    t3_path = TABLES / "t3_transcript_level_accuracy.tsv"
    with open(t3_path, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["tool_key", "tool_label", "type", "n_transcripts", "all_exact", "all_exact_pct"])
        for k in all_tool_keys:
            for ttype in TYPES + ["all"]:
                tids = [t for t, tp in tx_type.items() if ttype == "all" or tp == ttype]
                n_t = len(tids)
                n_ex = sum(1 for t in tids if tx_correct[k][t] == tx_resolvable[t])
                w.writerow([k, tool_labels[k], ttype, n_t, n_ex, f"{100.0 * n_ex / n_t:.2f}"])

    # 4. Write t4_transvar_analysis.tsv
    t4_path = TABLES / "t4_transvar_analysis.tsv"
    with open(t4_path, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow([
            "transvar_mode", "exon_structure", "n_tiles",
            "correct", "correct_pct", "incorrect", "no_result",
        ])
        for k in ["transvar_exon", "transvar_span", "transvar_hgvs_exon", "transvar_hgvs_span"]:
            if k not in tv_exon_stats:
                continue
            for eb in ["single_exon", "multi_exon", "all"]:
                c = tv_exon_stats[k][eb]
                n = sum(c.values())
                w.writerow([
                    tool_labels[k], eb, n,
                    c["correct"], f"{100.0 * c['correct'] / n:.2f}" if n else "0.00",
                    c["incorrect"], c["no_result"],
                ])

    # 5. Write t5_crossref_coverage.tsv & t6_catalog_conditional_accuracy.tsv
    xref_path = WORK / "crossrefs.tsv"
    if xref_path.exists():
        xr_rows = list(csv.DictReader(open(xref_path), delimiter="\t"))
        xr_by_tx = {r["transcript_id"]: r for r in xr_rows}
        t5_path = TABLES / "t5_crossref_coverage.tsv"
        with open(t5_path, "w", newline="") as f:
            w = csv.writer(f, delimiter="\t")
            w.writerow([
                "type", "n_transcripts",
                "ensembl_xref", "ensembl_seq_identical",
                "uniprot_xref", "uniprot_seq_identical",
            ])
            for ttype in TYPES + ["all"]:
                sub = [r for r in xr_rows if ttype == "all" or r["type"] == ttype]
                w.writerow([
                    ttype, len(sub),
                    sum(1 for r in sub if r["ensp_base"]),
                    sum(int(r["ens_seq_identical"]) for r in sub),
                    sum(1 for r in sub if r["uniprot_acc"]),
                    sum(int(r["uniprot_seq_identical"]) for r in sub),
                ])

        # t6: Conditional accuracy on seq-identical vs non-identical subsets for catalog-locked tools
        t6_path = TABLES / "t6_catalog_conditional_accuracy.tsv"
        with open(t6_path, "w", newline="") as f:
            w = csv.writer(f, delimiter="\t")
            w.writerow([
                "tool_key", "tool_label", "type",
                "all_n", "all_correct", "all_pct",
                "seq_id_n", "seq_id_correct", "seq_id_pct",
                "seq_diff_n", "seq_diff_correct", "seq_diff_pct",
            ])
            for tk, seq_col in [
                ("ensembl_rest", "ens_seq_identical"),
                ("ensembldb", "ens_seq_identical"),
                ("uniprot_api", "uniprot_seq_identical"),
            ]:
                if tk not in all_tool_keys:
                    continue
                for ttype in TYPES + ["all"]:
                    sub_r = [pr for pr in per_tile_rows if ttype == "all" or pr["type"] == ttype]
                    all_n = len(sub_r)
                    all_c = sum(1 for pr in sub_r if pr[tk] == "correct")
                    eq_r = [pr for pr in sub_r if int(xr_by_tx[pr["transcript_id"]][seq_col]) == 1]
                    ne_r = [pr for pr in sub_r if int(xr_by_tx[pr["transcript_id"]][seq_col]) == 0]
                    eq_n, eq_c = len(eq_r), sum(1 for pr in eq_r if pr[tk] == "correct")
                    ne_n, ne_c = len(ne_r), sum(1 for pr in ne_r if pr[tk] == "correct")
                    w.writerow([
                        tk, tool_labels[tk], ttype,
                        all_n, all_c, f"{100.0 * all_c / all_n:.2f}" if all_n else "0.00",
                        eq_n, eq_c, f"{100.0 * eq_c / eq_n:.2f}" if eq_n else "NA",
                        ne_n, ne_c, f"{100.0 * ne_c / ne_n:.2f}" if ne_n else "NA",
                    ])

    # Print clean summary table to stdout
    print("\n=== GRCh38 Discordant Transcripts Benchmark (20,566 resolvable tiles; 176 transcripts) ===")
    print(f"{'Tool':<26} {'A':>7} {'B':>7} {'C':>7} {'D':>7} {'E':>7} {'All':>8} {'Tx(176)':>9}")
    print("-" * 82)
    for k in all_tool_keys:
        vals = []
        for ttype in TYPES + ["all"]:
            n_res = type_resolvable[ttype] if ttype != "all" else sum(type_resolvable.values())
            pct = 100.0 * counts[k][ttype]["correct"] / n_res
            vals.append(f"{pct:6.2f}%")
        c_tx = sum(1 for tid, n in tx_resolvable.items() if tx_correct[k][tid] == n)
        print(f"{tool_labels[k]:<26} {vals[0]:>7} {vals[1]:>7} {vals[2]:>7} {vals[3]:>7} {vals[4]:>7} {vals[5]:>8} {c_tx:>4}/176")


if __name__ == "__main__":
    main()
