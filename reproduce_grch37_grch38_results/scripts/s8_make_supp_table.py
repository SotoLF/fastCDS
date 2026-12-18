#!/usr/bin/env python3
"""Generate the Supplementary Table for the GRCh38 vs GRCh37 genome-wide
RefSeq validation benchmark.

All percentages are rounded half-up to 1 decimal place (Decimal ROUND_HALF_UP).

Outputs:
  tables/TableS_grch37_grch38_accuracy.{tsv,md}
"""

from __future__ import annotations

import csv
import gzip
from collections import defaultdict
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
TABLES = ROOT / "tables"


def fmt_pct_1d(num: int, den: int) -> str:
    if den == 0:
        return "0.0%"
    val = (Decimal(num) * Decimal(100)) / Decimal(den)
    q = val.quantize(Decimal("0.1"), rounding=ROUND_HALF_UP)
    return f"{q:.1f}%"


def compute_resolvable_tx_counts(asm: str) -> dict[str, dict[str, int]]:
    """Compute transcript-level all-resolvable-tiles-exact counts directly from
    {asm}/results/tiles/tile_results.tsv.gz (consistent with t15e tile definition).
    """
    p = ROOT / asm / "results" / "tiles" / "tile_results.tsv.gz"
    by_tx: dict[str, list[dict[str, str]]] = defaultdict(list)
    with gzip.open(p, "rt", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["truth_state"] == "complete" or r["placement_evaluable"] == "1":
                by_tx[r["transcript_id"]].append(r)

    total_tx = len(by_tx)
    counts = {
        "resolvable_tx": total_tx,
        "map": 0,
        "internal": 0,
        "bam": 0,
        "bamplacements": 0,
    }
    for rows in by_tx.values():
        if all(r["map_class"] == "correct" for r in rows):
            counts["map"] += 1
        if all(r["internal_class"] == "correct" for r in rows):
            counts["internal"] += 1
        if all(r["bam_class"] == "correct" for r in rows):
            counts["bam"] += 1
        if all(r["any_placement_correct"] == "1" for r in rows):
            counts["bamplacements"] += 1
    return counts


def load_summary_data() -> dict[str, dict]:
    t1 = pd.read_csv(TABLES / "t1_transcripts.tsv", sep="\t")
    t15e = pd.read_csv(TABLES / "t15e_resolvable_by_mode.tsv", sep="\t")
    t16 = pd.read_csv(TABLES / "t16_concordant_whole_proteins.tsv", sep="\t")

    data = {}
    for asm in ("grch38", "grch37"):
        sub_t1 = t1[t1["assembly"] == asm]
        n_total_tx = int(sub_t1[sub_t1["status"] == "total"]["transcripts"].iloc[0])
        n_conc_tx = int(sub_t1[sub_t1["status"] == "concordant"]["transcripts"].iloc[0])
        n_disc_tx = int(sub_t1[(sub_t1["status"] == "discordant") & (sub_t1["discordance_type"] == "-")]["transcripts"].iloc[0])

        sub_t16 = t16[t16["assembly"] == asm].set_index("mode")
        conc_row = {
            "n": int(sub_t16.loc["map", "proteins"]),
            "excluded": 0,
            "map": int(sub_t16.loc["map", "exact"]),
            "internal": int(sub_t16.loc["internal", "exact"]),
            "bam": int(sub_t16.loc["bam", "exact"]),
            "bamplacements": int(sub_t16.loc["bamplacements", "exact"]),
        }

        sub_15 = t15e[t15e["assembly"] == asm].set_index("type")
        cats = {}
        for c in ("A", "B", "C", "D", "E", "all"):
            r = sub_15.loc[c]
            cats[c] = {
                "n": int(r["resolvable_tiles"]),
                "excluded": int(r["unresolvable_excluded"]),
                "map": int(r["map_correct"]),
                "internal": int(r["internal_correct"]),
                "bam": int(r["bam_correct"]),
                "bamplacements": int(r["bamplacements_correct"]),
            }

        tx_counts = compute_resolvable_tx_counts(asm)
        tx_counts["excluded"] = n_disc_tx - tx_counts["resolvable_tx"]

        data[asm] = {
            "total_tx": n_total_tx,
            "conc_tx": n_conc_tx,
            "disc_tx": n_disc_tx,
            "conc": conc_row,
            "cats": cats,
            "tx": tx_counts,
        }
    return data


def write_supp_table(data: dict[str, dict]) -> None:
    """Write clean Supplementary Table (TSV + Markdown) with 1-decimal round-half-up %."""
    cat_labels = [
        ("Concordant", "Concordant (whole-protein)"),
        ("A", "A (substitutions only)"),
        ("B", "B (extra bases in genome)"),
        ("C", "C (extra bases in transcript)"),
        ("D", "D (CDS start outside chromosome)"),
        ("E", "E (special translation rules)"),
        ("all", "All resolvable discordant tiles (A-E)"),
        ("tx", "Discordant transcripts (all resolvable tiles exact)"),
    ]

    tsv_rows = []
    md_lines = [
        "# Supplementary Table — Genome-wide RefSeq validation accuracy (GRCh38.p14 and GRCh37.p13)",
        "",
        "Percentages are rounded half-up to 1 decimal place (`ROUND_HALF_UP`). "
        "Concordant queries show `100.0%*` because 1 transcript in each assembly "
        "(`NM_001424184.1`, whose stop codon is completed by a poly-A tail) is the sole exception "
        "(GRCh38: 69,456 / 69,457 = 99.999%; GRCh37: 64,907 / 64,908 = 99.998%).",
        "",
    ]

    for asm, asm_title in (("grch38", "GRCh38.p14"), ("grch37", "GRCh37.p13")):
        d = data[asm]
        md_lines.append(
            f"## {asm_title} ({d['total_tx']:,} coding transcripts: "
            f"{d['conc_tx']:,} concordant, {d['disc_tx']:,} discordant)"
        )
        md_lines.append("")
        md_lines.append(
            "| Category | Resolvable (excluded) | Map | Internal | BAM (no patches) | BAM + patches |"
        )
        md_lines.append("|---|---:|---:|---:|---:|---:|")

        for key, label in cat_labels:
            if key == "Concordant":
                row = d["conc"]
                n, excl = row["n"], row["excluded"]
                star = "*"
            elif key == "tx":
                row = d["tx"]
                n, excl = row["resolvable_tx"], row["excluded"]
                star = ""
            else:
                row = d["cats"][key]
                n, excl = row["n"], row["excluded"]
                star = ""

            m_c, i_c, b_c, bp_c = row["map"], row["internal"], row["bam"], row["bamplacements"]
            m_p = f"{fmt_pct_1d(m_c, n)}{star}"
            i_p = f"{fmt_pct_1d(i_c, n)}{star}"
            b_p = f"{fmt_pct_1d(b_c, n)}{star}"
            bp_p = f"{fmt_pct_1d(bp_c, n)}{star}"

            tsv_rows.append({
                "assembly": asm_title,
                "category": label,
                "resolvable_n": n,
                "excluded_n": excl,
                "map_correct": m_c,
                "map_pct": m_p,
                "internal_correct": i_c,
                "internal_pct": i_p,
                "bam_no_patches_correct": b_c,
                "bam_no_patches_pct": b_p,
                "bam_patches_correct": bp_c,
                "bam_patches_pct": bp_p,
            })

            bold = "**" if key in ("all", "tx") else ""
            md_lines.append(
                f"| {bold}{label}{bold} | {bold}{n:,}{bold} *({excl:,})* | "
                f"{bold}{m_c:,} ({m_p}){bold} | {bold}{i_c:,} ({i_p}){bold} | "
                f"{bold}{b_c:,} ({b_p}){bold} | {bold}{bp_c:,} ({bp_p}){bold} |"
            )
        md_lines.append("")

    tsv_path = TABLES / "TableS_grch37_grch38_accuracy.tsv"
    pd.DataFrame(tsv_rows).to_csv(tsv_path, sep="\t", index=False)

    md_path = TABLES / "TableS_grch37_grch38_accuracy.md"
    md_path.write_text("\n".join(md_lines), encoding="utf-8")
    print(f"Saved {tsv_path}")
    print(f"Saved {md_path}")


def main() -> None:
    data = load_summary_data()
    write_supp_table(data)


if __name__ == "__main__":
    main()
