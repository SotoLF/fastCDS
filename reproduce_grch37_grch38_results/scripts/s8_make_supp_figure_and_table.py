#!/usr/bin/env python3
"""Generate publication-ready Supplementary Figure and Supplementary Table for the
GRCh38 vs GRCh37 genome-wide RefSeq validation benchmark.

All percentages are rounded half-up to 1 decimal place (Decimal ROUND_HALF_UP).
Outputs are 100% pure vector shapes + editable TrueType text in Illustrator
(pdf.fonttype = 42, Type3 = 0, RasterImg = 0).

Outputs:
  figures/supp/FigS_grch37_grch38_validation.{pdf,png}
  tables/TableS_grch37_grch38_accuracy.{tsv,md}
"""

from __future__ import annotations

import csv
import gzip
from collections import defaultdict
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
TABLES = ROOT / "tables"
FIGURES_SUPP = ROOT / "figures" / "supp"

plt.rcParams.update({
    "pdf.fonttype": 42,      # Editable TrueType text objects in Adobe Illustrator
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "font.family": "DejaVu Sans",
    "font.size": 9.2,
    "axes.titlesize": 10.8,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 300,
    "savefig.bbox": "tight",
})


def pct_1d_up(num: int, den: int) -> float:
    """Exact percentage rounded half-up to 1 decimal place."""
    if den == 0:
        return 0.0
    val = (Decimal(num) * Decimal(100)) / Decimal(den)
    return float(val.quantize(Decimal("0.1"), rounding=ROUND_HALF_UP))


def fmt_pct_1d(num: int, den: int) -> str:
    if den == 0:
        return "0.0%"
    val = (Decimal(num) * Decimal(100)) / Decimal(den)
    q = val.quantize(Decimal("0.1"), rounding=ROUND_HALF_UP)
    return f"{q:.1f}%"


def compute_resolvable_tx_counts(asm: str) -> dict[str, dict[str, int]]:
    """Compute transcript-level all-resolvable-tiles-exact counts directly from
    {asm}/results/tiles/eval_queries.tsv.gz (consistent with t15e tile definition).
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

        # Primary vs patch resolvable tiles (from bam_correct vs bamplacements_correct on 'all')
        n_chr_tiles = cats["all"]["bam"]
        n_patch_tiles = cats["all"]["n"] - n_chr_tiles

        data[asm] = {
            "total_tx": n_total_tx,
            "conc_tx": n_conc_tx,
            "disc_tx": n_disc_tx,
            "conc": conc_row,
            "cats": cats,
            "tx": tx_counts,
            "chr_tiles": n_chr_tiles,
            "patch_tiles": n_patch_tiles,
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


def _card(ax, x: float, y: float, w: float, h: float, title: str, lines: list[str],
          fc: str, ec: str, title_col: str) -> None:
    rect = patches.Rectangle((x, y), w, h, facecolor=fc, edgecolor=ec, linewidth=1.2, zorder=3)
    ax.add_patch(rect)
    cx = x + w / 2.0
    ax.text(cx, y + h * 0.77, title, ha="center", va="center",
            fontsize=9.6, fontweight="bold", color=title_col, zorder=4)
    if len(lines) == 2:
        ax.text(cx, y + h * 0.45, lines[0], ha="center", va="center",
                fontsize=8.3, color="#2b3a4a", zorder=4)
        ax.text(cx, y + h * 0.17, lines[1], ha="center", va="center",
                fontsize=8.0, color="#4a5b6c", zorder=4)


def make_figure(data: dict[str, dict]) -> None:
    # 7 rows from top to bottom (we reverse for y-axis bottom-to-top)
    row_specs = [
        ("all", "All discordant tiles (A–E)"),
        ("A",   "A · Substitutions"),
        ("B",   "B · Extra genome bases"),
        ("C",   "C · Extra mRNA bases"),
        ("D",   "D · CDS start off-chr"),
        ("E",   "E · Special rules"),
        ("tx",  "Discordant tx (all exact)"),
    ]
    n_rows = len(row_specs)
    # y positions with extra visual gap after 'all' (top) and before 'tx' (bottom)
    y_base = np.array([6.55, 5.25, 4.25, 3.25, 2.25, 1.25, 0.0])

    modes = [
        ("map",           "fastCDS map",                       "#9ecae1"),
        ("internal",      "fastCDS validate (internal)",       "#4292c6"),
        ("bam",           "fastCDS validate (BAM, no patches)","#2171b5"),
        ("bamplacements", "fastCDS validate (BAM + patches)",  "#1b7837"),
    ]
    bar_h = 0.175
    offsets = np.array([1.5, 0.5, -0.5, -1.5]) * bar_h  # Map top -> BAM+patches bottom

    fig = plt.figure(figsize=(13.6, 8.6))
    gs = fig.add_gridspec(2, 2, height_ratios=[0.17, 1.0], hspace=0.14, wspace=0.28)

    ax_top = fig.add_subplot(gs[0, :])
    ax_38 = fig.add_subplot(gs[1, 0])
    ax_37 = fig.add_subplot(gs[1, 1])

    # Top cohort summary strip (keyword-only, clean rectangles)
    ax_top.set_xlim(0, 100)
    ax_top.set_ylim(0, 100)
    ax_top.axis("off")

    d38, d37 = data["grch38"], data["grch37"]
    _card(
        ax_top, 1.0, 8, 47.0, 84,
        f"GRCh38.p14 RefSeq  ·  {d38['total_tx']:,} coding tx",
        [
            f"Concordant: {d38['conc_tx']:,} ({fmt_pct_1d(d38['conc_tx'], d38['total_tx'])})  ·  "
            f"Discordant: {d38['disc_tx']:,} ({fmt_pct_1d(d38['disc_tx'], d38['total_tx'])})",
            f"Resolvable: {d38['cats']['all']['n']:,} tiles "
            f"({d38['chr_tiles']:,} chr · {d38['patch_tiles']:,} patch · "
            f"-{d38['cats']['all']['excluded']:,} unresolv.)",
        ],
        fc="#eef4fb", ec="#2166ac", title_col="#1a3b5c",
    )
    _card(
        ax_top, 52.0, 8, 47.0, 84,
        f"GRCh37.p13 RefSeq  ·  {d37['total_tx']:,} coding tx",
        [
            f"Concordant: {d37['conc_tx']:,} ({fmt_pct_1d(d37['conc_tx'], d37['total_tx'])})  ·  "
            f"Discordant: {d37['disc_tx']:,} ({fmt_pct_1d(d37['disc_tx'], d37['total_tx'])})",
            f"Resolvable: {d37['cats']['all']['n']:,} tiles "
            f"({d37['chr_tiles']:,} chr · {d37['patch_tiles']:,} patch · "
            f"-{d37['cats']['all']['excluded']:,} unresolv.)",
        ],
        fc="#eef6f0", ec="#1b7837", title_col="#154d27",
    )

    panels = [
        (ax_38, "grch38", "A. GRCh38.p14 — Accuracy by mode & category", True),
        (ax_37, "grch37", "B. GRCh37.p13 — Accuracy by mode & category", False),
    ]

    for ax, asm, title, show_names in panels:
        d = data[asm]
        y_labels = []
        for idx, (key, label) in enumerate(row_specs):
            yc = y_base[idx]
            if key == "tx":
                row = d["tx"]
                n = row["resolvable_tx"]
                unit = "tx"
            else:
                row = d["cats"][key]
                n = row["n"]
                unit = "tiles"

            if show_names:
                y_labels.append(f"{label}\n(n = {n:,} {unit})")
            else:
                y_labels.append(f"n = {n:,} {unit}")

            for m_idx, (m_key, m_label, col) in enumerate(modes):
                val = pct_1d_up(row[m_key], n)
                txt = fmt_pct_1d(row[m_key], n)
                ypos = yc + offsets[m_idx]
                ax.barh(
                    ypos, val, height=bar_h * 0.86, color=col, edgecolor="none",
                    label=m_label if (idx == 0 and show_names) else None,
                    zorder=3,
                )
                is_bold = (key in ("all", "tx")) or (m_key == "bamplacements")
                ax.text(
                    val + 1.4, ypos, txt,
                    va="center", ha="left",
                    fontsize=7.8 if not is_bold else 8.1,
                    fontweight="bold" if is_bold else "normal",
                    color="#1a1a1a" if m_key != "bamplacements" else "#15572b",
                    zorder=4,
                )

        # Subtle horizontal separators isolating summary rows (top: All tiles, bottom: Discordant tx)
        ax.axhline(5.90, color="#cccccc", linestyle="--", linewidth=0.9, zorder=1)
        ax.axhline(0.62, color="#cccccc", linestyle="--", linewidth=0.9, zorder=1)

        # Light vertical grid
        ax.xaxis.grid(True, color="#e6e6e6", linewidth=0.7, zorder=0)
        ax.set_axisbelow(True)

        ax.set_yticks(y_base)
        ax.set_yticklabels(y_labels, fontsize=8.8 if show_names else 8.3)
        if show_names:
            # Bold the first (All) and last (tx) y-tick labels
            for tick_i in (0, n_rows - 1):
                ax.get_yticklabels()[tick_i].set_fontweight("bold")
        else:
            for tick_i in (0, n_rows - 1):
                ax.get_yticklabels()[tick_i].set_fontweight("bold")
            for tl in ax.get_yticklabels():
                tl.set_color("#444444")

        ax.set_xlim(0, 118)
        ax.set_xticks([0, 20, 40, 60, 80, 100])
        ax.set_ylim(-0.55, 7.12)
        ax.set_xlabel("Exact accuracy (%)")
        ax.set_title(title, pad=8)

    handles, leg_labels = ax_38.get_legend_handles_labels()
    fig.legend(
        handles, leg_labels, loc="lower center", bbox_to_anchor=(0.54, -0.025),
        ncol=4, frameon=False, fontsize=8.9,
    )
    fig.text(
        0.54, -0.055,
        "Concordant whole-protein exactness (all 4 modes): "
        "GRCh38 = 69,456/69,457 (100.0%*) · GRCh37 = 64,907/64,908 (100.0%*); "
        "*sole exception: NM_001424184.1 (poly-A completed stop codon).",
        ha="center", va="center", fontsize=8.0, color="#555555",
    )

    FIGURES_SUPP.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        out = FIGURES_SUPP / f"FigS_grch37_grch38_validation.{ext}"
        fig.savefig(out, dpi=300)
        print(f"Saved {out}")
    plt.close(fig)


def main() -> None:
    data = load_summary_data()
    write_supp_table(data)
    make_figure(data)


if __name__ == "__main__":
    main()
