#!/usr/bin/env python3
"""Generate Supplementary Accuracy Benchmark figure (Illustrator-editable TrueType PDF):
  - Top: minimalist keyword-only workflow showing GRCh38.p14 RefSeq query & tile construction
  - Bottom-left  (Panel A): Concordant transcripts (69,457 whole-protein queries)
  - Bottom-right (Panel B): Discordant tiles (20,566 resolvable tiles)

All percentages rounded to 1 decimal; 100% pure vector shapes + TrueType editable text
(pdf.fonttype = 42, Type3 = 0, RasterImg = 0).

Outputs:
  figures/supp/FigS_accuracy_benchmark.{png,pdf}
"""

from __future__ import annotations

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
    "font.size": 9.5,
    "axes.titlesize": 11.0,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.8,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 300,
    "savefig.bbox": "tight",
})

# Display order & clean labels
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


def _box(ax, x: float, y: float, w: float, h: float, title: str, sub: str,
         fc: str, ec: str, title_col: str = "#1a1a1a", sub_col: str = "#444444",
         lw: float = 1.2) -> None:
    rect = patches.Rectangle(
        (x, y), w, h, facecolor=fc, edgecolor=ec, linewidth=lw, zorder=3,
    )
    ax.add_patch(rect)
    cx = x + w / 2.0
    if sub:
        ax.text(cx, y + h * 0.65, title, ha="center", va="center",
                fontsize=9.2, fontweight="bold", color=title_col, zorder=4)
        ax.text(cx, y + h * 0.27, sub, ha="center", va="center",
                fontsize=8.0, color=sub_col, zorder=4)
    else:
        ax.text(cx, y + h * 0.5, title, ha="center", va="center",
                fontsize=9.2, fontweight="bold", color=title_col, zorder=4)


def _arrow(ax, x0: float, y0: float, x1: float, y1: float, color: str = "#555555", lw: float = 1.2) -> None:
    ax.annotate(
        "", xy=(x1, y1), xytext=(x0, y0),
        arrowprops=dict(arrowstyle="-|>", color=color, lw=lw, mutation_scale=11, shrinkA=0, shrinkB=0),
        zorder=2,
    )


def draw_workflow(ax) -> None:
    """Minimalist keyword-and-number workflow aligned directly above Panels A & B."""
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 100)
    ax.axis("off")

    # Root box: GRCh38.p14 RefSeq
    _box(ax, 34, 77, 32, 21,
         "GRCh38.p14 RefSeq", "69,633 coding tx",
         fc="#eef3f8", ec="#2c3e50", title_col="#1a252f", sub_col="#34495e")

    # Split from root (50, 77) -> (22, 61) and (76, 61)
    ax.plot([50, 50], [77, 69], color="#555555", lw=1.2, zorder=2)
    ax.plot([22, 76], [69, 69], color="#555555", lw=1.2, zorder=2)
    _arrow(ax, 22, 69, 22, 60)
    _arrow(ax, 76, 69, 76, 60)

    # Row 2 Left: Concordant
    _box(ax, 7, 39, 30, 21,
         "Concordant", "69,457 tx (99.8%)",
         fc="#edf7ee", ec="#1b7837", title_col="#1b7837", sub_col="#2d5a35")

    # Row 2 Right: Discordant
    _box(ax, 53, 39, 46, 21,
         "Discordant  ·  176 tx (0.2%)", "A: 88  ·  B: 18  ·  C: 56  ·  D: 3  ·  E: 11",
         fc="#eef4fb", ec="#2166ac", title_col="#2166ac", sub_col="#2b4c70")

    # Left branch down -> Whole-protein queries
    _arrow(ax, 22, 39, 22, 24)
    _box(ax, 7, 2, 30, 22,
         "Whole-protein", "69,457 queries",
         fc="#f7f7f7", ec="#555555")

    # Right branch down -> 20-aa tiles -> (-83 unresolvable) -> Resolvable test set
    ax.plot([76, 76], [39, 31], color="#555555", lw=1.2, zorder=2)
    ax.plot([59, 76], [31, 31], color="#555555", lw=1.2, zorder=2)
    _arrow(ax, 59, 31, 59, 25)

    _box(ax, 48, 1, 22, 24,
         "20-aa tiles (step 10)", "20,649 tiles",
         fc="#f7f7f7", ec="#555555")

    _arrow(ax, 70, 13, 78, 13)
    ax.text(74.0, 16.5, "-83\nunresolv.", ha="center", va="bottom",
            fontsize=7.4, color="#666666")

    # 3-line Resolvable box with comfortable padding
    rect_r = patches.Rectangle((78, 1), 21.8, 24, facecolor="#eaf2fb", edgecolor="#2166ac", linewidth=1.2, zorder=3)
    ax.add_patch(rect_r)
    cx_r = 78 + 21.8 / 2.0
    ax.text(cx_r, 1 + 24 * 0.77, "Resolvable", ha="center", va="center",
            fontsize=9.2, fontweight="bold", color="#2166ac", zorder=4)
    ax.text(cx_r, 1 + 24 * 0.47, "20,566 tiles", ha="center", va="center",
            fontsize=8.2, fontweight="bold", color="#2b4c70", zorder=4)
    ax.text(cx_r, 1 + 24 * 0.19, "19,232 chr · 1,334 patch", ha="center", va="center",
            fontsize=7.5, color="#2b4c70", zorder=4)


def make_figs_accuracy_benchmark(t0: pd.DataFrame, t2: pd.DataFrame) -> None:
    t0_idx = t0.set_index("tool") if not t0.empty else pd.DataFrame()
    sub = t2[t2["type"] == "all"].set_index("tool_key")

    active = [(k, lbl) for k, lbl in TOOL_ORDER if k in sub.index]
    active = list(reversed(active))

    labels = [lbl for _, lbl in active]
    y = np.arange(len(active))

    # Panel A data (Concordant 69,457)
    c_corr_a, c_inco_a, c_nore_a, c_note = [], [], [], []
    for k, _ in active:
        if not t0_idx.empty and k in t0_idx.index:
            r = t0_idx.loc[k]
            if int(r["n_full"]) > 0:
                n = int(r["n_full"])
                c_corr_a.append(100.0 * int(r["exact_full"]) / n)
                c_inco_a.append(100.0 * int(r["wrong_full"]) / n)
                c_nore_a.append(100.0 * int(r["missing_full"]) / n)
                c_note.append("")
            elif int(r["n_sample1k"]) > 0:
                n = int(r["n_sample1k"])
                c_corr_a.append(100.0 * int(r["exact_sample1k"]) / n)
                c_inco_a.append(100.0 * int(r["wrong_sample1k"]) / n)
                c_nore_a.append(100.0 * int(r["missing_sample1k"]) / n)
                c_note.append("1k")
            else:
                c_corr_a.append(0.0); c_inco_a.append(0.0); c_nore_a.append(0.0)
                c_note.append("API unavailable (HTTP 500)")
        else:
            c_corr_a.append(0.0); c_inco_a.append(0.0); c_nore_a.append(0.0)
            c_note.append("N/A (concordant)")
    c_corr_a = np.array(c_corr_a)
    c_inco_a = np.array(c_inco_a)
    c_nore_a = np.array(c_nore_a)

    # Panel B data (Discordant 20,566 tiles)
    corr = np.array([float(sub.loc[k, "correct_pct"]) for k, _ in active])
    part = np.array([float(sub.loc[k, "partial_pct"]) for k, _ in active])
    inco = np.array([float(sub.loc[k, "incorrect_pct"]) for k, _ in active])
    nore = np.array([float(sub.loc[k, "no_result_pct"]) for k, _ in active])

    fig = plt.figure(figsize=(13.8, 9.5))
    gs = fig.add_gridspec(2, 2, height_ratios=[0.44, 1.0], hspace=0.22, wspace=0.10)

    ax_wf = fig.add_subplot(gs[0, :])
    ax0 = fig.add_subplot(gs[1, 0])
    ax1 = fig.add_subplot(gs[1, 1], sharey=ax0)

    # Top workflow
    draw_workflow(ax_wf)

    col_corr, col_part, col_inco, col_nore = "#1b7837", "#fdae61", "#d73027", "#bdbdbd"

    # Panel A: Concordant (69,457)
    ax0.barh(y, c_corr_a, color=col_corr, edgecolor="none")
    ax0.barh(y, c_inco_a, left=c_corr_a, color=col_inco, edgecolor="none")
    ax0.barh(y, c_nore_a, left=c_corr_a + c_inco_a, color=col_nore, edgecolor="none")
    for i, (val, note) in enumerate(zip(c_corr_a, c_note)):
        if note and note != "1k":
            ax0.barh([i], [100], facecolor="#f2f2f2", edgecolor="#cccccc", linestyle="--", linewidth=0.8)
            ax0.text(50, i, note, va="center", ha="center", color="#666666", fontsize=8.0, style="italic")
            continue
        fmt = f"{val:.1f}%"
        if note == "1k":
            fmt = f"{fmt} (1k)"
        if val >= 14:
            ax0.text(val / 2, i, fmt, va="center", ha="center",
                     color="white", fontsize=8.4, fontweight="bold")
        else:
            ax0.text(val + 1.5, i, fmt, va="center", ha="left",
                     color="white" if c_inco_a[i] >= 15 else "#1a1a1a", fontsize=8.3, fontweight="bold")
    ax0.set_yticks(y)
    ax0.set_yticklabels(labels, fontsize=9.3)
    ax0.set_xlim(0, 100)
    ax0.set_xlabel("Concordant queries (%)")
    ax0.set_title("A. Concordant (n = 69,457)", pad=8)

    # Panel B: Discordant tiles (20,566)
    ax1.barh(y, corr, color=col_corr, edgecolor="none", label="Correct (exact)")
    ax1.barh(y, part, left=corr, color=col_part, edgecolor="none", label="Partial")
    ax1.barh(y, inco, left=corr + part, color=col_inco, edgecolor="none", label="Incorrect")
    ax1.barh(y, nore, left=corr + part + inco, color=col_nore, edgecolor="none", label="No result / unmapped")
    for i, val in enumerate(corr):
        if val >= 12:
            ax1.text(val / 2, i, f"{val:.1f}%", va="center", ha="center",
                     color="white", fontsize=8.4, fontweight="bold")
        else:
            ax1.text(val + 1.5, i, f"{val:.1f}%", va="center", ha="left",
                     color="#1a1a1a", fontsize=8.3, fontweight="bold")
    ax1.tick_params(labelleft=False)
    ax1.set_xlim(0, 100)
    ax1.set_xlabel("Resolvable discordant tiles (%)")
    ax1.set_title("B. Discordant tiles (n = 20,566)", pad=8)

    handles, leg_labels = ax1.get_legend_handles_labels()
    fig.legend(handles, leg_labels, loc="lower center", bbox_to_anchor=(0.55, -0.015),
               ncol=4, frameon=False, fontsize=9.2)

    FIGURES_SUPP.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(FIGURES_SUPP / f"FigS_accuracy_benchmark.{ext}", dpi=300)
    plt.close(fig)
    print(f"Saved {FIGURES_SUPP / 'FigS_accuracy_benchmark.{png,pdf}'}")


def main() -> None:
    t0 = pd.read_csv(TABLES / "t0_concordant_control_all_tools.tsv", sep="\t")
    t2 = pd.read_csv(TABLES / "t2_error_breakdown_all_tools.tsv", sep="\t")
    make_figs_accuracy_benchmark(t0, t2)


if __name__ == "__main__":
    main()
