#!/usr/bin/env python3
"""Generate Illustrator-editable Main Fig 1A (Wall time scaling) and
Supplementary Fig S2 (Peak RAM scaling) for the Laptop profile (4 CPUs, 16 GB RAM):
fastCDS map (1 thread, dashed line) vs. all external competitors (solid lines).

Formatting tailored for Adobe Illustrator editing:
  - pdf.fonttype = 42 (TrueType editable text, never outlined paths)
  - All markers are solid circles ('o') with no edge stroke (markeredgewidth=0)
  - fastCDS map (1 thread) uses a dashed line ('--'); all competitors use solid lines ('-')

Outputs:
  figures/main/Fig1A_wall_time_scaling.{pdf,png}
  figures/supp/FigS2_peak_ram_scaling.{pdf,png}
"""

from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
TABLES = ROOT / "tables"
FIGURES_MAIN = ROOT / "figures" / "main"
FIGURES_SUPP = ROOT / "figures" / "supp"

plt.rcParams.update({
    "pdf.fonttype": 42,       # TrueType editable text in Adobe Illustrator
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "axes.titlesize": 11.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 10.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 300,
    "savefig.bbox": "tight",
})

# (tool_key, legend_label, color, linestyle)
TOOLS = [
    ("fastCDS",         "fastCDS map (1 thread)",    "#08519c", "--"),
    ("genomicfeatures", "GenomicFeatures (GRanges)", "#238b45", "-"),
    ("ensembldb",       "ensembldb (Ensembl 113)",   "#d95f0e", "-"),
    ("geneplot",        "geneplot",                  "#66a61e", "-"),
    ("transvar",        "TransVar (span-only)",      "#7570b3", "-"),
    ("rest",            "Ensembl REST API",          "#e7298a", "-"),
    ("uniprot",         "UniProt Proteins API",      "#a6761d", "-"),
]


def main() -> None:
    df = pd.read_csv(TABLES / "scaling_all_tools.tsv", sep="\t")
    lap = df[(df["profile"] == "laptop_16g") & (df["ok"] == 1)].copy()

    FIGURES_MAIN.mkdir(parents=True, exist_ok=True)
    FIGURES_SUPP.mkdir(parents=True, exist_ok=True)

    # -------------------------------------------------------------------------
    # Main Fig 1A: Wall time (s) vs. N (log-log)
    # -------------------------------------------------------------------------
    fig1, ax1 = plt.subplots(figsize=(6.4, 4.8))
    for tool_key, label, color, ls in TOOLS:
        s = lap[lap["tool"] == tool_key].sort_values("n")
        if s.empty:
            continue
        lw = 2.4 if tool_key == "fastCDS" else 2.0
        z = 4 if tool_key == "fastCDS" else 3
        ax1.loglog(
            s["n"], s["wall_s"],
            color=color, linestyle=ls, linewidth=lw,
            marker="o", markersize=6.5,
            markerfacecolor=color, markeredgecolor="none", markeredgewidth=0,
            label=label, zorder=z,
        )

    ax1.set_title("Wall time vs. number of queries (Laptop: 4 CPUs, 16 GB RAM)")
    ax1.set_xlabel("Number of queries (N)")
    ax1.set_ylabel("Wall time (seconds)")
    ax1.grid(True, which="both", alpha=0.22, linewidth=0.6)
    handles, labels = ax1.get_legend_handles_labels()
    fig1.legend(
        handles, labels,
        loc="lower center", bbox_to_anchor=(0.5, -0.18),
        ncol=2, frameon=False, fontsize=8.8, handlelength=2.4,
    )
    for ext in ("pdf", "png"):
        fig1.savefig(FIGURES_MAIN / f"Fig1A_wall_time_scaling.{ext}", dpi=300)
    plt.close(fig1)
    print(f"Saved {FIGURES_MAIN / 'Fig1A_wall_time_scaling.{pdf,png}'}")

    # -------------------------------------------------------------------------
    # Supplementary Fig S2: Peak RAM (GB) vs. N (semi-log x)
    # -------------------------------------------------------------------------
    fig2, ax2 = plt.subplots(figsize=(6.4, 4.8))
    for tool_key, label, color, ls in TOOLS:
        s = lap[lap["tool"] == tool_key].sort_values("n")
        if s.empty:
            continue
        lw = 2.4 if tool_key == "fastCDS" else 2.0
        z = 4 if tool_key == "fastCDS" else 3
        ax2.plot(
            s["n"], s["peak_rss_mb"] / 1024.0,
            color=color, linestyle=ls, linewidth=lw,
            marker="o", markersize=6.5,
            markerfacecolor=color, markeredgecolor="none", markeredgewidth=0,
            label=label, zorder=z,
        )

    ax2.set_xscale("log")
    ax2.set_title("Peak RAM vs. number of queries (Laptop: 4 CPUs, 16 GB RAM)")
    ax2.set_xlabel("Number of queries (N)")
    ax2.set_ylabel("Peak RAM (GB)")
    ax2.set_ylim(0, 1.8)
    ax2.grid(True, which="both", alpha=0.22, linewidth=0.6)
    handles2, labels2 = ax2.get_legend_handles_labels()
    fig2.legend(
        handles2, labels2,
        loc="lower center", bbox_to_anchor=(0.5, -0.18),
        ncol=2, frameon=False, fontsize=8.8, handlelength=2.4,
    )
    for ext in ("pdf", "png"):
        fig2.savefig(FIGURES_SUPP / f"FigS2_peak_ram_scaling.{ext}", dpi=300)
    plt.close(fig2)
    print(f"Saved {FIGURES_SUPP / 'FigS2_peak_ram_scaling.{pdf,png}'}")


if __name__ == "__main__":
    main()
