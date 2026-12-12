#!/usr/bin/env python3
"""Aggregate Laptop (4 CPUs, 16 GB) and HPC (16 CPUs, 64 GB) speed & memory
results into tidy tables and publication-ready figures.

Outputs:
  tables/scaling_all_tools.tsv
  tables/summary_table_speed_memory.tsv
  tables/fastcds_threads_batch_grid.tsv
  tables/fastcds_4modes_laptop_vs_hpc.tsv
  tables/mean_speed_ram_across_N.tsv
  figures/supp/FigS2_threads_batch_scaling.{png,pdf}
  figures/supp/FigS2_speed_and_ram_boxplots.{png,pdf}
"""

from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
RESULTS = ROOT / "results"
TABLES = ROOT / "tables"
FIGURES_SUPP = ROOT / "figures" / "supp"

plt.rcParams.update({
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "axes.titlesize": 11.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 10,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 300,
    "savefig.bbox": "tight",
})

TOOL_STYLE = {
    "fastCDS_mt":            ("fastCDS map (multi-thread)",                "#084594", "o", "-"),
    "fastCDS":               ("fastCDS map (1 thread)",                    "#2171b5", "o", "--"),
    "fastCDS_internal":      ("fastCDS map + validate (internal)",         "#4292c6", "s", "-"),
    "fastCDS_bam":           ("fastCDS map + validate (BAM, no patches)",  "#6baed6", "^", "-"),
    "fastCDS_bamplacements": ("fastCDS map + validate (BAM + patches)",    "#08519c", "D", ":"),
    "genomicfeatures":       ("GenomicFeatures (GRanges)",                 "#238b45", "s", "-"),
    "ensembldb":             ("ensembldb (Ensembl 113)",                   "#d95f0e", "^", "-"),
    "geneplot":              ("geneplot",                                  "#66a61e", "D", "-"),
    "transvar":              ("TransVar (span-only)",                      "#7570b3", "v", "-"),
    "rest":                  ("Ensembl REST API",                          "#e7298a", "P", ":"),
    "uniprot":               ("UniProt Proteins API",                      "#a6761d", "X", ":"),
}

# Reference query count for headline throughput / RAM comparison table
REF_N = {
    "fastCDS_mt":            1000000,
    "fastCDS":               10000,
    "fastCDS_internal":      10000,
    "fastCDS_bam":           10000,
    "fastCDS_bamplacements": 10000,
    "genomicfeatures":       10000,
    "ensembldb":             10000,
    "geneplot":              1000,
    "transvar":              1000,
    "rest":                  1000,
    "uniprot":               100,
}


def save_fig(fig: plt.Figure, stem: str, out_dir: Path = FIGURES_SUPP) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_dir / f"{stem}.png", dpi=300)
    fig.savefig(out_dir / f"{stem}.pdf")
    plt.close(fig)
    print(f"Saved {out_dir / stem}.{{png,pdf}}")


def load_scaling() -> pd.DataFrame:
    files = [
        RESULTS / "laptop_fastcds.tsv",
        RESULTS / "laptop_fastcds_mt.tsv",
        RESULTS / "laptop_fastcds_validate.tsv",
        RESULTS / "laptop_local_tools.tsv",
        RESULTS / "laptop_ensembldb.tsv",
        RESULTS / "laptop_rest.tsv",
        RESULTS / "laptop_uniprot.tsv",
        RESULTS / "hpc_fastcds.tsv",
        RESULTS / "hpc_fastcds_mt.tsv",
        RESULTS / "hpc_fastcds_validate.tsv",
        RESULTS / "hpc_local_tools.tsv",
        RESULTS / "hpc_ensembldb.tsv",
        RESULTS / "hpc_rest.tsv",
        RESULTS / "hpc_uniprot.tsv",
    ]
    dfs = [pd.read_csv(p, sep="\t") for p in files if p.exists() and p.stat().st_size > 0]
    if not dfs:
        raise SystemExit("No scaling TSV files found in results/")
    df = pd.concat(dfs, ignore_index=True)
    df = df.drop_duplicates(subset=["profile", "tool", "threads", "n"], keep="last")
    df = df.sort_values(["profile", "tool", "n"]).reset_index(drop=True)
    return df


def load_grid() -> pd.DataFrame:
    files = [RESULTS / "laptop_grid.tsv", RESULTS / "hpc_grid.tsv"]
    dfs = [pd.read_csv(p, sep="\t") for p in files if p.exists() and p.stat().st_size > 0]
    if not dfs:
        return pd.DataFrame()
    return pd.concat(dfs, ignore_index=True).sort_values(["profile", "batch_size", "threads"]).reset_index(drop=True)


def load_modes() -> pd.DataFrame:
    files = [RESULTS / "laptop_modes20k.tsv", RESULTS / "hpc_modes20k.tsv"]
    dfs = [pd.read_csv(p, sep="\t") for p in files if p.exists() and p.stat().st_size > 0]
    if not dfs:
        return pd.DataFrame()
    return pd.concat(dfs, ignore_index=True)


def build_summary_table(df: pd.DataFrame) -> pd.DataFrame:
    rows = []
    order = [
        "fastCDS_mt", "fastCDS",
        "fastCDS_internal", "fastCDS_bam", "fastCDS_bamplacements",
        "genomicfeatures", "transvar", "geneplot", "ensembldb", "rest", "uniprot",
    ]
    for tool in order:
        label = TOOL_STYLE[tool][0]
        target_n = REF_N[tool]
        row = {"tool": tool, "label": label, "ref_n": target_n}
        for prof, pfx in [("laptop_16g", "laptop"), ("hpc_normal", "hpc")]:
            sub = df[(df["profile"] == prof) & (df["tool"] == tool) & (df["ok"] == 1)]
            hit = sub[sub["n"] == target_n]
            if hit.empty and not sub.empty:
                hit = sub.sort_values("n").tail(1)
            if not hit.empty:
                r = hit.iloc[0]
                row[f"{pfx}_n"] = int(r["n"])
                row[f"{pfx}_threads"] = int(r["threads"])
                row[f"{pfx}_wall_s"] = round(float(r["wall_s"]), 2)
                row[f"{pfx}_qps"] = round(float(r["queries_per_s"]), 2)
                row[f"{pfx}_rss_mb"] = round(float(r["peak_rss_mb"]), 1)
            else:
                row[f"{pfx}_n"] = 0
                row[f"{pfx}_threads"] = 0
                row[f"{pfx}_wall_s"] = np.nan
                row[f"{pfx}_qps"] = np.nan
                row[f"{pfx}_rss_mb"] = np.nan
        rows.append(row)
    return pd.DataFrame(rows)


def make_fig1_scaling(df: pd.DataFrame) -> None:
    """Two-panel scaling figure: Runtime vs N (log-log) and Peak RAM vs N (Laptop vs HPC)."""
    fig, axes = plt.subplots(2, 2, figsize=(13.2, 8.6), sharex="col")

    profiles = [
        ("laptop_16g", "Laptop profile (4 CPUs, 16 GB RAM)", 16.0),
        ("hpc_normal", "Standard HPC job (16 CPUs, 64 GB RAM)", 64.0),
    ]
    tool_order = [
        "fastCDS_mt", "fastCDS",
        "fastCDS_internal", "fastCDS_bam", "fastCDS_bamplacements",
        "genomicfeatures", "geneplot", "transvar", "ensembldb", "rest", "uniprot",
    ]

    for col_idx, (prof, title, ram_cap_gb) in enumerate(profiles):
        ax_t = axes[0, col_idx]
        ax_m = axes[1, col_idx]
        sub_p = df[(df["profile"] == prof) & (df["ok"] == 1)]

        for tool in tool_order:
            s = sub_p[sub_p["tool"] == tool].sort_values("n")
            if s.empty:
                continue
            lbl, color, marker, ls = TOOL_STYLE[tool]
            if tool == "fastCDS_mt":
                th = int(s["threads"].iloc[0])
                lbl = f"fastCDS ({th} threads)"
            ax_t.loglog(s["n"], s["wall_s"], marker=marker, color=color, linestyle=ls,
                        linewidth=2.0, markersize=6.5, label=lbl)
            ax_m.plot(s["n"], s["peak_rss_mb"] / 1024.0, marker=marker, color=color, linestyle=ls,
                      linewidth=2.0, markersize=6.5, label=lbl)

        ax_t.set_title(f"{title}\nWall time vs. number of queries")
        ax_t.grid(True, which="both", alpha=0.25)
        if col_idx == 0:
            ax_t.set_ylabel("Wall time (seconds, log scale)")

        ax_m.set_xscale("log")
        ax_m.set_title("Peak RAM vs. number of queries (all < 3.5 GB; laptop limit = 16 GB)")
        ax_m.set_xlabel("Number of queries (N)")
        if col_idx == 0:
            ax_m.set_ylabel("Peak RAM (GB)")
        ax_m.set_ylim(0, max(3.5, (sub_p["peak_rss_mb"].max() / 1024.0) * 1.18 if not sub_p.empty else 3.6))
        ax_m.grid(True, which="both", alpha=0.25)

    # Share y-limits across columns for clean direct visual comparison
    y0_lo = min(axes[0, 0].get_ylim()[0], axes[0, 1].get_ylim()[0])
    y0_hi = max(axes[0, 0].get_ylim()[1], axes[0, 1].get_ylim()[1])
    axes[0, 0].set_ylim(y0_lo, y0_hi)
    axes[0, 1].set_ylim(y0_lo, y0_hi)

    y1_hi = max(axes[1, 0].get_ylim()[1], axes[1, 1].get_ylim()[1])
    axes[1, 0].set_ylim(0, y1_hi)
    axes[1, 1].set_ylim(0, y1_hi)

    # Single clean legend below the 2x2 grid (zero overlap with data)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    labels = [l.replace("fastCDS (4 threads)", "fastCDS map (4T Laptop / 16T HPC)") for l in labels]
    fig.legend(handles, labels, loc="lower center", bbox_to_anchor=(0.5, -0.09),
               ncol=3, frameon=False, fontsize=8.8)
    fig.tight_layout()
    save_fig(fig, "fig1_scaling_speed_and_ram")


def make_fig2_bars(summary: pd.DataFrame) -> None:
    """Side-by-side Laptop vs HPC throughput (queries/s) and Peak RAM (MB) bar charts."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 6.8), sharey=True)

    df_plot = summary.iloc[::-1].reset_index(drop=True)
    y = np.arange(len(df_plot))
    h = 0.36

    labels = [
        f"{r['label']}\n(N={int(r['ref_n']):,})" for _, r in df_plot.iterrows()
    ]

    lap_qps = df_plot["laptop_qps"].fillna(0).values
    hpc_qps = df_plot["hpc_qps"].fillna(0).values
    ax1.barh(y + h / 2, hpc_qps, height=h, color="#2171b5", label="HPC job (16 CPUs, 64 GB)")
    ax1.barh(y - h / 2, lap_qps, height=h, color="#74c476", label="Laptop (4 CPUs, 16 GB)")
    ax1.set_xscale("log")
    ax1.set_yticks(y)
    ax1.set_yticklabels(labels, fontsize=9.2)
    ax1.set_xlabel("Throughput (queries / second, log scale)")
    ax1.set_title("A. Speed: Laptop vs. HPC")
    ax1.grid(True, axis="x", which="both", alpha=0.25)
    for i, (lv, hv) in enumerate(zip(lap_qps, hpc_qps)):
        if hv > 0:
            ax1.text(hv * 1.15, i + h / 2, f"{hv:,.1f}" if hv < 100 else f"{hv:,.0f}", va="center", fontsize=8.0)
        if lv > 0:
            ax1.text(lv * 1.15, i - h / 2, f"{lv:,.1f}" if lv < 100 else f"{lv:,.0f}", va="center", fontsize=8.0)
    ax1.set_xlim(right=max(max(hpc_qps, default=1), max(lap_qps, default=1)) * 6)
    ax1.legend(frameon=False, loc="lower right", fontsize=8.8)

    lap_rss = df_plot["laptop_rss_mb"].fillna(0).values
    hpc_rss = df_plot["hpc_rss_mb"].fillna(0).values
    ax2.barh(y + h / 2, hpc_rss, height=h, color="#2171b5", label="HPC job (16 CPUs, 64 GB)")
    ax2.barh(y - h / 2, lap_rss, height=h, color="#74c476", label="Laptop (4 CPUs, 16 GB)")
    ax2.set_xlabel("Peak RAM (MB)")
    ax2.set_title("B. Peak Memory: Laptop vs. HPC")
    ax2.grid(True, axis="x", alpha=0.25)
    for i, (lv, hv) in enumerate(zip(lap_rss, hpc_rss)):
        if hv > 0:
            ax2.text(hv + 25, i + h / 2, f"{hv:,.0f} MB", va="center", fontsize=8.0)
        if lv > 0:
            ax2.text(lv + 25, i - h / 2, f"{lv:,.0f} MB", va="center", fontsize=8.0)
    ax2.set_xlim(0, max(max(hpc_rss, default=1), max(lap_rss, default=1)) * 1.28)

    fig.suptitle("Protein-to-Genome Mapping Speed and Peak RAM: Laptop (16 GB) vs. Standard HPC Job (64 GB)",
                 fontsize=12, fontweight="bold", y=1.01)
    fig.tight_layout()
    save_fig(fig, "fig2_laptop_vs_hpc_comparison")


def make_fig3_grid(grid: pd.DataFrame) -> None:
    """fastCDS at N = 1,000,000 queries: --threads x --batch-size on Laptop (16 GB) vs HPC (64 GB)."""
    if grid.empty:
        return
    fig, axes = plt.subplots(2, 2, figsize=(12.6, 8.2))
    batch_order = ["one-shot", "100,000", "50,000", "10,000"]
    batch_colors = {
        "one-shot": "#b2182b",
        "100,000":  "#7570b3",
        "50,000":   "#2171b5",
        "10,000":   "#238b45",
    }

    for col_idx, (prof, title) in enumerate([
        ("laptop_16g", "Laptop (4 CPUs, 16 GB RAM)"),
        ("hpc_normal", "Standard HPC job (16 CPUs, 64 GB RAM)"),
    ]):
        sub = grid[grid["profile"] == prof]
        ax_t = axes[0, col_idx]
        ax_m = axes[1, col_idx]
        threads_all = sorted(sub["threads"].unique())

        for blab in batch_order:
            s_ok = sub[(sub["batch_label"] == blab) & (sub["ok"] == 1)].sort_values("threads")
            s_fail = sub[(sub["batch_label"] == blab) & (sub["ok"] == 0)].sort_values("threads")
            col = batch_colors[blab]
            if not s_ok.empty:
                ax_t.plot(s_ok["threads"], s_ok["wall_s"], "o-", color=col, linewidth=2.0, markersize=6.5, label=f"batch = {blab}")
                ax_m.plot(s_ok["threads"], s_ok["peak_rss_mb"] / 1024.0, "o-", color=col, linewidth=2.0, markersize=6.5, label=f"batch = {blab}")
            if not s_fail.empty:
                ax_m.scatter(s_fail["threads"], [16.0] * len(s_fail), marker="x", s=80, color=col, zorder=5,
                             label=f"batch = {blab} (OOM >16 GB)")

        ax_t.set_title(f"{title}\nRuntime for 1,000,000 queries")
        ax_t.set_xticks(threads_all)
        ax_t.set_xlabel("Threads (--threads)")
        if col_idx == 0:
            ax_t.set_ylabel("Wall time (seconds)")
        ax_t.grid(True, alpha=0.25)
        ax_t.legend(frameon=False, fontsize=8.5)

        ax_m.axhline(16.0, color="#b2182b", linestyle="--", linewidth=1.2, alpha=0.8, label="16 GB laptop limit")
        ax_m.set_title("Peak RAM for 1,000,000 queries")
        ax_m.set_xticks(threads_all)
        ax_m.set_xlabel("Threads (--threads)")
        if col_idx == 0:
            ax_m.set_ylabel("Peak RAM (GB)")
        ax_m.set_ylim(0, max(18.0, (sub[sub["ok"] == 1]["peak_rss_mb"].max() / 1024.0) * 1.15 if not sub[sub["ok"] == 1].empty else 18.0))
        ax_m.grid(True, alpha=0.25)
        ax_m.legend(frameon=False, fontsize=8.4, loc="center right")

    # Match wall-time y-axis across Laptop & HPC panels
    t_lo = min(axes[0, 0].get_ylim()[0], axes[0, 1].get_ylim()[0])
    t_hi = max(axes[0, 0].get_ylim()[1], axes[0, 1].get_ylim()[1])
    axes[0, 0].set_ylim(t_lo, t_hi)
    axes[0, 1].set_ylim(t_lo, t_hi)

    fig.suptitle("fastCDS Scaling and Memory Control at 1,000,000 Queries: Laptop (16 GB) vs. HPC (64 GB)",
                 fontsize=12, fontweight="bold", y=1.01)
    fig.tight_layout()
    save_fig(fig, "FigS2_threads_batch_scaling", FIGURES_SUPP)


def make_fig4_modes(modes: pd.DataFrame) -> None:
    """fastCDS 4 accuracy modes on the 20,649 GRCh38 discordant tiles: Laptop vs HPC."""
    if modes.empty:
        return
    order = ["fastCDS Map", "fastCDS Internal", "fastCDS BAM", "fastCDS BAM + patches"]
    pretty = [
        "fastCDS map",
        "fastCDS map +\nvalidate (internal)",
        "fastCDS map +\nvalidate (BAM,\nno patches)",
        "fastCDS map +\nvalidate (BAM\n+ patches)",
    ]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 5.0))

    x = np.arange(len(order))
    w = 0.36

    lap = modes[modes["profile"] == "laptop_16g"].set_index("mode")
    hpc = modes[modes["profile"] == "hpc_normal"].set_index("mode")

    lap_t = [float(lap.loc[m, "wall_s"]) if m in lap.index else 0.0 for m in order]
    hpc_t = [float(hpc.loc[m, "wall_s"]) if m in hpc.index else 0.0 for m in order]
    lap_m = [float(lap.loc[m, "peak_rss_mb"]) if m in lap.index else 0.0 for m in order]
    hpc_m = [float(hpc.loc[m, "peak_rss_mb"]) if m in hpc.index else 0.0 for m in order]

    b1 = ax1.bar(x - w / 2, lap_t, width=w, color="#74c476", edgecolor="#333", lw=0.5, label="Laptop (4 CPUs, 16 GB)")
    b2 = ax1.bar(x + w / 2, hpc_t, width=w, color="#2171b5", edgecolor="#333", lw=0.5, label="HPC (16 CPUs, 64 GB)")
    for b in list(b1) + list(b2):
        v = b.get_height()
        ax1.text(b.get_x() + b.get_width() / 2, v + max(max(lap_t), max(hpc_t)) * 0.02,
                 f"{v:.1f}s", ha="center", va="bottom", fontsize=8.2)
    ax1.set_xticks(x)
    ax1.set_xticklabels(pretty, fontsize=8.8)
    ax1.set_ylabel("Wall time (seconds)")
    ax1.set_ylim(0, max(max(lap_t), max(hpc_t)) * 1.22)
    ax1.set_title("A. Runtime on 20,649 GRCh38 discordant tiles")
    ax1.legend(frameon=False, fontsize=8.8)

    b3 = ax2.bar(x - w / 2, lap_m, width=w, color="#74c476", edgecolor="#333", lw=0.5, label="Laptop (4 CPUs, 16 GB)")
    b4 = ax2.bar(x + w / 2, hpc_m, width=w, color="#2171b5", edgecolor="#333", lw=0.5, label="HPC (16 CPUs, 64 GB)")
    for b in list(b3) + list(b4):
        v = b.get_height()
        ax2.text(b.get_x() + b.get_width() / 2, v + 18, f"{v:.0f}", ha="center", va="bottom", fontsize=8.0)
    ax2.set_xticks(x)
    ax2.set_xticklabels(pretty, fontsize=8.8)
    ax2.set_ylabel("Peak RAM (MB)")
    ax2.set_ylim(0, max(max(lap_m), max(hpc_m)) * 1.24)
    ax2.set_title("B. Peak RAM (all modes < 1 GB; <6% of 16 GB laptop)")
    ax2.legend(frameon=False, fontsize=8.8)

    fig.suptitle("fastCDS Modes on GRCh38 Discordant Tiles: Laptop (16 GB) vs. HPC (64 GB)",
                 fontsize=12, fontweight="bold", y=1.01)
    fig.tight_layout()
    save_fig(fig, "fig4_fastcds_4modes_20k_laptop_vs_hpc")


def make_fig5_boxplots(scaling: pd.DataFrame) -> None:
    """Two-panel horizontal boxplots for Laptop profile (4 CPUs, 16 GB RAM)
    from all measured N points per tool: Speed (queries/s) and Peak RAM (MB).
    Red diamond marks the mean across measured N points.
    """
    df = scaling[(scaling["ok"] == 1) & (scaling["profile"] == "laptop_16g")].copy()
    if df.empty:
        return

    tool_order = [
        "fastCDS_mt", "fastCDS",
        "fastCDS_internal", "fastCDS_bam", "fastCDS_bamplacements",
        "transvar", "geneplot", "genomicfeatures", "ensembldb", "rest", "uniprot",
    ]
    active = [t for t in tool_order if t in set(df["tool"])]
    active = list(reversed(active))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 6.2), sharey=True)
    y_base = np.arange(len(active))
    box_w = 0.52

    # Distinct clean group colors (fastCDS blues, local greens/purples, R/API oranges/pinks)
    labels = []
    for t in active:
        sub_t = df[df["tool"] == t]
        ns = sorted(sub_t["n"].unique())
        n_txt = f"N={ns[0]:,}..{ns[-1]:,}" if len(ns) > 1 else f"N={ns[0]:,}"
        lbl = TOOL_STYLE[t][0].replace("(multi-thread)", "(4 threads)")
        labels.append(f"{lbl}\n({n_txt})")

    for i, t in enumerate(active):
        s = df[df["tool"] == t].sort_values("n")
        if s.empty:
            continue
        qps_vals = s["queries_per_s"].values
        rss_vals = s["peak_rss_mb"].values
        col = TOOL_STYLE[t][1]

        # Panel A: Speed boxplot + individual N points + mean diamond
        if len(qps_vals) >= 2:
            bp1 = ax1.boxplot(
                [qps_vals], positions=[i], vert=False, widths=box_w,
                patch_artist=True, showfliers=False,
                medianprops={"color": "#111111", "linewidth": 1.8},
                whiskerprops={"color": "#444444", "linewidth": 1.1},
                capprops={"color": "#444444", "linewidth": 1.1},
            )
            bp1["boxes"][0].set_facecolor(col)
            bp1["boxes"][0].set_alpha(0.65)
            bp1["boxes"][0].set_edgecolor("#222222")
        ax1.scatter(qps_vals, np.full_like(qps_vals, i, dtype=float),
                    color="#111111", s=22, alpha=0.8, zorder=4)
        mean_q = float(np.mean(qps_vals))
        ax1.scatter([mean_q], [i], marker="D", color="#d73027", edgecolor="white",
                    linewidth=0.5, s=42, zorder=5)
        ax1.text(max(qps_vals) * 1.22, i,
                 f"{mean_q:,.1f}" if mean_q < 100 else f"{mean_q:,.0f}",
                 va="center", ha="left", fontsize=8.6, fontweight="bold", color="#222222")

        # Panel B: Peak RAM boxplot + individual N points + mean diamond
        if len(rss_vals) >= 2:
            bp2 = ax2.boxplot(
                [rss_vals], positions=[i], vert=False, widths=box_w,
                patch_artist=True, showfliers=False,
                medianprops={"color": "#111111", "linewidth": 1.8},
                whiskerprops={"color": "#444444", "linewidth": 1.1},
                capprops={"color": "#444444", "linewidth": 1.1},
            )
            bp2["boxes"][0].set_facecolor(col)
            bp2["boxes"][0].set_alpha(0.65)
            bp2["boxes"][0].set_edgecolor("#222222")
        ax2.scatter(rss_vals, np.full_like(rss_vals, i, dtype=float),
                    color="#111111", s=22, alpha=0.8, zorder=4)
        mean_r = float(np.mean(rss_vals))
        ax2.scatter([mean_r], [i], marker="D", color="#d73027", edgecolor="white",
                    linewidth=0.5, s=42, zorder=5)
        ax2.text(max(rss_vals) + 55, i, f"{mean_r:,.0f} MB",
                 va="center", ha="left", fontsize=8.6, fontweight="bold", color="#222222")

    ax1.set_xscale("log")
    ax1.set_yticks(y_base)
    ax1.set_yticklabels(labels, fontsize=9.2)
    ax1.set_xlabel("Speed (queries / second, log scale)")
    ax1.set_title("A. Speed across measured query sizes (label = mean)")
    ax1.grid(True, axis="x", which="both", alpha=0.25)
    ax1.set_xlim(right=df["queries_per_s"].max() * 6.0)

    ax2.set_xlabel("Peak RAM (MB)")
    ax2.set_title("B. Peak RAM across measured query sizes (label = mean)")
    ax2.grid(True, axis="x", alpha=0.25)
    ax2.set_xlim(0, df["peak_rss_mb"].max() * 1.26)

    from matplotlib.lines import Line2D
    leg_elems = [
        Line2D([0], [0], marker="o", color="w", markerfacecolor="#111111", markersize=6, label="Measured N points"),
        Line2D([0], [0], color="#111111", linewidth=1.8, label="Median"),
        Line2D([0], [0], marker="D", color="w", markerfacecolor="#d73027", markersize=7, label="Mean across measured N"),
    ]
    fig.legend(handles=leg_elems, loc="lower center", bbox_to_anchor=(0.5, -0.045),
               ncol=3, frameon=False, fontsize=9.3)
    fig.suptitle("Speed and Peak RAM — Laptop-Constrained Profile (4 CPUs, 16 GB RAM)",
                 fontsize=12.2, fontweight="bold", y=0.995)
    fig.tight_layout()
    save_fig(fig, "FigS2_speed_and_ram_boxplots", FIGURES_SUPP)


def main() -> None:
    TABLES.mkdir(parents=True, exist_ok=True)
    FIGURES_SUPP.mkdir(parents=True, exist_ok=True)

    scaling = load_scaling()
    scaling.to_csv(TABLES / "scaling_all_tools.tsv", sep="\t", index=False)

    summary = build_summary_table(scaling)
    summary.to_csv(TABLES / "summary_table_speed_memory.tsv", sep="\t", index=False)

    grid = load_grid()
    if not grid.empty:
        grid.to_csv(TABLES / "fastcds_threads_batch_grid.tsv", sep="\t", index=False)

    modes = load_modes()
    if not modes.empty:
        modes.to_csv(TABLES / "fastcds_4modes_laptop_vs_hpc.tsv", sep="\t", index=False)

    # Summary of mean / median speed and RAM across all measured N points per tool & profile
    ok_sc = scaling[scaling["ok"] == 1].copy()
    mean_sum = (
        ok_sc.groupby(["profile", "tool"], as_index=False)
        .agg(
            n_points=("n", "count"),
            n_min=("n", "min"),
            n_max=("n", "max"),
            qps_mean=("queries_per_s", "mean"),
            qps_median=("queries_per_s", "median"),
            qps_max=("queries_per_s", "max"),
            rss_mean_mb=("peak_rss_mb", "mean"),
            rss_median_mb=("peak_rss_mb", "median"),
            rss_max_mb=("peak_rss_mb", "max"),
        )
    )
    mean_sum["label"] = mean_sum["tool"].map(lambda k: TOOL_STYLE[k][0] if k in TOOL_STYLE else k)
    mean_sum.to_csv(TABLES / "mean_speed_ram_across_N.tsv", sep="\t", index=False)

    print("\n=== Speed & Peak RAM Summary (Laptop 16 GB vs HPC 64 GB) ===")
    print(summary.to_string(index=False))

    make_fig3_grid(grid)
    make_fig5_boxplots(scaling)


if __name__ == "__main__":
    main()
