#!/usr/bin/env python3
"""Aggregate Laptop (4 CPUs, 16 GB) and HPC (16 CPUs, 64 GB) speed & memory
results into tidy tables and publication-ready figures.

Outputs:
  tables/scaling_all_tools.tsv
  tables/summary_table_speed_memory.tsv
  tables/fastcds_threads_batch_grid.tsv
  tables/fastcds_4modes_laptop_vs_hpc.tsv
  tables/mean_speed_ram_across_N.tsv
  figures/supp/FigS3_threads_batch_scaling.{png,pdf}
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


def make_figs3_grid(grid: pd.DataFrame) -> None:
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
    save_fig(fig, "FigS3_threads_batch_scaling", FIGURES_SUPP)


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

    make_figs3_grid(grid)


if __name__ == "__main__":
    main()
