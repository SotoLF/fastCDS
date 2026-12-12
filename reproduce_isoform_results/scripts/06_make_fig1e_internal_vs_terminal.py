#!/usr/bin/env python3
"""Generate a compact, Illustrator-editable 2-column Fig 1E comparing
Internal vs. Terminal exons carrying cleanly skipped single-exon domains,
displaying the same number of top Pfam clans (equal width & equal height)
in both panels.

Outputs (TrueType editable PDF + 300 dpi PNG):
  figures/main/Fig1E_internal_vs_terminal.pdf
  figures/main/Fig1E_internal_vs_terminal.png
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

SCRIPT_DIR = Path(__file__).resolve().parent
ROOT = SCRIPT_DIR.parent
sys.path.insert(0, str(SCRIPT_DIR))
import importlib
m04 = importlib.import_module("04_make_figures")

plt.rcParams.update({
    "pdf.fonttype": 42,      # Single editable text objects in Adobe Illustrator
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "figure.dpi": 300,
    "savefig.bbox": "tight",
})

CMOD = {0: "#2166AC", 1: "#C2A5CF", 2: "#6A2E8F"}


def modcomp(mod3: pd.Series) -> pd.Series:
    return mod3.value_counts(normalize=True).reindex([0, 1, 2]).fillna(0.0)


def clan_table(sub: pd.DataFrame, min_n: int = 5) -> pd.DataFrame:
    sub_named = sub[sub.clan_name.fillna("") != ""]
    c = sub_named.groupby("clan_name").mod3.value_counts(normalize=True).unstack(fill_value=0)
    for k in (0, 1, 2):
        if k not in c:
            c[k] = 0.0
    c = c[[0, 1, 2]]
    c["n"] = sub_named.groupby("clan_name").size()
    return c[c.n >= min_n]


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--top-n", type=int, default=15, help="Number of top clans shown in each panel (default 15)")
    ap.add_argument("--min-n", type=int, default=5, help="Minimum exons per clan (default 5)")
    args = ap.parse_args()

    clans_meta = pd.read_csv(
        ROOT / "data" / "Pfam-A.clans.tsv", sep="\t", header=None,
        names=["pfam_id", "clan_acc", "clan_name", "pfam_name", "desc"],
    )
    pfam_to_name = dict(zip(clans_meta["pfam_id"], clans_meta["pfam_name"].fillna(clans_meta["pfam_id"])))

    _, dom = m04.build_per_domain(
        ROOT / "tables" / "domain_isoform_master.tsv",
        ROOT / "tables" / "domain_genomic_intervals.tsv",
    )
    dom["clan_name"] = dom["clan_name"].map(lambda x: pfam_to_name.get(x, x))
    ex = m04.load_matched_cds_exons(ROOT / "data" / "Homo_sapiens.GRCh38.115.gtf.gz", complete_cds_only=True)

    gi = pd.read_csv(ROOT / "tables" / "domain_genomic_intervals.tsv", sep="\t").rename(
        columns={"source_protein_id": "protein_id"}
    )
    gi["mid"] = (gi.genomic_start + gi.genomic_end) / 2
    exsub = ex[ex.protein_id.isin(gi.protein_id.unique())][
        ["protein_id", "start", "end", "is_terminal", "mod3"]
    ]
    hit = gi[["domain_id", "protein_id", "mid"]].merge(exsub, on="protein_id")
    hit = hit[(hit.mid >= hit.start) & (hit.mid <= hit.end)].copy()
    hit["exon_key"] = hit.protein_id + ":" + hit.start.astype(str) + "-" + hit.end.astype(str)
    hit = hit.merge(dom[["domain_id", "clan_name", "single_exon", "excision_frac"]], on="domain_id", how="left")
    skc = hit[(hit.single_exon) & (hit.excision_frac >= 0.8)].drop_duplicates(["clan_name", "exon_key"])

    panels = [
        ("internal", "Internal exons", skc[~skc.is_terminal], ex[~ex.is_terminal]),
        ("terminal", "Terminal exons", skc[skc.is_terminal], ex[ex.is_terminal]),
    ]

    fig = plt.figure(figsize=(10.2, 5.6), constrained_layout=True)
    gs = fig.add_gridspec(2, 2, height_ratios=[0.22, 1.0], wspace=0.14)

    def stack(ax, y, c0, c1, c2, h=0.72):
        ax.barh(y, c0, height=h, color=CMOD[0], edgecolor="none")
        ax.barh(y, c1, left=c0, height=h, color=CMOD[1], edgecolor="none")
        ax.barh(y, c2, left=c0 + c1, height=h, color=CMOD[2], edgecolor="none")

    for col, (key, title, sub, bgex) in enumerate(panels):
        axt = fig.add_subplot(gs[0, col])
        axh = fig.add_subplot(gs[1, col], sharex=axt)

        ct = clan_table(sub, min_n=args.min_n)
        # Pick top N most abundant clans (most representative biologically), then rank by in-frame %
        cl = ct.sort_values("n", ascending=False).head(args.top_n).sort_values(0, ascending=False)

        aggr = modcomp(sub.mod3)
        bg = modcomp(bgex.mod3)
        a = int((sub.mod3 == 0).sum())
        b = len(sub) - a
        c = int((bgex.mod3 == 0).sum())
        d = len(bgex) - c
        orr, pval = fisher_exact([[a, b], [c, d]])

        # Top aggregate summary
        stack(axt, 1, aggr[0], aggr[1], aggr[2], h=0.68)
        stack(axt, 0, bg[0], bg[1], bg[2], h=0.68)
        axt.axvline(1 / 3, ls=":", color="#222222", lw=1.0)
        for yy, comp in [(1, aggr), (0, bg)]:
            axt.text(comp[0] / 2, yy, f"{comp[0]*100:.0f}%",
                     ha="center", va="center", color="white", fontweight="bold", fontsize=9.0)
        axt.set_yticks([0, 1])
        axt.set_yticklabels(["Background", "Skipped"] if col == 0 else ["", ""], fontsize=8.8)
        axt.set_xlim(0, 1)
        axt.set_ylim(-0.55, 1.55)
        axt.tick_params(labelbottom=False, length=0)
        axt.set_title(f"{title} (OR = {orr:.2f})", fontsize=10.8, fontweight="bold", pad=6)
        for sp in ("top", "right"):
            axt.spines[sp].set_visible(False)

        # Bottom top-N clans
        y = np.arange(len(cl))
        stack(axh, y, cl[0].values, cl[1].values, cl[2].values, h=0.72)
        axh.axvline(1 / 3, ls=":", color="#222222", lw=1.0)
        axh.set_ylim(-0.5, len(cl) - 0.5)
        axh.invert_yaxis()
        axh.set_xlim(0, 1)
        axh.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
        axh.set_xticklabels(["0%", "25%", "50%", "75%", "100%"], fontsize=8.5)
        axh.set_yticks(y)
        axh.set_yticklabels([f"{nm} ({int(n)})" for nm, n in zip(cl.index, cl["n"])], fontsize=8.5)
        axh.tick_params(axis="y", length=0)
        axh.set_xlabel("Exon proportion", fontsize=9.5)
        if col == 0:
            axh.set_ylabel(f"Top {len(cl)} Pfam clans", fontsize=9.5)
        for sp in ("top", "right"):
            axh.spines[sp].set_visible(False)

    fig.legend(
        handles=[
            Patch(facecolor=CMOD[0], edgecolor="none", label="In-frame (%3 = 0)"),
            Patch(facecolor=CMOD[1], edgecolor="none", label="%3 = 1"),
            Patch(facecolor=CMOD[2], edgecolor="none", label="%3 = 2"),
        ],
        loc="lower center", ncol=3, frameon=False, fontsize=9.2, bbox_to_anchor=(0.5, -0.06),
    )

    out_dir = ROOT / "figures" / "main"
    out_dir.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(out_dir / f"Fig1E_internal_vs_terminal.{ext}", dpi=300)
    plt.close(fig)
    print(f"Saved {out_dir / 'Fig1E_internal_vs_terminal.{pdf,png}'}")


if __name__ == "__main__":
    main()
