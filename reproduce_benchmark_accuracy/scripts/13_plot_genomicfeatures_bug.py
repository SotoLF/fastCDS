#!/usr/bin/env python3
"""Minimalist, Illustrator-editable Protein -> Genome figure showing why
GenomicFeatures (TxDb) fails on ribosomal frameshifts vs. fastCDS (OAZ1 example).

Only the essential elements:
  - One example query tile (OAZ1 aa 71-90)
  - Explicitly shows the two CDS blocks inside a single Exon 2 and the +1 frameshift
  - Direct mapping arrows from the protein tile to where fastCDS vs. GenomicFeatures map it

Outputs (TrueType editable PDF + 300 dpi PNG):
  figures/supp/FigS_genomicfeatures_frameshift_bug.pdf
  figures/supp/FigS_genomicfeatures_frameshift_bug.png
"""

from __future__ import annotations

from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.patches import FancyArrowPatch

ROOT = Path(__file__).resolve().parent.parent
FIGURES_SUPP = ROOT / "figures" / "supp"

plt.rcParams.update({
    "pdf.fonttype": 42,       # TrueType editable text in Adobe Illustrator
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "figure.dpi": 300,
    "savefig.bbox": "tight",
})

COL_PROT = "#deebf7"
COL_PROT_EC = "#3182bd"
COL_CDS = "#4292c6"
COL_CDS2 = "#fdae6b"       # 2nd CDS inside Exon 2
COL_TILE = "#e6550d"       # Single example query tile
COL_OK = "#1b7837"
COL_ERR = "#cb181d"
COL_FASTCDS = "#08519c"


def box(ax, x, y, w, h, fc, ec="#252525", lw=0.9, ls="-", zorder=3):
    r = patches.Rectangle((x, y), w, h, facecolor=fc, edgecolor=ec,
                          linewidth=lw, linestyle=ls, zorder=zorder)
    ax.add_patch(r)
    return r


def main() -> None:
    fig, axA = plt.subplots(figsize=(12.2, 4.9))
    axA.set_xlim(-2.2, 11.4)
    axA.set_ylim(0.45, 5.55)
    axA.axis("off")

    axA.text(-2.10, 5.42,
             "OAZ1 (+1 frameshift) — 2 CDS blocks inside Exon 2",
             fontsize=11.5, fontweight="bold", color="#111111", va="top")

    def px_oaz(aa: float) -> float:
        return (aa - 1.0) / 227.0 * 10.0

    # --- Protein bar (y = 4.15) ---
    y_p = 4.15
    hp = 0.42
    axA.text(-0.25, y_p, "Protein\n(NP_004143.1,\n228 aa)", ha="right", va="center",
             fontsize=8.8, fontweight="bold", color="#111111")

    x_fs = px_oaz(68.5)
    box(axA, 0.0, y_p - hp / 2, x_fs, hp, fc=COL_PROT, ec=COL_PROT_EC)
    box(axA, x_fs, y_p - hp / 2, px_oaz(97.5) - x_fs, hp, fc="#fee6ce", ec="#e6550d")
    box(axA, px_oaz(97.5), y_p - hp / 2, 10.0 - px_oaz(97.5), hp, fc=COL_PROT, ec=COL_PROT_EC)

    # Single query tile: aa 71-90
    t0, t1 = px_oaz(71), px_oaz(90)
    box(axA, t0, y_p - hp / 2, t1 - t0, hp, fc=COL_TILE, ec="#111111", lw=1.1, zorder=5)

    for aa in [1, 68, 100, 150, 228]:
        xx = px_oaz(aa)
        axA.plot([xx, xx], [y_p + hp / 2, y_p + hp / 2 + 0.07], color="#555555", lw=0.8)
        axA.text(xx, y_p + hp / 2 + 0.09, f"{aa}", ha="center", va="bottom", fontsize=7.8, color="#555555")

    axA.plot([x_fs, x_fs], [y_p - 0.25, y_p + 0.46], color="#d94801", ls=":", lw=1.3, zorder=6)
    axA.text(x_fs - 0.14, y_p + 0.48, "+1 frameshift (aa 68)", ha="right", va="bottom",
             fontsize=8.4, fontweight="bold", color="#d94801")
    axA.text((t0 + t1) / 2 + 0.05, y_p + 0.48,
             "Query tile: aa 71–90  (PHPPLKIPGGRGNSQRDHNL)",
             ha="left", va="bottom", fontsize=8.5, fontweight="bold", color=COL_TILE)

    # --- Genomic exons (CDS proportional to bp; compressed introns) ---
    bp_scale = 8.4 / 684.0
    gap_i, gap_fs = 0.40, 0.10
    ex = {}
    cur = 0.0
    for name, bp, g in [("Ex1", 146, gap_i), ("Ex2a", 58, gap_fs), ("Ex2b", 87, gap_i),
                        ("Ex3", 173, gap_i), ("Ex4", 86, gap_i), ("Ex5", 134, 0.0)]:
        w = bp * bp_scale
        ex[name] = (cur, cur + w)
        cur += w + g

    def draw_oaz(y_row: float, drop_2b: bool):
        axA.plot([ex["Ex1"][0], ex["Ex5"][1]], [y_row, y_row], color="#555555", lw=1.2, zorder=1)
        # Clear Exon 2 container box wrapping BOTH CDS 2a and CDS 2b
        e2x0, e2x1 = ex["Ex2a"][0] - 0.08, ex["Ex2b"][1] + 0.08
        box(axA, e2x0, y_row - 0.30, e2x1 - e2x0, 0.60,
            fc="#fff7ec", ec="#d94801", lw=1.0, ls="-", zorder=2)
        for name, (x0, x1) in ex.items():
            if name == "Ex2b" and drop_2b:
                box(axA, x0, y_row - 0.20, x1 - x0, 0.40,
                    fc="#fff5f0", ec=COL_ERR, lw=1.4, ls="--", zorder=3)
                axA.plot([x0 + 0.04, x1 - 0.04], [y_row - 0.16, y_row + 0.16], color=COL_ERR, lw=1.3, zorder=4)
                axA.plot([x0 + 0.04, x1 - 0.04], [y_row + 0.16, y_row - 0.16], color=COL_ERR, lw=1.3, zorder=4)
            else:
                fc = COL_CDS2 if name == "Ex2b" else COL_CDS
                box(axA, x0, y_row - 0.20, x1 - x0, 0.40, fc=fc, ec="#252525", lw=0.8, zorder=3)

    # --- Track 2: fastCDS (y = 2.75) ---
    y_f = 2.75
    axA.text(-0.25, y_f, "fastCDS\n(keeps both CDS)", ha="right", va="center",
             fontsize=9.0, fontweight="bold", color=COL_FASTCDS)
    draw_oaz(y_f, drop_2b=False)

    for lbl, k in [("Exon 1", "Ex1"), ("Exon 3", "Ex3"), ("Exon 4", "Ex4"), ("Exon 5", "Ex5")]:
        axA.text((ex[k][0] + ex[k][1]) / 2, y_f + 0.27, lbl, ha="center", va="bottom", fontsize=8.0, color="#444444")
    axA.text((ex["Ex2a"][0] + ex["Ex2b"][1]) / 2, y_f + 0.34,
             "Exon 2:  CDS 2a | +1 bp | CDS 2b",
             ha="center", va="bottom", fontsize=8.1, fontweight="bold", color="#d94801",
             bbox=dict(facecolor="white", edgecolor="none", pad=0.8), zorder=7)

    # Tile mapped in CDS 2b
    fx0 = ex["Ex2b"][0] + 6 * bp_scale
    fw = 60 * bp_scale
    box(axA, fx0, y_f - 0.20, fw, 0.40, fc=COL_TILE, ec="#111111", lw=1.2, zorder=5)
    axA.add_patch(FancyArrowPatch(
        ((t0 + t1) / 2, y_p - hp / 2 - 0.03), (fx0 + fw / 2, y_f + 0.24),
        arrowstyle="->", mutation_scale=12, color=COL_TILE, lw=1.8, zorder=6
    ))
    axA.text(10.22, y_f, "Exon 2 (exact)\n22/22 tiles", ha="left", va="center",
             fontsize=8.6, fontweight="bold", color=COL_OK)
    axA.text(fx0 + 0.35, y_f - 0.36, "PHPPLKIPGGRGNSQRDHNL (exact)",
             ha="right", va="top", fontsize=7.9, fontfamily="DejaVu Sans Mono", fontweight="bold", color=COL_OK)

    # --- Track 3: GenomicFeatures (y = 1.40) ---
    y_g = 1.40
    axA.text(-0.25, y_g, "GenomicFeatures\n(TxDb: 1 CDS/exon)", ha="right", va="center",
             fontsize=9.0, fontweight="bold", color=COL_ERR)
    draw_oaz(y_g, drop_2b=True)

    gx0 = ex["Ex3"][0] + 6 * bp_scale
    gw = 60 * bp_scale
    box(axA, gx0, y_g - 0.20, gw, 0.40, fc="#fee0d2", ec=COL_ERR, lw=1.5, zorder=5)

    axA.add_patch(FancyArrowPatch(
        (fx0 + fw / 2, y_f - 0.24), (gx0 + gw / 2, y_g + 0.24),
        arrowstyle="->", mutation_scale=13, color=COL_ERR, lw=1.9,
        connectionstyle="arc3,rad=-0.22", zorder=6
    ))
    axA.annotate(
        "CDS 2b (87 bp) dropped\n(only 1st CDS kept)",
        xy=((ex["Ex2b"][0] + ex["Ex2b"][1]) / 2, y_g - 0.22),
        xytext=(ex["Ex2a"][0] + 0.45, y_g - 0.48),
        ha="right", va="top", fontsize=8.0, fontweight="bold", color=COL_ERR,
        arrowprops=dict(arrowstyle="->", color=COL_ERR, lw=1.0),
    )
    axA.annotate(
        "Jumps into Exon 3 (+338 bp):\nRLNVTEELTSNDKTRILNVQ  (wrong: aa 100–119)",
        xy=(gx0 + gw / 2, y_g - 0.22),
        xytext=(gx0 + 0.15, y_g - 0.48),
        ha="left", va="top", fontsize=8.0, fontweight="bold", color=COL_ERR,
        arrowprops=dict(arrowstyle="->", color=COL_ERR, lw=1.0),
    )
    axA.text(10.22, y_g, "Exon 3 (wrong!)\n5/22 tiles", ha="left", va="center",
             fontsize=8.6, fontweight="bold", color=COL_ERR)

    FIGURES_SUPP.mkdir(parents=True, exist_ok=True)
    out_pdf = FIGURES_SUPP / "FigS_genomicfeatures_frameshift_bug.pdf"
    out_png = FIGURES_SUPP / "FigS_genomicfeatures_frameshift_bug.png"
    fig.savefig(out_pdf)
    fig.savefig(out_png, dpi=300)
    plt.close(fig)
    print(f"Saved {out_pdf} and {out_png}")


if __name__ == "__main__":
    main()
