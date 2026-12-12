#!/usr/bin/env python3
"""Minimalist, Illustrator-editable schematic showing the 4 cross-isoform domain fates
for a 1-exon domain (Flanking Exon L — Domain Exon — Flanking Exon R):
  - Reference
  - Intact        : full domain exon retained in-frame
  - Trimmed       : part of domain exon lost (dashed outline) + splice arc to Exon R
  - Skipped       : entire domain exon dashed + smooth splicing arc from Exon L to Exon R
  - Frameshifted  : jagged zigzag break + out-of-frame purple domain segment

Outputs (TrueType editable PDF + 300 dpi PNG):
  figures/main/Fig1C_domain_fate_scheme.pdf
  figures/main/Fig1C_domain_fate_scheme.png
"""

from __future__ import annotations

from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.path import Path as MplPath

ROOT = Path(__file__).resolve().parent.parent
FIGURES_MAIN = ROOT / "figures" / "main"

plt.rcParams.update({
    "pdf.fonttype": 42,      # Single editable text objects in Adobe Illustrator
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "figure.dpi": 300,
    "savefig.bbox": "tight",
})

# Palette matching Fig1C / Fig1D
COL_FLANK = "#d9d9d9"
COL_REF = "#3182bd"
COL_INTACT = "#1a9850"
COL_TRIMMED = "#fdae61"
COL_TRIM_TXT = "#d95f0e"
COL_SKIPPED = "#d73027"
COL_FRAMESHIFT = "#7b3294"
COL_LINE = "#444444"


def rect(ax, x, y, w, h, fc, ec="none", lw=0, ls="-", zorder=3):
    r = patches.Rectangle(
        (x, y - h / 2), w, h,
        facecolor=fc, edgecolor=ec, linewidth=lw, linestyle=ls, zorder=zorder,
    )
    ax.add_patch(r)


def draw_arc(ax, x0, x1, y, height=0.42, color="#333333", lw=1.4, ls="-", zorder=5):
    """Smooth quadratic Bezier splicing arch above exons."""
    xm = (x0 + x1) / 2.0
    verts = [(x0, y), (xm, y + height), (x1, y)]
    codes = [MplPath.MOVETO, MplPath.CURVE3, MplPath.CURVE3]
    patch = patches.PathPatch(
        MplPath(verts, codes),
        facecolor="none", edgecolor=color, linewidth=lw, linestyle=ls, zorder=zorder,
    )
    ax.add_patch(patch)


def draw_zigzag_polygon(ax, x_zig, x_right, y, h, fc, amp=0.075, n_teeth=4, zorder=4):
    """Draw a filled rectangle whose left edge is a crisp zigzag break."""
    y_bot = y - h / 2.0
    y_top = y + h / 2.0
    ys = np.linspace(y_bot, y_top, n_teeth * 2 + 1)
    xs = [x_zig + (amp if i % 2 == 1 else -amp) for i in range(len(ys))]
    # Close along right side
    pts = list(zip(xs, ys)) + [(x_right, y_top), (x_right, y_bot)]
    poly = patches.Polygon(pts, closed=True, facecolor=fc, edgecolor="none", zorder=zorder)
    ax.add_patch(poly)
    # Crisp darker zigzag stroke right on the break edge
    ax.plot(xs, ys, color="#3f007d", lw=1.5, solid_joinstyle="miter", zorder=zorder + 1)


def main() -> None:
    fig, ax = plt.subplots(figsize=(7.4, 5.2))
    ax.set_xlim(-2.05, 7.6)
    ax.set_ylim(0.25, 6.20)
    ax.axis("off")

    # 3 exons: Flanking Left, Domain (1 exon), Flanking Right
    exL_x, exL_w = 0.0, 1.35
    dom_x, dom_w = 2.15, 2.70
    exR_x, exR_w = 5.65, 1.35
    h = 0.44

    x_start = exL_x + 0.1
    x_end = exR_x + exR_w - 0.1

    y_ref = 5.30
    y_int = 4.10
    y_trm = 3.00
    y_skp = 1.85
    y_fs  = 0.75

    # Domain bracket above Reference
    ax.plot([dom_x, dom_x, dom_x + dom_w, dom_x + dom_w],
            [y_ref + 0.30, y_ref + 0.40, y_ref + 0.40, y_ref + 0.30],
            color="#333333", lw=1.0)
    ax.text(dom_x + dom_w / 2, y_ref + 0.46, "Domain", ha="center", va="bottom",
            fontsize=10.5, fontweight="bold", color="#222222")

    # Subtle separator under Reference
    ax.plot([-1.85, 7.15], [4.70, 4.70], color="#e0e0e0", lw=0.9)

    # -------------------------------------------------------------------------
    # 0. Reference (1-exon domain)
    # -------------------------------------------------------------------------
    ax.plot([x_start, x_end], [y_ref, y_ref], color=COL_LINE, lw=1.2, zorder=1)
    rect(ax, exL_x, y_ref, exL_w, h, fc=COL_FLANK)
    rect(ax, dom_x, y_ref, dom_w, h, fc=COL_REF)
    rect(ax, exR_x, y_ref, exR_w, h, fc=COL_FLANK)
    ax.text(-0.35, y_ref, "Reference", ha="right", va="center",
            fontsize=10.5, fontweight="bold", color="#222222")

    # -------------------------------------------------------------------------
    # 1. Intact
    # -------------------------------------------------------------------------
    ax.plot([x_start, x_end], [y_int, y_int], color=COL_LINE, lw=1.2, zorder=1)
    rect(ax, exL_x, y_int, exL_w, h, fc=COL_FLANK)
    rect(ax, dom_x, y_int, dom_w, h, fc=COL_INTACT)
    rect(ax, exR_x, y_int, exR_w, h, fc=COL_FLANK)
    ax.text(-0.35, y_int, "Intact", ha="right", va="center",
            fontsize=10.5, fontweight="bold", color=COL_INTACT)

    # -------------------------------------------------------------------------
    # 2. Trimmed (part retained in-frame, trimmed portion dashed + splice arc)
    # -------------------------------------------------------------------------
    keep_w = dom_w * 0.68
    cut_x = dom_x + keep_w
    cut_w = dom_w - keep_w
    ax.plot([x_start, cut_x], [y_trm, y_trm], color=COL_LINE, lw=1.2, zorder=1)
    ax.plot([cut_x, x_end], [y_trm, y_trm], color="#bdbdbd", lw=1.0, ls=":", zorder=1)
    rect(ax, exL_x, y_trm, exL_w, h, fc=COL_FLANK)
    rect(ax, dom_x, y_trm, keep_w, h, fc=COL_TRIMMED)
    rect(ax, cut_x, y_trm, cut_w, h, fc="white", ec=COL_TRIMMED, lw=1.4, ls="--")
    rect(ax, exR_x, y_trm, exR_w, h, fc=COL_FLANK)
    draw_arc(ax, cut_x, exR_x, y_trm + h / 2.0, height=0.42, color=COL_TRIM_TXT, lw=1.4)
    ax.text(-0.35, y_trm, "Trimmed", ha="right", va="center",
            fontsize=10.5, fontweight="bold", color=COL_TRIM_TXT)

    # -------------------------------------------------------------------------
    # 3. Skipped (whole domain dashed + smooth splicing arc from Exon L to Exon R)
    # -------------------------------------------------------------------------
    ax.plot([x_start, x_end], [y_skp, y_skp], color="#bdbdbd", lw=1.0, ls=":", zorder=1)
    rect(ax, exL_x, y_skp, exL_w, h, fc=COL_FLANK)
    rect(ax, dom_x, y_skp, dom_w, h, fc="white", ec=COL_SKIPPED, lw=1.4, ls="--")
    rect(ax, exR_x, y_skp, exR_w, h, fc=COL_FLANK)
    draw_arc(ax, exL_x + exL_w, exR_x, y_skp + h / 2.0, height=0.68, color=COL_SKIPPED, lw=1.7)
    ax.text(-0.35, y_skp, "Skipped", ha="right", va="center",
            fontsize=10.5, fontweight="bold", color=COL_SKIPPED)

    # -------------------------------------------------------------------------
    # 4. Frameshifted (zigzag break + shifted purple out-of-frame region)
    # -------------------------------------------------------------------------
    miss_w = dom_w * 0.34
    zig_x = dom_x + miss_w
    ax.plot([x_start, dom_x], [y_fs, y_fs], color="#bdbdbd", lw=1.0, ls=":", zorder=1)
    ax.plot([dom_x + dom_w, x_end], [y_fs, y_fs], color=COL_LINE, lw=1.2, zorder=1)
    rect(ax, exL_x, y_fs, exL_w, h, fc=COL_FLANK)
    # Dashed missing start portion
    rect(ax, dom_x, y_fs, miss_w, h, fc="white", ec=COL_FRAMESHIFT, lw=1.3, ls="--", zorder=2)
    # Purple frameshifted block starting with crisp zigzag break
    draw_zigzag_polygon(ax, zig_x, dom_x + dom_w, y_fs, h, fc=COL_FRAMESHIFT, amp=0.07, n_teeth=4, zorder=4)
    # Splice arc from Exon L landing at the zigzag break
    draw_arc(ax, exL_x + exL_w, zig_x, y_fs + h / 2.0, height=0.45, color=COL_FRAMESHIFT, lw=1.5)
    rect(ax, exR_x, y_fs, exR_w, h, fc=COL_FLANK)
    ax.text(-0.35, y_fs, "Frameshifted", ha="right", va="center",
            fontsize=10.5, fontweight="bold", color=COL_FRAMESHIFT)

    FIGURES_MAIN.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(FIGURES_MAIN / f"Fig1C_domain_fate_scheme.{ext}", dpi=300)
    plt.close(fig)
    print(f"Saved {FIGURES_MAIN / 'Fig1C_domain_fate_scheme.{pdf,png}'}")


if __name__ == "__main__":
    main()
