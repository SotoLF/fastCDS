#!/usr/bin/env python3
"""Step 7 - Generate Main Fig 1F (2-panel ClinVar pathogenicity figure, Illustrator-editable TrueType PDF):
  Panel A: Inside Pfam vs. Outside Pfam (% Pathogenic, pooled per Pfam family, n = 823)
  Panel B: Gene-matched within-gene Pfam Clan vs. Other Pfam domains in the SAME genes
           using Cochran-Mantel-Haenszel (CMH) precision weights w_g = n_in*n_oth/(n_in+n_oth)
           across strictly paired genes (n_in >= 1 and n_oth >= 1 per gene).
           Color = CMH significance (BH FDR < 0.05); circle size = % skipped among altered isoforms.

Outputs:
  figures/main/Fig1F_clinvar_clans.{pdf,png}
  tables/fig1f_clinvar_clans.tsv
"""

from __future__ import annotations

import bisect
import gzip
import os
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm, spearmanr, wilcoxon
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
REPO = ROOT.parent
FIGS_MAIN = ROOT / "figures" / "main"
TABS = ROOT / "tables"

sys.path.insert(0, str(REPO / "python"))
os.environ.setdefault("FASTCDS_BIN", str(REPO / "build" / "fastCDS"))
import fastCDS as fc

plt.rcParams.update({
    "pdf.fonttype": 42,      # Editable text objects in Adobe Illustrator
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "figure.dpi": 300,
    "savefig.bbox": "tight",
})

COL_CAT = "#cb181d"
COL_NON = "#3182bd"
COL_HI  = "#d95f02"   # Significantly higher pathogenicity in clan (CMH FDR < 0.05)
COL_LO  = "#4575b4"   # Significantly lower pathogenicity in clan (CMH FDR < 0.05)
COL_NS  = "#bdbdbd"   # Not significant (CMH FDR >= 0.05)


def build_idx(rows):
    by_c = defaultdict(list)
    for c, a, b, val in rows:
        by_c[c].append((a, b, val))
    starts, mx = {}, {}
    for c, lst in by_c.items():
        lst.sort()
        starts[c] = [x[0] for x in lst]
        m, cur = [], 0
        for x in lst:
            if x[1] > cur:
                cur = x[1]
            m.append(cur)
        mx[c] = m
    return by_c, starts, mx


def q_idx(idx, chrom, pos):
    by_c, starts, mx = idx
    lst = by_c.get(chrom)
    if not lst:
        return []
    i = bisect.bisect_right(starts[chrom], pos) - 1
    if i < 0:
        return []
    m = mx[chrom]
    hits = []
    while i >= 0 and m[i] >= pos:
        if lst[i][0] <= pos <= lst[i][1]:
            hits.append(lst[i][2])
        i -= 1
    return hits


def fmt_p(p: float) -> str:
    if p < 1e-100:
        return "p < 1e-100"
    if p < 0.001:
        return f"p = {p:.1e}"
    return f"p = {p:.3f}"


def main() -> None:
    genes = pd.read_csv(ROOT / "tables" / "genes.tsv", sep="\t")
    master = pd.read_csv(ROOT / "tables" / "domain_isoform_master.tsv", sep="\t")
    gi = pd.read_csv(ROOT / "tables" / "domain_genomic_intervals.tsv", sep="\t", dtype={"chrom": str})
    catalytic = set(pd.read_csv(ROOT / "pfam_catalytic.tsv", sep="\t").pfam_id)

    master["geom"] = np.where(
        master.inframe_bp == master.domain_bp, "intact",
        np.where(master.covered_bp == 0, "skipped",
        np.where(master.covered_bp > master.inframe_bp, "frameshifted", "trimmed"))
    )
    grp = master.groupby("domain_id")
    dom = pd.DataFrame({
        "gene_id": grp.gene_id.first(),
        "pfam_id": grp.pfam_id.first(),
        "clan_id": grp.clan.first().fillna(""),
        "clan_name": grp.clan_name.first().fillna(""),
        "n_pairs": grp.size(),
        "n_intact": (master.geom == "intact").groupby(master.domain_id).sum(),
        "n_trimmed": (master.geom == "trimmed").groupby(master.domain_id).sum(),
        "n_skipped": (master.geom == "skipped").groupby(master.domain_id).sum(),
        "n_frameshifted": (master.geom == "frameshifted").groupby(master.domain_id).sum(),
    }).reset_index()
    dom["is_cat"] = dom.pfam_id.isin(catalytic)
    dom["n_exons"] = dom["domain_id"].map(gi.groupby("domain_id").size()).fillna(1)
    dom_info = dom.set_index("domain_id").to_dict("index")

    # Map reference CDS via fastCDS
    src_pids = sorted(genes["source_protein_id"].unique())
    p2g = dict(zip(genes["source_protein_id"], genes["gene_id"]))
    mp = fc.Mapper(ROOT / "data" / "ensembl_v115_human.idx", threads=4)
    res = mp.map_batch([{"protein_id": p, "domain_id": p} for p in src_pids], output="coding")
    c_df = res.cds_segments
    cds_idx = build_idx([
        (str(c), int(a), int(b), p2g[p])
        for p, c, a, b in zip(c_df.protein_id, c_df.chrom, c_df.feature_genomic_start, c_df.feature_genomic_end)
    ])
    dom_idx = build_idx([
        (str(r.chrom), int(r.genomic_start), int(r.genomic_end), r.domain_id)
        for r in gi.itertuples(index=False) if r.domain_id in dom_info
    ])

    # Stream ClinVar missense (P/LP vs B/LB)
    PATH = {"Pathogenic", "Likely_pathogenic", "Pathogenic/Likely_pathogenic"}
    BEN = {"Benign", "Likely_benign", "Benign/Likely_benign"}

    g_in_c = defaultdict(lambda: [0, 0])
    g_out_c = defaultdict(lambda: [0, 0])
    pf_in_c = defaultdict(lambda: [0, 0])
    cl_in_c = defaultdict(lambda: [0, 0])
    cl_gene_in = defaultdict(lambda: defaultdict(lambda: [0, 0]))

    with gzip.open(ROOT / "data" / "clinvar_GRCh38.vcf.gz", "rt") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            parts = line.split("\t", 8)
            chrom = parts[0]
            if chrom not in cds_idx[0]:
                continue
            pos = int(parts[1])
            ghits = set(q_idx(cds_idx, chrom, pos))
            if not ghits:
                continue
            info = parts[7]
            sig = mc = ""
            for it in info.split(";"):
                if it.startswith("CLNSIG="):
                    sig = it[7:]
                elif it.startswith("MC="):
                    mc = it[3:]
            if sig in PATH:
                is_p = 1
            elif sig in BEN:
                is_p = 0
            else:
                continue
            if "missense_variant" not in mc or "nonsense" in mc or "frameshift_variant" in mc:
                continue

            dhits = set(q_idx(dom_idx, chrom, pos))
            d_genes = {dom_info[d]["gene_id"] for d in dhits}
            for g in ghits:
                (g_in_c if g in d_genes else g_out_c)[g][is_p] += 1

            seen_pf, seen_cl, seen_clg = set(), set(), set()
            for d in dhits:
                di = dom_info[d]
                g, pf, cl = di["gene_id"], di["pfam_id"], di["clan_id"]
                if pf not in seen_pf:
                    seen_pf.add(pf)
                    pf_in_c[pf][is_p] += 1
                if cl:
                    if cl not in seen_cl:
                        seen_cl.add(cl)
                        cl_in_c[cl][is_p] += 1
                    if (cl, g) not in seen_clg:
                        seen_clg.add((cl, g))
                        cl_gene_in[cl][g][is_p] += 1

    # Panel A (A1): Pooled per Pfam family (Inside vs Outside in same genes, >=15 each)
    pf_genes = dom.groupby("pfam_id").gene_id.apply(set).to_dict()
    rows_a = []
    for pf, gs in pf_genes.items():
        pi, bi = pf_in_c[pf][1], pf_in_c[pf][0]
        po = sum(g_out_c[g][1] for g in gs)
        bo = sum(g_out_c[g][0] for g in gs)
        if (pi + bi) >= 15 and (po + bo) >= 15:
            rows_a.append((pf, pf in catalytic, 100 * po / (po + bo), 100 * pi / (pi + bi)))
    df_a = pd.DataFrame(rows_a, columns=["pf", "is_cat", "x", "y"])

    # Panel B: Gene-matched Pfam Clan vs Other Pfam domains in the SAME genes
    # Uses Cochran-Mantel-Haenszel (CMH) precision weights w_g = n_in*n_oth/(n_in+n_oth)
    # across strictly paired genes (n_in >= 1 and n_oth >= 1 per gene) so every gene gets
    # identical weight on X and Y (eliminates unpaired-gene & single-gene-asymmetry bias).
    real = dom[dom.clan_id != ""]
    cl_genes = real.groupby("clan_id").gene_id.apply(set).to_dict()
    cl_name = real.groupby("clan_id").clan_name.first().to_dict()
    cl_cat = real.groupby("clan_id").is_cat.mean().to_dict()
    cl_ex = real.groupby("clan_id").n_exons.mean().to_dict()
    cl_pairs = real.groupby("clan_id").n_pairs.sum()
    cl_skip_sum = real.groupby("clan_id").n_skipped.sum()
    cl_trim_sum = real.groupby("clan_id").n_trimmed.sum()
    cl_intact_sum = real.groupby("clan_id").n_intact.sum()
    cl_alt_sum = cl_skip_sum + cl_trim_sum + real.groupby("clan_id").n_frameshifted.sum()

    cl_skip = (cl_skip_sum / cl_pairs).to_dict()
    cl_trim = (cl_trim_sum / cl_pairs).to_dict()
    cl_intact = (cl_intact_sum / cl_pairs).to_dict()
    cl_skip_alt = (cl_skip_sum / cl_alt_sum.replace(0, np.nan)).fillna(0.0).to_dict()

    rows_b = []
    for cl, gs in cl_genes.items():
        paired = []
        for g in gs:
            pi, bi = cl_gene_in[cl][g][1], cl_gene_in[cl][g][0]
            po = max(0, g_in_c[g][1] - pi)
            bo = max(0, g_in_c[g][0] - bi)
            ni, no = pi + bi, po + bo
            if ni >= 1 and no >= 1:
                w = (ni * no) / (ni + no)
                paired.append((g, pi, bi, po, bo, ni, no, w))
        if len(paired) < 5:
            continue
        sum_w = sum(x[7] for x in paired)
        if sum_w < 30.0:
            continue

        pct_in = 100.0 * sum(w * (pi / ni) for _, pi, _, _, _, ni, _, w in paired) / sum_w
        pct_oth = 100.0 * sum(w * (po / no) for _, _, _, po, _, _, no, w in paired) / sum_w

        # Exact Cochran-Mantel-Haenszel z-test (1 df, stratified by gene)
        obs = sum(x[1] for x in paired)
        exp = sum(x[5] * (x[1] + x[3]) / (x[5] + x[6]) for x in paired)
        var = sum(
            x[5] * x[6] * (x[1] + x[3]) * (x[2] + x[4]) / ((x[5] + x[6]) ** 2 * (x[5] + x[6] - 1))
            for x in paired if (x[5] + x[6]) > 1
        )
        z_cmh = (obs - exp) / np.sqrt(var) if var > 0 else 0.0
        p_cmh = float(2.0 * norm.sf(abs(z_cmh)))

        # Mantel-Haenszel stratified odds ratio across paired genes
        mh_num = sum((x[1] * x[4]) / (x[5] + x[6]) for x in paired)
        mh_den = sum((x[2] * x[3]) / (x[5] + x[6]) for x in paired)
        mh_or = (mh_num / mh_den) if mh_den > 0 else np.inf

        rows_b.append({
            "clan_id": cl,
            "clan_name": cl_name[cl],
            "n_genes_all": len(gs),
            "n_paired_genes": len(paired),
            "eff_weight": sum_w,
            "n_in": sum(x[5] for x in paired),
            "n_oth": sum(x[6] for x in paired),
            "pct_in": pct_in,
            "pct_oth": pct_oth,
            "diff": pct_in - pct_oth,
            "mh_or": mh_or,
            "z_cmh": z_cmh,
            "p_cmh": p_cmh,
            "pct_cat": 100.0 * cl_cat[cl],
            "mean_exons": cl_ex[cl],
            "pct_skip": 100.0 * cl_skip[cl],
            "pct_trim": 100.0 * cl_trim[cl],
            "skip_of_alt": 100.0 * cl_skip_alt[cl],
            "pct_intact": 100.0 * cl_intact[cl],
        })
    df_b = pd.DataFrame(rows_b).sort_values("diff", ascending=False).reset_index(drop=True)

    # Benjamini-Hochberg FDR across tested clans
    n_cl = len(df_b)
    order = np.argsort(df_b["p_cmh"].values)
    fdr = np.empty(n_cl)
    prev = 1.0
    for rank_idx in range(n_cl - 1, -1, -1):
        idx = order[rank_idx]
        prev = min(prev, df_b["p_cmh"].values[idx] * n_cl / (rank_idx + 1))
        fdr[idx] = prev
    df_b["fdr"] = fdr

    TABS.mkdir(parents=True, exist_ok=True)
    df_b.to_csv(TABS / "fig1f_clinvar_clans.tsv", sep="\t", index=False)

    # --- Plot ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 5.1), gridspec_kw={"wspace": 0.28})

    # Panel A: Inside vs Outside Pfam per family (A1)
    non_a, cat_a = df_a[~df_a["is_cat"]], df_a[df_a["is_cat"]]
    ax1.plot([0, 100], [0, 100], ls="--", color="#888888", lw=1.0, zorder=1)
    ax1.scatter(non_a["x"], non_a["y"], s=24, color=COL_NON, edgecolor="none", alpha=0.50, zorder=2,
                label=f"Non-catalytic ({len(non_a)})")
    ax1.scatter(cat_a["x"], cat_a["y"], s=32, color=COL_CAT, edgecolor="none", alpha=0.80, zorder=3,
                label=f"Catalytic ({len(cat_a)})")
    _, pa = wilcoxon(df_a["y"] - df_a["x"])
    aba = (df_a["y"] > df_a["x"]).mean() * 100
    ax1.text(0.96, 0.04, f"Median: {df_a['y'].median():.0f}% vs {df_a['x'].median():.0f}%\n{aba:.0f}% above · {fmt_p(pa)}",
             transform=ax1.transAxes, ha="right", va="bottom", fontsize=8.4,
             bbox=dict(facecolor="white", edgecolor="none", alpha=0.88, pad=1.5), zorder=10)
    leg1 = ax1.legend(loc="lower right", bbox_to_anchor=(0.98, 0.16),
                      frameon=True, facecolor="white", edgecolor="none", framealpha=0.88, fontsize=8.2)
    leg1.set_zorder(10)
    ax1.set_xlim(-3, 103); ax1.set_ylim(-3, 103)
    ax1.set_xticks([0, 25, 50, 75, 100]); ax1.set_yticks([0, 25, 50, 75, 100])
    ax1.set_aspect("equal")
    ax1.set_xlabel("Outside Pfam (% pathogenic)")
    ax1.set_ylabel("Inside Pfam (% pathogenic)")
    ax1.set_title(f"A · Inside vs. outside Pfam (n = {len(df_a)} families)", fontsize=10.4, fontweight="bold", pad=8)
    ax1.spines["top"].set_visible(False); ax1.spines["right"].set_visible(False)

    # Panel B: Gene-matched CMH clan vs Other Pfam domains in same genes (dot size = % skipped of altered)
    ax2.plot([0, 100], [0, 100], ls="--", color="#888888", lw=1.0, zorder=1)

    def skip_alt_to_size(sk):
        return 14.0 + 2.2 * np.asarray(sk)

    sig_hi = df_b[(df_b["fdr"] < 0.05) & (df_b["diff"] > 0)]
    sig_lo = df_b[(df_b["fdr"] < 0.05) & (df_b["diff"] < 0)]
    ns_b   = df_b[df_b["fdr"] >= 0.05]

    ax2.scatter(ns_b["pct_oth"], ns_b["pct_in"], s=skip_alt_to_size(ns_b["skip_of_alt"]),
                color=COL_NS, edgecolor="none", alpha=0.45, zorder=2)
    ax2.scatter(sig_hi["pct_oth"], sig_hi["pct_in"], s=skip_alt_to_size(sig_hi["skip_of_alt"]),
                color=COL_HI, edgecolor="none", alpha=0.80, zorder=3)
    ax2.scatter(sig_lo["pct_oth"], sig_lo["pct_in"], s=skip_alt_to_size(sig_lo["skip_of_alt"]),
                color=COL_LO, edgecolor="none", alpha=0.80, zorder=3)

    # Biologically iconic FDR < 0.05 clans to annotate: name -> (pretty_label, (tx, ty), ha)
    LABELS = {
        # Significantly higher in clan (functional / catalytic / DNA-binding / channel cores)
        "P53-like":       ("p53-like",         (43, 96.0),  "center"),
        "Ion_channel":    ("Ion channel",      (61, 96.0),  "center"),
        "TIM_barrel":     ("TIM barrel",       (80, 99.0),  "center"),
        "CH":             ("CH",               (4,  73.0),  "left"),
        "Hect":           ("HECT",             (27, 74.0),  "center"),
        "P-loop_NTPase":  ("P-loop NTPase",    (1,  62.8),  "left"),
        "PKinase":        ("Protein kinase",   (1,  57.4),  "left"),
        "HTH":            ("HTH (DNA)",        (1,  52.0),  "left"),
        "Peptidase_MA":   ("Metallopeptidase", (1,  46.6),  "left"),
        "C2H2-zf":        ("C2H2 ZnF",         (1,  40.0),  "left"),
        "AB_hydrolase":   ("α/β-hydrolase",    (1,  28.5),  "left"),
        # Significantly lower in clan (modular repeats / interaction scaffolds / accessory domains)
        "Spectrin":       ("Spectrin",         (38, 2.5),   "center"),
        "Ank":            ("Ankyrin",          (53, 13.5),  "left"),
        "E-set":          ("Ig / fn3 (E-set)", (60, 20.5),  "left"),
        "POZ":            ("BTB/POZ",          (73, 27.0),  "left"),
        "EF_hand":        ("EF-hand",          (62, 34.0),  "left"),
        "Periplas_BP":    ("Periplas. BP",     (82, 39.5),  "left"),
        "vWA-like":       ("vWA-like",         (74, 46.5),  "left"),
        "SH3":            ("SH3",              (68, 53.0),  "left"),
    }

    by_name = df_b.set_index("clan_name").to_dict("index")
    for cname, (pretty, (tx, ty), ha) in LABELS.items():
        if cname not in by_name:
            continue
        r = by_name[cname]
        if r["fdr"] >= 0.05:
            continue
        x0, y0 = r["pct_oth"], r["pct_in"]
        col = "#9e3d00" if r["diff"] >= 0 else "#1f4e79"
        ax2.annotate(
            pretty,
            xy=(x0, y0),
            xytext=(tx, ty),
            fontsize=7.5,
            color=col,
            ha=ha,
            va="center",
            arrowprops=dict(arrowstyle="-", color="#999999", lw=0.65, shrinkA=1.5, shrinkB=3.0),
            zorder=8,
        )

    # Clean dot-size legend (% skipped of altered) + color legend
    size_vals = [10, 40, 80]
    size_handles = [
        ax2.scatter([], [], s=skip_alt_to_size(v), color="#666666", edgecolor="none", alpha=0.75, label=f"{v}%")
        for v in size_vals
    ]
    leg_s = ax2.legend(
        handles=size_handles,
        title="% skipped (of altered)",
        title_fontsize=7.6,
        fontsize=7.5,
        loc="lower right",
        bbox_to_anchor=(0.99, 0.01),
        ncol=3,
        columnspacing=0.8,
        handletextpad=0.3,
        frameon=True,
        facecolor="white",
        edgecolor="none",
        framealpha=0.88,
    )
    leg_s.set_zorder(10)
    ax2.add_artist(leg_s)

    col_handles = [
        ax2.scatter([], [], s=32, color=COL_HI, edgecolor="none", alpha=0.85,
                    label=f"Higher in clan ({len(sig_hi)})"),
        ax2.scatter([], [], s=32, color=COL_LO, edgecolor="none", alpha=0.85,
                    label=f"Lower in clan ({len(sig_lo)})"),
        ax2.scatter([], [], s=28, color=COL_NS, edgecolor="none", alpha=0.65,
                    label=f"n.s. ({len(ns_b)})"),
    ]
    leg_c = ax2.legend(
        handles=col_handles,
        title="CMH FDR < 0.05",
        title_fontsize=7.6,
        fontsize=7.6,
        loc="upper left",
        bbox_to_anchor=(0.01, 0.99),
        frameon=True,
        facecolor="white",
        edgecolor="none",
        framealpha=0.88,
    )
    leg_c.set_zorder(10)

    r_sk, p_sk = spearmanr(df_b["skip_of_alt"], df_b["diff"])
    r_ex, p_ex = spearmanr(df_b["mean_exons"], df_b["diff"])
    print(f"Panel B CMH summary: n={len(df_b)} clans | sig_hi={len(sig_hi)}, sig_lo={len(sig_lo)}, ns={len(ns_b)}")
    print(f"  Spearman(diff, skip_of_alt): r={r_sk:+.3f}, {fmt_p(p_sk)}")
    print(f"  Spearman(diff, mean_exons):  r={r_ex:+.3f}, {fmt_p(p_ex)}")

    ax2.set_xlim(-3, 103); ax2.set_ylim(-3, 103)
    ax2.set_xticks([0, 25, 50, 75, 100]); ax2.set_yticks([0, 25, 50, 75, 100])
    ax2.set_aspect("equal")
    ax2.set_xlabel("Other Pfam domains in same genes (% pathogenic, CMH)")
    ax2.set_ylabel("This Pfam clan (% pathogenic, CMH)")
    ax2.set_title(f"B · Within-gene clan comparison (n = {len(df_b)} clans)", fontsize=10.4, fontweight="bold", pad=8)
    ax2.spines["top"].set_visible(False); ax2.spines["right"].set_visible(False)

    FIGS_MAIN.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(FIGS_MAIN / f"Fig1F_clinvar_clans.{ext}", dpi=300)
    plt.close(fig)
    print(f"Saved {FIGS_MAIN / 'Fig1F_clinvar_clans.{pdf,png}'} and {TABS / 'fig1f_clinvar_clans.tsv'}")


if __name__ == "__main__":
    main()
