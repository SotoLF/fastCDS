#!/usr/bin/env python3
"""Step 4 - Generate Main Figures 1C and 1D, Supplementary length-controlled figure,
and summary statistics.

Reads the tables produced by Steps 02-03 and the Ensembl v115 GTF, and writes:
  <out-fig-dir>/main/Fig1C_intact_skipped_trimmed.{png,pdf}
  <out-fig-dir>/main/Fig1D_two_modes_scatter.{png,pdf}
  <out-fig-dir>/supp/FigS4_length_controlled_exons.{png,pdf}
  <out-stats> (tables/summary_stats.tsv)
"""
import argparse
import gzip
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, spearmanr

plt.rcParams.update({
    "pdf.fonttype": 42,      # TrueType editable text objects in Adobe Illustrator
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "font.family": "DejaVu Sans",
})

ATTR = re.compile(r'(\w+) "([^"]*)"')


def build_per_domain(master_path: Path, intervals_path: Path):
    m = pd.read_csv(
        master_path, sep="\t",
        usecols=["domain_id", "pfam_id", "clan_name", "domain_bp", "covered_bp", "inframe_bp"],
    )
    # Option 1 exact 4-way classification (zero arbitrary thresholds):
    #   intact       : 100% of domain coding bases retained in-frame (inframe_bp == domain_bp)
    #   skipped      : 0% coding-base overlap (covered_bp == 0)
    #   frameshifted : >=1 retained coding base translated out-of-frame (covered_bp > inframe_bp)
    #   trimmed      : strictly in-frame partial retention (0 < covered_bp == inframe_bp < domain_bp)
    m["geom"] = np.where(
        m.inframe_bp == m.domain_bp, "intact",
        np.where(
            m.covered_bp == 0, "skipped",
            np.where(m.covered_bp > m.inframe_bp, "frameshifted", "trimmed"),
        ),
    )
    m["retained_frac"] = (m.inframe_bp / m.domain_bp.replace(0, np.nan)).clip(0, 1)

    grp = m.groupby("domain_id")
    pfam_first = grp.pfam_id.first()
    clan_first = grp.clan_name.first().fillna("").replace("", np.nan).fillna(pfam_first)
    dom = pd.DataFrame({
        "pfam_id": pfam_first,
        "clan_name": clan_first,
        "domain_aa": grp.domain_bp.first() / 3.0,
        "n_isoform_pairs": grp.size(),
        "frac_conserved": grp.geom.apply(lambda s: (s == "intact").mean()),
    }).reset_index()

    alt = m[m.geom != "intact"]
    g = alt.groupby("domain_id").geom.value_counts().unstack(fill_value=0)
    for c in ["skipped", "trimmed", "frameshifted"]:
        if c not in g:
            g[c] = 0
    g["n_altered"] = g.skipped + g.trimmed + g.frameshifted
    g["excision_frac"] = g.skipped / g.n_altered
    g["trim_frac"] = g.trimmed / g.n_altered
    g["frameshift_frac"] = g.frameshifted / g.n_altered
    dom = dom.merge(
        g[["n_altered", "excision_frac", "trim_frac", "frameshift_frac"]],
        on="domain_id", how="left",
    )

    gi = pd.read_csv(intervals_path, sep="\t", usecols=["domain_id", "exon_number"])
    n_exons = gi.groupby("domain_id").exon_number.nunique().rename("n_exons")
    dom = dom.merge(n_exons, on="domain_id", how="left")
    dom["single_exon"] = dom.n_exons == 1
    dom["variable"] = dom.frac_conserved.between(0.10, 0.90)
    return m, dom


def make_fig1c(m: pd.DataFrame, out_dir: Path, label: str):
    order = ["intact", "trimmed", "skipped", "frameshifted"]
    pct = (m["geom"].value_counts(normalize=True)
           .reindex(order).fillna(0.0) * 100)
    counts = m["geom"].value_counts().reindex(order).fillna(0).astype(int)

    colors = {
        "intact": "#1a9850",
        "trimmed": "#fdae61",
        "skipped": "#d73027",
        "frameshifted": "#7b3294",
    }
    nice = {
        "intact": "Intact",
        "trimmed": "Trimmed",
        "skipped": "Skipped",
        "frameshifted": "Frameshifted",
    }

    trimmed_pct = m.loc[m.geom == "trimmed", "retained_frac"].dropna() * 100
    tr_med = float(trimmed_pct.median())
    tr_q25, tr_q75 = float(trimmed_pct.quantile(0.25)), float(trimmed_pct.quantile(0.75))

    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(10.2, 4.3),
        gridspec_kw={"width_ratios": [1.0, 1.25], "wspace": 0.24},
    )

    # Left panel: clean pie chart (all text single editable TrueType objects)
    vals = [float(pct[k]) for k in order]
    cols = [colors[k] for k in order]
    wedges, _ = ax1.pie(
        vals,
        colors=cols,
        startangle=130,
        counterclock=False,
        wedgeprops=dict(edgecolor="white", linewidth=1.2),
        radius=1.0,
    )

    # Place labels cleanly without overlap: Intact inside; others with short clean callouts
    for k, w in zip(order, wedges):
        ang = np.deg2rad((w.theta1 + w.theta2) / 2.0)
        x, y = np.cos(ang), np.sin(ang)
        if k == "intact":
            ax1.text(0.42 * x, 0.42 * y, f"{nice[k]}\n{pct[k]:.1f}%",
                     ha="center", va="center", color="white",
                     fontsize=10.5, fontweight="bold")
        elif k == "trimmed":
            ax1.annotate(
                f"{nice[k]} {pct[k]:.1f}%",
                xy=(0.95 * x, 0.95 * y), xytext=(1.22 * x + 0.10, 1.18 * y),
                ha="left" if x >= 0 else "right", va="center",
                fontsize=9.2, fontweight="bold", color="#b35806",
                arrowprops=dict(arrowstyle="-", color="#b35806", lw=0.9),
            )
        elif k == "skipped":
            ax1.annotate(
                f"{nice[k]} {pct[k]:.1f}%",
                xy=(0.98 * x, 0.98 * y), xytext=(1.28 * x - 0.08, 1.22 * y + 0.08),
                ha="right" if x < 0 else "left", va="center",
                fontsize=9.2, fontweight="bold", color="#b2182b",
                arrowprops=dict(arrowstyle="-", color="#b2182b", lw=0.9),
            )
        else:  # frameshifted (narrow slice — offset slightly upward to separate from Skipped)
            ax1.annotate(
                f"{nice[k]} {pct[k]:.1f}%",
                xy=(0.98 * x, 0.98 * y), xytext=(1.25 * x - 0.14, 1.26 * y + 0.24),
                ha="right" if x < 0 else "left", va="center",
                fontsize=9.0, fontweight="bold", color="#7b3294",
                arrowprops=dict(arrowstyle="-", color="#7b3294", lw=0.9),
            )

    ax1.set_xlim(-1.65, 1.65)
    ax1.set_ylim(-1.30, 1.45)
    ax1.set_aspect("equal")
    ax1.set_title(f"Domain fate (n = {len(m):,})", fontsize=10.8, fontweight="bold", pad=8)

    # Right panel: continuous % retained distribution for trimmed pairs
    bins = np.linspace(0, 100, 51)
    ax2.axvspan(tr_q25, tr_q75, color="#fee08b", alpha=0.35, label=f"IQR ({tr_q25:.1f}–{tr_q75:.1f}%)")
    ax2.hist(trimmed_pct, bins=bins, color="#fdae61", edgecolor="#8c510a", linewidth=0.45, alpha=0.92)
    ax2.axvline(tr_med, color="#b35806", ls="--", lw=1.6, label=f"Median ({tr_med:.1f}%)")
    ax2.set_xlim(0, 100)
    ax2.set_xlabel("% of domain retained", fontsize=9.8)
    ax2.set_ylabel("Domain–isoform pairs", fontsize=9.8)
    ax2.set_title(f"Trimmed retention (n = {counts['trimmed']:,})", fontsize=10.8, fontweight="bold", pad=8)
    ax2.legend(loc="upper left", fontsize=8.8, frameon=False)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    for ext in ("png", "pdf"):
        fig.savefig(out_dir / f"Fig1C_intact_skipped_trimmed.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)
    return {
        "n_comparisons": len(m),
        "intact_n": int(counts["intact"]),
        "intact_pct": round(float(pct["intact"]), 2),
        "trimmed_n": int(counts["trimmed"]),
        "trimmed_pct": round(float(pct["trimmed"]), 2),
        "skipped_n": int(counts["skipped"]),
        "skipped_pct": round(float(pct["skipped"]), 2),
        "frameshifted_n": int(counts["frameshifted"]),
        "frameshifted_pct": round(float(pct["frameshifted"]), 2),
        "trimmed_median_retained_pct": round(tr_med, 2),
        "trimmed_iqr_lo_pct": round(tr_q25, 2),
        "trimmed_iqr_hi_pct": round(tr_q75, 2),
    }


def make_fig1d(dom: pd.DataFrame, out_dir: Path, label: str):
    var = dom[dom.variable]
    fam = (var.groupby("pfam_id")
           .agg(clan=("clan_name", "first"),
                n_var=("domain_id", "size"),
                frac_intact=("frac_conserved", "mean"),
                skip_frac=("excision_frac", "mean"),
                med_exons=("n_exons", "median"))
           .reset_index())
    fam = fam[fam.n_var >= 15]
    rho, p = spearmanr(fam.med_exons, fam.skip_frac)

    vv = var.copy()
    vv["ebin"] = np.minimum(vv.n_exons.fillna(0).astype(int), 10)
    bins = (vv[vv.ebin >= 1].groupby("ebin")
            .agg(skip=("excision_frac", "mean"),
                 trim=("trim_frac", "mean"),
                 fs=("frameshift_frac", "mean"),
                 ndom=("domain_id", "size"))
            .reindex(range(1, 11)))

    # Representative Pfam families present in Fig 1D (n_var >= 15)
    # (pfam_id -> display label, offset in points)
    annotated = [
        ("PF00096", "C2H2-zf", (14, 4)),
        ("PF00057", "LDL-R_A", (16, -2)),
        ("PF12661", "hEGF", (16, -15)),
        ("PF00069", "Pkinase", (10, 14)),
        ("PF00071", "Ras", (-34, 14)),
        ("PF00106", "NADP-Rossmann", (-66, -14)),
        ("PF00022", "Actin", (-42, -16)),
        ("PF07690", "MFS", (8, -14)),
        ("PF00067", "P450", (12, 24)),
    ]

    fig = plt.figure(figsize=(9, 8), constrained_layout=True)
    gs = fig.add_gridspec(2, 1, height_ratios=[0.32, 1.0])
    axb = fig.add_subplot(gs[0])
    axs = fig.add_subplot(gs[1], sharex=axb)

    x = np.arange(1, 11)
    w = x * 0.085
    axb.bar(x, bins.skip, width=w, color="#d73027", label="Skipped")
    axb.bar(x, bins.trim, width=w, bottom=bins.skip, color="#fee08b", label="Trimmed")
    axb.bar(x, bins.fs, width=w, bottom=bins.skip + bins.trim, color="#7b3294", label="Frameshifted")
    for xi, n in zip(x, bins.ndom):
        if np.isfinite(n):
            axb.text(xi, 1.03, f"{int(n):,}", rotation=90, ha="center", va="bottom", fontsize=6.5)
    axb.set_ylim(0, 1.58)
    axb.set_yticks([0, 0.5, 1])
    axb.set_ylabel("Altered\nfraction")
    axb.legend(fontsize=8.5, loc="upper center", ncol=3, frameon=False)
    axb.tick_params(labelbottom=False)
    axb.set_title("Altered isoforms by exon count", fontsize=11, fontweight="bold")

    # Log-scaled marker radius so families across 15..1,800+ domains are visually resolved
    def size_fn(n):
        r = 3.8 + 6.0 * (np.log10(np.asarray(n, dtype=float)) - 1.0)
        return r ** 2

    fam_plot = fam.sort_values("n_var", ascending=False)
    sz = size_fn(fam_plot.n_var)
    sc = axs.scatter(fam_plot.med_exons, fam_plot.skip_frac, s=sz, c=fam_plot.frac_intact,
                     cmap="viridis", vmin=0.50, vmax=0.85,
                     edgecolor="none", linewidth=0, alpha=0.88)
    axs.set_xscale("log")
    axs.set_xticks(x)
    axs.set_xticklabels([str(i) if i < 10 else "10+" for i in x])
    axs.minorticks_off()
    axs.set_xlabel("Median exons per family")
    axs.set_ylabel("Skipped fraction")
    p_txt = f"p = {p:.1e}" if p >= 1e-100 else "p < 1e-100"
    axs.text(0.60, 0.90, f"r = {rho:.2f}, {p_txt}", transform=axs.transAxes, fontsize=10)
    cb = fig.colorbar(sc, ax=axs, fraction=0.045, pad=0.02)
    cb.set_label("Intact fraction")

    for pf_id, lbl, (dx, dy) in annotated:
        sub = fam[fam.pfam_id == pf_id]
        if len(sub):
            r = sub.iloc[0]
            axs.annotate(
                lbl, (r.med_exons, r.skip_frac),
                xytext=(dx, dy), textcoords="offset points", fontsize=8.5,
                arrowprops=dict(arrowstyle="-", color="#555555", lw=0.6, shrinkA=0, shrinkB=3),
            )

    for nv in (20, 50, 200, 1000):
        axs.scatter([], [], s=size_fn(nv), c="0.6", edgecolor="none",
                    linewidth=0, label=f"{nv}")
    axs.legend(title="Domains / family", loc="lower left", labelspacing=1.3,
               borderpad=0.9, fontsize=8, title_fontsize=8.5, frameon=False)

    for ext in ("png", "pdf"):
        fig.savefig(out_dir / f"Fig1D_two_modes_scatter.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)
    return {
        "n_domains": len(dom),
        "n_variable_domains": int(dom.variable.sum()),
        "n_families_ge15": len(fam),
        "fig1d_spearman_rho": round(float(rho), 4),
        "fig1d_spearman_p": f"{p:.3e}",
        "single_exon_skip_frac": round(float(bins.loc[1, "skip"]), 4),
        "exon10plus_skip_frac": round(float(bins.loc[10, "skip"]), 4),
    }


def make_fig_s_length_controlled(dom: pd.DataFrame, out_dir: Path, label: str):
    """Supp Fig - Domain length-controlled exon-architecture analysis."""
    var = dom[dom.variable & dom.n_exons.notna() & dom.domain_aa.notna()].copy()
    var["ebin5"] = np.minimum(var.n_exons.astype(int), 5)

    # Partial Spearman correlations across all variable domains
    r_ex_sk, _ = spearmanr(var.n_exons, var.excision_frac)
    r_aa_sk, _ = spearmanr(var.domain_aa, var.excision_frac)
    r_ex_aa, _ = spearmanr(var.n_exons, var.domain_aa)
    partial_ex_given_aa = (r_ex_sk - r_ex_aa * r_aa_sk) / np.sqrt((1 - r_ex_aa**2) * (1 - r_aa_sk**2))
    partial_aa_given_ex = (r_aa_sk - r_ex_aa * r_ex_sk) / np.sqrt((1 - r_ex_aa**2) * (1 - r_ex_sk**2))

    strata = [
        ("<60 aa", 0, 60, "#2b83ba", "o"),
        ("60–120 aa", 60, 120, "#d7191c", "o"),
        ("120–240 aa", 120, 240, "#fdae61", "o"),
        (">240 aa", 240, 1e9, "#7b3294", "o"),
    ]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.6))

    # Panel A: Skipped fraction vs exon count within each fixed domain-length stratum
    ex_labels = ["1", "2", "3", "4", "5+"]
    for s_lbl, lo, hi, col, mk in strata:
        sub = var[(var.domain_aa >= lo) & (var.domain_aa < hi)]
        xs, ys, errs = [], [], []
        for eb in range(1, 6):
            g = sub[sub.ebin5 == eb].excision_frac
            if len(g) >= 25:
                xs.append(eb)
                ys.append(g.mean() * 100)
                errs.append(1.96 * g.std(ddof=1) / np.sqrt(len(g)) * 100)
        ax1.errorbar(
            xs, ys, yerr=errs, color=col, marker=mk, markersize=6.5,
            markeredgecolor="none", markeredgewidth=0, lw=2.0,
            capsize=3, label=f"{s_lbl} (n={len(sub):,})",
        )
    ax1.set_xticks(range(1, 6))
    ax1.set_xticklabels(ex_labels, fontsize=9.5)
    ax1.set_ylim(0, 105)
    ax1.set_xlabel("Exons per domain", fontsize=10)
    ax1.set_ylabel("Skipped (%)", fontsize=10)
    ax1.set_title("Exon effect within length bands", fontsize=10.5, fontweight="bold")
    ax1.legend(title="Domain length", loc="upper right", fontsize=8.3, title_fontsize=8.5, frameon=False)
    ax1.text(
        0.50, 0.50,
        f"Partial Spearman (n = {len(var):,}):\n"
        f"  exons | length: ρ = {partial_ex_given_aa:.2f}\n"
        f"  length | exons: ρ = {partial_aa_given_ex:.2f}",
        transform=ax1.transAxes, fontsize=8.4, va="center",
        bbox=dict(boxstyle="round,pad=0.35", fc="#f7f7f7", ec="#cccccc"),
    )
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    # Panel B: Exact fate breakdown at matched length (60-120 aa)
    mid = var[(var.domain_aa >= 60) & (var.domain_aa < 120)]
    mb = (mid.groupby("ebin5")
          .agg(skip=("excision_frac", "mean"),
               trim=("trim_frac", "mean"),
               fs=("frameshift_frac", "mean"),
               med_aa=("domain_aa", "median"),
               ndom=("domain_id", "size"))
          .reindex(range(1, 6)))
    x = np.arange(1, 6)
    ax2.bar(x, mb.skip * 100, width=0.58, color="#d73027", edgecolor="white", label="Skipped")
    ax2.bar(x, mb.trim * 100, width=0.58, bottom=mb.skip * 100, color="#fee08b", edgecolor="white", label="Trimmed")
    ax2.bar(x, mb.fs * 100, width=0.58, bottom=(mb.skip + mb.trim) * 100, color="#7b3294", edgecolor="white", label="Frameshifted")
    for xi, sk, tr, nd, maa in zip(x, mb.skip * 100, mb.trim * 100, mb.ndom, mb.med_aa):
        if sk >= 12:
            ax2.text(xi, sk / 2, f"{sk:.1f}%", ha="center", va="center", color="white", fontsize=8.8, fontweight="bold")
        if tr >= 12:
            ax2.text(xi, sk + tr / 2, f"{tr:.1f}%", ha="center", va="center", color="#222222", fontsize=8.8, fontweight="bold")
        ax2.text(xi, 102, f"n={int(nd):,}\n({maa:.0f} aa)", ha="center", va="bottom", fontsize=7.6)
    ax2.set_xticks(x)
    ax2.set_xticklabels(ex_labels, fontsize=9.5)
    ax2.set_ylim(0, 122)
    ax2.set_yticks([0, 20, 40, 60, 80, 100])
    ax2.set_xlabel("Exons per domain", fontsize=10)
    ax2.set_ylabel("Altered isoforms (%)", fontsize=10)
    ax2.set_title(f"60–120 aa domains (n = {len(mid):,})", fontsize=10.5, fontweight="bold")
    ax2.legend(loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=3, frameon=False, fontsize=8.8)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    fig.suptitle("Exon count vs. domain length", fontsize=11.5, fontweight="bold", y=1.02)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(out_dir / f"FigS4_length_controlled_exons.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)
    return {
        "supp_partial_rho_exons_given_len": round(float(partial_ex_given_aa), 4),
        "supp_partial_rho_len_given_exons": round(float(partial_aa_given_ex), 4),
        "supp_len60_120_n": len(mid),
        "supp_len60_120_1ex_skip_pct": round(float(mb.loc[1, "skip"] * 100), 2),
        "supp_len60_120_2ex_skip_pct": round(float(mb.loc[2, "skip"] * 100), 2),
        "supp_len60_120_3ex_skip_pct": round(float(mb.loc[3, "skip"] * 100), 2),
        "supp_len60_120_4ex_skip_pct": round(float(mb.loc[4, "skip"] * 100), 2),
        "supp_len60_120_5plus_skip_pct": round(float(mb.loc[5, "skip"] * 100), 2),
    }


def load_matched_cds_exons(gtf_path: Path, complete_cds_only: bool):
    """Parse CDS exons from Ensembl GTF restricted to protein_coding (and complete CDS if requested)."""
    valid_tids = set()
    rows = []
    opener = gzip.open if str(gtf_path).endswith(".gz") else open
    with opener(gtf_path, "rt") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            if f[2] == "transcript":
                if 'transcript_biotype "protein_coding"' not in f[8]:
                    continue
                if complete_cds_only and any(
                    tag in f[8] for tag in ('tag "cds_start_NF"', 'tag "cds_end_NF"',
                                            'tag "mRNA_start_NF"', 'tag "mRNA_end_NF"')
                ):
                    continue
                a = dict(ATTR.findall(f[8]))
                if "transcript_id" in a:
                    valid_tids.add(a["transcript_id"])
            elif f[2] == "CDS":
                a = dict(ATTR.findall(f[8]))
                tid = a.get("transcript_id")
                pid = a.get("protein_id")
                if tid in valid_tids and pid:
                    rows.append((pid, f[6], int(f[3]), int(f[4])))
    ex = pd.DataFrame(rows, columns=["protein_id", "strand", "start", "end"])
    ex["length"] = ex.end - ex.start + 1
    ex["gpos"] = np.where(ex.strand == "+", ex.start, -ex.end)
    ex = ex.sort_values(["protein_id", "gpos"])
    ex["rank"] = ex.groupby("protein_id").cumcount()
    ex["nexon"] = ex.groupby("protein_id").start.transform("size")
    ex["is_terminal"] = (ex["rank"] == 0) | (ex["rank"] == ex.nexon - 1)
    ex["mod3"] = ex.length % 3
    return ex


def compute_fig1e_stats(dom: pd.DataFrame, intervals_path: Path, ex: pd.DataFrame):
    """Compute reading-frame preservation statistics for Fig 1E (Internal vs. Terminal)."""
    gi = pd.read_csv(intervals_path, sep="\t").rename(columns={"source_protein_id": "protein_id"})
    gi["mid"] = (gi.genomic_start + gi.genomic_end) / 2
    exsub = ex[ex.protein_id.isin(gi.protein_id.unique())][
        ["protein_id", "start", "end", "is_terminal", "mod3"]
    ]
    hit = gi[["domain_id", "protein_id", "mid"]].merge(exsub, on="protein_id")
    hit = hit[(hit.mid >= hit.start) & (hit.mid <= hit.end)].copy()
    hit["exon_key"] = hit.protein_id + ":" + hit.start.astype(str) + "-" + hit.end.astype(str)
    hit = hit.merge(dom[["domain_id", "clan_name", "single_exon", "excision_frac"]],
                    on="domain_id", how="left")
    skc = hit[(hit.single_exon) & (hit.excision_frac >= 0.8)]
    skc = skc.drop_duplicates(["clan_name", "exon_key"])

    def modcomp(mod3):
        return mod3.value_counts(normalize=True).reindex([0, 1, 2]).fillna(0.0)

    def comp_by_clan(sub, minn):
        sub_named = sub[sub.clan_name.fillna("") != ""]
        c = sub_named.groupby("clan_name").mod3.value_counts(normalize=True).unstack(fill_value=0)
        for k in (0, 1, 2):
            if k not in c:
                c[k] = 0.0
        c = c[[0, 1, 2]]
        c["n"] = sub_named.groupby("clan_name").size()
        return c[c.n >= minn].sort_values(0, ascending=False)

    panels = {
        "internal": (skc[~skc.is_terminal], ex[~ex.is_terminal], 5),
        "terminal": (skc[skc.is_terminal], ex[ex.is_terminal], 5),
    }
    stats = {"fig1e_clean_toggle_exons": len(skc)}
    for key, (sub, bgex, minn) in panels.items():
        cl = comp_by_clan(sub, minn)
        aggr = modcomp(sub.mod3)
        bg = modcomp(bgex.mod3)
        a = int((sub.mod3 == 0).sum())
        b = len(sub) - a
        c = int((bgex.mod3 == 0).sum())
        d = len(bgex) - c
        orr, pval = fisher_exact([[a, b], [c, d]])
        stats[f"fig1e_{key}_clans"] = len(cl)
        stats[f"fig1e_{key}_skipped_sym_pct"] = round(float(aggr[0] * 100), 2)
        stats[f"fig1e_{key}_bg_sym_pct"] = round(float(bg[0] * 100), 2)
        stats[f"fig1e_{key}_OR"] = round(float(orr), 3)
        stats[f"fig1e_{key}_p"] = f"{pval:.3e}"
    return stats


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--master", required=True, type=Path)
    ap.add_argument("--intervals", required=True, type=Path)
    ap.add_argument("--gtf", required=True, type=Path)
    ap.add_argument("--out-fig-dir", required=True, type=Path)
    ap.add_argument("--out-stats", required=True, type=Path)
    ap.add_argument("--label", default="Complete CDS only")
    ap.add_argument("--complete-cds-only", action="store_true")
    args = ap.parse_args()

    main_dir = args.out_fig_dir / "main"
    supp_dir = args.out_fig_dir / "supp"
    main_dir.mkdir(parents=True, exist_ok=True)
    supp_dir.mkdir(parents=True, exist_ok=True)
    args.out_stats.parent.mkdir(parents=True, exist_ok=True)

    print(f"=== Generating figures for {args.label} ===")
    m, dom = build_per_domain(args.master, args.intervals)
    stats = {"dataset": args.label}
    stats.update(make_fig1c(m, main_dir, args.label))
    stats.update(make_fig1d(dom, main_dir, args.label))
    stats.update(make_fig_s_length_controlled(dom, supp_dir, args.label))
    ex = load_matched_cds_exons(args.gtf, complete_cds_only=args.complete_cds_only)
    stats.update(compute_fig1e_stats(dom, args.intervals, ex))

    pd.DataFrame([stats]).to_csv(args.out_stats, sep="\t", index=False)
    for k, v in stats.items():
        print(f"  {k}: {v}")


if __name__ == "__main__":
    main()
