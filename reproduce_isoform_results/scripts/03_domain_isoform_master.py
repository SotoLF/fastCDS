#!/usr/bin/env python3
"""Step 3 - Map & validate Pfam domains across a gene's isoforms with fastCDS 2.5.0.

Key improvements vs the pre-2.5.0 pipeline:
  1. Uses fastCDS 2.5.0 output schema (input_id, gtf_exon_number,
     feature_genomic_start/end, cds_nt_start on coding_overlap rows).
  2. Validates mapped source domains and target isoforms against the reference
     genome and Ensembl peptide FASTA using `Mapper.validate()`, reporting and
     filtering out proteins whose genomic translation disagrees with the
     annotated peptide (`genome_vs_protein != "ok"`).
  3. Accounts for GTF 5'-incomplete CDS start phase (lead = (3 - cds_start_phase) % 3)
     on BOTH the source and target isoforms when testing reading-frame preservation.
  4. Guards against cross-chromosome overlaps.

Outputs:
  --out-master      one row per (domain, non-reference isoform)
  --out-intervals   one row per domain coding-exon segment
  --out-val-dir     (optional) directory to save `fastCDS validate` tables
"""
import argparse
import shutil
from pathlib import Path

import pandas as pd
import fastCDS as fc

CONSERVED_T, PARTIAL_T = 0.80, 0.50


def conservation_class(inframe_coverage):
    if inframe_coverage >= CONSERVED_T:
        return "conserved"
    if inframe_coverage >= PARTIAL_T:
        return "partial"
    return "lost"


def codon_lead(phase: int) -> int:
    """Matches fastCDS domain_mapper.cpp::codon_lead: (3 - phase % 3) % 3."""
    return (3 - (int(phase) % 3)) % 3


def cds_at(g: int, G0: int, G1: int, Clo: int, strand: str) -> int:
    """1-based CDS-nt coordinate of genomic base g inside CDS exon [G0, G1]."""
    return Clo + (g - G0) if strand == "+" else Clo + (G1 - g)


def score(segs, strand, src_lead, target_cds, tgt_lead):
    """Return (domain_bp, covered_bp, inframe_bp) for one domain vs one isoform.

    Two isoforms read a shared genomic base `lo` in the same codon frame iff:
        ((target_cds_nt + target_lead) - (source_cds_nt + source_lead)) % 3 == 0.
    """
    domain_bp = sum(g1 - g0 + 1 for g0, g1, _ in segs)
    covered = inframe = 0
    for g0, g1, clo in segs:
        for G0, G1, Clo in target_cds:
            lo, hi = max(g0, G0), min(g1, G1)
            if hi < lo:
                continue
            n = hi - lo + 1
            covered += n
            src_pos = cds_at(lo, g0, g1, clo, strand) + src_lead
            tgt_pos = cds_at(lo, G0, G1, Clo, strand) + tgt_lead
            if (tgt_pos - src_pos) % 3 == 0:
                inframe += n
    return domain_bp, covered, inframe


def load_clans(path):
    """Pfam-A.clans.tsv: pfam_acc, clan_acc, clan_name, pfam_name, description.
    Singleton Pfam families with no clan fall back to their own pfam_id."""
    c = pd.read_csv(path, sep="\t", header=None,
                    names=["pfam_id", "clan_acc", "clan_name", "pfam_name", "desc"])
    return (dict(zip(c.pfam_id, c.clan_acc.fillna(c.pfam_id))),
            dict(zip(c.pfam_id, c.clan_name.fillna(c.pfam_id))))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--isoforms", required=True, type=Path)
    ap.add_argument("--genes", required=True, type=Path)
    ap.add_argument("--pfam-meta", required=True, type=Path)
    ap.add_argument("--clans", required=True, type=Path)
    ap.add_argument("--index", required=True)
    ap.add_argument("--genome", type=Path, default=None,
                    help="Uncompressed genome FASTA for fastCDS validate")
    ap.add_argument("--proteins", type=Path, default=None,
                    help="Reference protein FASTA (.fa/.fa.gz) for fastCDS validate")
    ap.add_argument("--out-val-dir", type=Path, default=None,
                    help="Optional directory to keep validation tables")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--out-master", required=True, type=Path)
    ap.add_argument("--out-intervals", required=True, type=Path)
    args = ap.parse_args()

    genes = pd.read_csv(args.genes, sep="\t")
    isos = pd.read_csv(args.isoforms, sep="\t", dtype={"chrom": str})
    meta = pd.read_csv(args.pfam_meta, sep="\t")
    clan_acc, clan_name = load_clans(args.clans)

    source_of = dict(zip(genes.gene_id, genes.source_protein_id))
    name_of = dict(zip(genes.gene_id, genes.gene_name))
    ensp2gene = dict(zip(isos.protein_id, isos.gene_id))
    ensp2complete = dict(zip(isos.protein_id, isos.is_complete_cds))
    ref_set = set(genes.source_protein_id)

    mp = fc.Mapper(args.index, threads=args.threads)

    # ---- 1. Map Pfam domains on the reference isoforms ----
    sd = meta[meta.protein_id.isin(ref_set)].copy()
    qid2pfam = dict(zip(sd.query_id, sd.pfam_id))
    qid2ensp = dict(zip(sd.query_id, sd.protein_id))
    src_q = [{"protein_id": r.protein_id, "aa_start": int(r.aa_start),
              "aa_end": int(r.aa_end), "domain_id": r.query_id}
             for r in sd.itertuples()]
    print(f"domains to project: {len(src_q):,}", flush=True)

    res_src = mp.map_batch(src_q, output="coding", keep_outputs=True)
    src_phase = dict(zip(res_src.summary.protein_id,
                         res_src.summary.cds_start_phase.fillna(0).astype(int)))
    n_unmapped = len(res_src.unmapped) if res_src.unmapped is not None else 0
    print(f"mapped source domains: {len(res_src.summary):,}  unmapped/refused: {n_unmapped:,}", flush=True)

    # ---- 2. Map CDS structure of every non-reference isoform ----
    tgt = isos[isos.protein_id != isos.gene_id.map(source_of)]
    tgt_q = [{"protein_id": e, "domain_id": e} for e in tgt.protein_id.unique()]
    print(f"isoforms to read: {len(tgt_q):,}", flush=True)
    res_tgt = mp.map_batch(tgt_q, output="coding", keep_outputs=True)
    tgt_phase = dict(zip(res_tgt.summary.protein_id,
                         res_tgt.summary.cds_start_phase.fillna(0).astype(int)))

    # ---- 3. Validate source domains & target isoforms with fastCDS validate ----
    bad_proteins: set[str] = set()
    try:
        if args.genome is not None and args.proteins is not None:
            val_src_dir = (args.out_val_dir / "source_domains") if args.out_val_dir else False
            val_tgt_dir = (args.out_val_dir / "target_isoforms") if args.out_val_dir else False
            print("running fastCDS validate on source domains ...", flush=True)
            val_src = mp.validate(
                res_src, genome=args.genome, proteins=args.proteins,
                no_placements=True, keep_outputs=val_src_dir,
            )
            print(f"  source validate: {val_src}", flush=True)
            print("running fastCDS validate on target isoforms ...", flush=True)
            val_tgt = mp.validate(
                res_tgt, genome=args.genome, proteins=args.proteins,
                no_placements=True, keep_outputs=val_tgt_dir,
            )
            print(f"  target validate: {val_tgt}", flush=True)

            for vdf in (val_src.transcripts, val_tgt.transcripts):
                if not vdf.empty and "genome_vs_protein" in vdf.columns:
                    flagged = vdf[vdf["genome_vs_protein"].isin(["substitution", "indel"])]
                    bad_proteins.update(flagged["protein_id"].astype(str))
            print(f"  validated proteins excluded (genome_vs_protein != ok): {len(bad_proteins)}", flush=True)
    finally:
        for r_tmp in (res_src, res_tgt):
            if r_tmp.out_dir:
                shutil.rmtree(r_tmp.out_dir, ignore_errors=True)

    # ---- 4. Write validated domain coding segments ----
    seg = res_src.cds_segments
    seg = seg[seg.overlaps_domain == "coding_overlap"].copy()
    if bad_proteins:
        seg = seg[~seg.protein_id.isin(bad_proteins)].copy()

    gi = pd.DataFrame({
        "domain_id": seg.input_id,
        "pfam_id": seg.input_id.map(qid2pfam),
        "clan": seg.input_id.map(lambda q: clan_acc.get(qid2pfam.get(q, ""), "")),
        "clan_name": seg.input_id.map(lambda q: clan_name.get(qid2pfam.get(q, ""), "")),
        "gene_name": seg.protein_id.map(lambda p: name_of.get(ensp2gene.get(p, ""), "")),
        "source_protein_id": seg.protein_id,
        "chrom": seg.chrom.astype(str),
        "strand": seg.strand,
        "exon_number": seg.gtf_exon_number.astype(int),
        "genomic_start": seg.feature_genomic_start.astype(int),
        "genomic_end": seg.feature_genomic_end.astype(int),
    })
    gi["seg_bp"] = gi.genomic_end - gi.genomic_start + 1
    args.out_intervals.parent.mkdir(parents=True, exist_ok=True)
    gi.to_csv(args.out_intervals, sep="\t", index=False)
    print(f"wrote {len(gi):,} coding segments across {gi.domain_id.nunique():,} domains -> {args.out_intervals}", flush=True)

    dom_by_gene = {}
    for did, g in seg.groupby("input_id"):
        sp = qid2ensp.get(did)
        gene = ensp2gene.get(sp)
        if not gene:
            continue
        segs = list(zip(g.feature_genomic_start.astype(int),
                        g.feature_genomic_end.astype(int),
                        g.cds_nt_start.astype(int)))
        dom_by_gene.setdefault(gene, []).append((did, dict(
            chrom=str(g.chrom.iloc[0]),
            strand=g.strand.iloc[0],
            src_lead=codon_lead(src_phase.get(sp, 0)),
            segs=segs,
        )))

    cds = res_tgt.cds_segments
    if bad_proteins:
        cds = cds[~cds.protein_id.isin(bad_proteins)]
    tgt_cds = {}
    for ensp, g in cds.groupby("protein_id"):
        tgt_cds[ensp] = (
            str(g.chrom.iloc[0]),
            codon_lead(tgt_phase.get(ensp, 0)),
            list(zip(g.feature_genomic_start.astype(int),
                     g.feature_genomic_end.astype(int),
                     g.cds_nt_start.astype(int))),
        )
    tgt_by_gene = {}
    for gene, ensp in tgt[["gene_id", "protein_id"]].itertuples(index=False):
        if ensp in tgt_cds:
            tgt_by_gene.setdefault(gene, []).append(ensp)

    # ---- 5. Score each domain against each non-reference isoform of its gene ----
    rows = []
    for gene, doms in dom_by_gene.items():
        for ensp in tgt_by_gene.get(gene, []):
            t_chrom, t_lead, target = tgt_cds[ensp]
            for did, d in doms:
                if d["chrom"] != t_chrom:
                    domain_bp = sum(g1 - g0 + 1 for g0, g1, _ in d["segs"])
                    covered = inframe = 0
                else:
                    domain_bp, covered, inframe = score(
                        d["segs"], d["strand"], d["src_lead"], target, t_lead
                    )
                if domain_bp == 0:
                    continue
                cov, ifc = covered / domain_bp, inframe / domain_bp
                pf = qid2pfam.get(did, "")
                sp = source_of.get(gene, "")
                rows.append((
                    did, pf, clan_acc.get(pf, ""), clan_name.get(pf, ""),
                    gene, name_of.get(gene, ""), sp, ensp,
                    ensp2complete.get(sp, True), ensp2complete.get(ensp, True),
                    src_phase.get(sp, 0), tgt_phase.get(ensp, 0),
                    domain_bp, covered, inframe, round(cov, 4), round(ifc, 4),
                    conservation_class(ifc),
                ))

    cols = [
        "domain_id", "pfam_id", "clan", "clan_name", "gene_id", "gene_name",
        "source_ensp", "isoform_id", "source_complete_cds", "isoform_complete_cds",
        "source_start_phase", "isoform_start_phase",
        "domain_bp", "covered_bp", "inframe_bp",
        "coverage", "inframe_coverage", "conservation_class",
    ]
    master = pd.DataFrame(rows, columns=cols)
    args.out_master.parent.mkdir(parents=True, exist_ok=True)
    master.to_csv(args.out_master, sep="\t", index=False)
    print(f"wrote {len(master):,} (domain, isoform) rows -> {args.out_master}", flush=True)
    print(master.conservation_class.value_counts().to_string(), flush=True)


if __name__ == "__main__":
    main()
