#!/usr/bin/env python3
"""Step 2 - Build the protein-coding isoform universe from Ensembl GTF.

Keeps protein_coding transcripts with complete annotated CDS (excluding partial
cds_start_NF / cds_end_NF / mRNA_start_NF / mRNA_end_NF models so incomplete
annotation ends are not mistaken for splicing), filters to genes with >= 2
coding isoforms, and picks one reference isoform per gene (MANE Select >
Ensembl canonical > longest CDS).
"""
import argparse
import gzip
import re
from collections import defaultdict
from pathlib import Path

ATTR = re.compile(r'(\w+) "([^"]*)"')


def attrs(field):
    return dict(ATTR.findall(field))


def opener(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def pick_reference(isoforms):
    """MANE Select > Ensembl canonical > longest CDS."""
    for r in isoforms:
        if r["is_mane_select"]:
            return r["protein_id"], "mane_select"
    for r in isoforms:
        if r["is_ensembl_canonical"]:
            return r["protein_id"], "ensembl_canonical"
    longest = max(isoforms, key=lambda r: (r["cds_len"], r["transcript_id"]))
    return longest["protein_id"], "longest_cds"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gtf", required=True, type=Path)
    ap.add_argument("--out-isoforms", required=True, type=Path)
    ap.add_argument("--out-genes", required=True, type=Path)
    ap.add_argument("--min-isoforms", type=int, default=2)
    args = ap.parse_args()

    tx = {}
    cds_segs = defaultdict(list)   # transcript_id -> [(start, end, phase)]
    protein = {}

    with opener(args.gtf) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            c = line.rstrip("\n").split("\t")
            if len(c) < 9:
                continue
            if c[2] == "transcript":
                a = attrs(c[8])
                if a.get("transcript_biotype") != "protein_coding":
                    continue
                cds_start_nf = 'tag "cds_start_NF"' in c[8]
                cds_end_nf = 'tag "cds_end_NF"' in c[8]
                mrna_start_nf = 'tag "mRNA_start_NF"' in c[8]
                mrna_end_nf = 'tag "mRNA_end_NF"' in c[8]
                tx[a["transcript_id"]] = dict(
                    gene_id=a.get("gene_id", ""),
                    gene_name=a.get("gene_name", ""),
                    transcript_id=a["transcript_id"],
                    chrom=c[0],
                    strand=c[6],
                    is_mane_select='tag "MANE_Select"' in c[8],
                    is_ensembl_canonical='tag "Ensembl_canonical"' in c[8],
                    cds_start_nf=cds_start_nf,
                    cds_end_nf=cds_end_nf,
                    mrna_start_nf=mrna_start_nf,
                    mrna_end_nf=mrna_end_nf,
                    is_complete_cds=not (cds_start_nf or cds_end_nf or mrna_start_nf or mrna_end_nf),
                )
            elif c[2] == "CDS":
                a = attrs(c[8])
                tid = a.get("transcript_id")
                if tid is None:
                    continue
                phase = int(c[7]) if c[7] in ("0", "1", "2") else 0
                cds_segs[tid].append((int(c[3]), int(c[4]), phase))
                if "protein_id" in a:
                    protein.setdefault(tid, a["protein_id"])

    by_gene = defaultdict(list)
    n_incomplete_dropped = 0
    for tid, rec in tx.items():
        segs = cds_segs.get(tid)
        if not segs or not protein.get(tid):
            continue
        if not rec["is_complete_cds"]:
            n_incomplete_dropped += 1
            continue
        segs.sort(key=lambda x: x[0], reverse=(rec["strand"] == "-"))
        first_phase = segs[0][2]
        rec = dict(
            rec,
            protein_id=protein[tid],
            cds_len=sum(e - s + 1 for s, e, _ in segs),
            n_cds_exons=len(segs),
            cds_start_phase=first_phase,
        )
        by_gene[rec["gene_id"]].append(rec)

    multi = {g: v for g, v in by_gene.items() if len(v) >= args.min_isoforms}

    cols = [
        "gene_id", "gene_name", "transcript_id", "protein_id", "chrom", "strand",
        "is_mane_select", "is_ensembl_canonical", "is_complete_cds",
        "cds_start_nf", "cds_end_nf", "cds_start_phase", "cds_len", "n_cds_exons",
    ]
    args.out_isoforms.parent.mkdir(parents=True, exist_ok=True)
    args.out_genes.parent.mkdir(parents=True, exist_ok=True)

    with open(args.out_isoforms, "w") as out:
        out.write("\t".join(cols) + "\n")
        for g in sorted(multi):
            for r in sorted(multi[g], key=lambda x: x["transcript_id"]):
                out.write("\t".join(str(r[k]) for k in cols) + "\n")

    with open(args.out_genes, "w") as out:
        out.write("gene_id\tgene_name\tn_isoforms\tsource_protein_id\tsource_basis\n")
        for g in sorted(multi):
            v = multi[g]
            src, basis = pick_reference(v)
            out.write(f"{g}\t{v[0]['gene_name']}\t{len(v)}\t{src}\t{basis}\n")

    n_iso = sum(len(v) for v in multi.values())
    print(f"coding isoforms (complete CDS): {n_iso:,}  genes (2+ isoforms): {len(multi):,}  "
          f"excluded_incomplete_cds: {n_incomplete_dropped:,}")


if __name__ == "__main__":
    main()
