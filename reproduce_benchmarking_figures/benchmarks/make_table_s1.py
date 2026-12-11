"""Build Supplementary Table S1 - per-tool, per-category agreement with fastCDS.

Reads the per-category agreement tables written by classify_external.py, one
pair per tool: the exon-level table (every CDS block must match) and the
span-level table (--envelope-only: chrom, first base, last base). Each tool is
compared with fastCDS re-indexed on the tool's own Ensembl release.

Two tables are written:

  --out          the paper table. One column per tool: exact agreement as a
                 percentage of the queries the tool mapped, at exon level, or
                 at span level for tools that only report a span (TransVar).
                 Tools that do not map every query get a second column with
                 the number mapped.
  --out-detail   every count behind it: per tool, level and category, the
                 exact, off (<= 2 nt total length difference), structural,
                 not-mapped counts and both percentages.

The categories are the nine exclusive strata of sample_validation_queries.py.

Usage:
    python make_table_s1.py \
        --tool ensembldb       agree_ensembldb_exon.tsv       agree_ensembldb_span.tsv \
        --tool GenomicFeatures agree_genomicfeatures_exon.tsv agree_genomicfeatures_span.tsv \
        --tool TransVar        agree_transvar_exon.tsv        agree_transvar_span.tsv  --span-only TransVar \
        --tool "Ensembl REST"  agree_rest_exon.tsv            agree_rest_span.tsv \
        --tool "UniProt"       agree_uniprot_exon.tsv         agree_uniprot_span.tsv \
        --out table_S1_agreement.tsv --out-detail table_S1_detail.tsv
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

CATEGORY_ORDER = [
    "single_exon_domain", "multi_exon_domain", "codon_split_boundary",
    "plus_strand_gene", "minus_strand_gene", "cds_incomplete",
    "selenoprotein", "single_exon_gene", "many_exon_gene", "OVERALL",
]


def read_agreement(path: Path) -> dict:
    """category -> row dict from a classify_external.py agreement table."""
    with open(path) as f:
        lines = [ln for ln in f if not ln.startswith("#")]
    return {r["category"]: r for r in csv.DictReader(lines, delimiter="\t")}


def counts(row: dict) -> dict:
    n = int(row["n"])
    exact, off = int(row["exact_match"]), int(row["off_by_one"])
    struct = int(row["structural_mismatch"]) + int(row.get("different_locus", 0))
    nomap = int(row["only_fastCDS"]) + int(row["neither_mapped"])
    mapped = n - nomap
    return dict(n=n, exact=exact, off=off, structural=struct, not_mapped=nomap,
                mapped=mapped,
                pct_of_all=100 * exact / n if n else float("nan"),
                pct_of_mapped=100 * exact / mapped if mapped else float("nan"))


def fmt_pct(x: float) -> str:
    if x != x:
        return "NA"
    if x == 100:
        return "100"
    return f"{x:.1f}"


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--tool", nargs=3, action="append", required=True,
                    metavar=("NAME", "EXON_TABLE", "SPAN_TABLE"))
    ap.add_argument("--span-only", nargs="*", default=[],
                    help="Tools that report one span per query; scored at span level")
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--out-detail", required=True, type=Path)
    a = ap.parse_args()

    tools = [(name, read_agreement(Path(e)), read_agreement(Path(s)))
             for name, e, s in a.tool]

    detail = [["tool", "level", "category", "n", "mapped", "exact", "off_le2nt",
               "structural_or_other_locus", "different_locus", "not_mapped",
               "exact_pct_of_mapped", "exact_pct_of_all"]]
    for name, ex, sp in tools:
        for level, tbl in (("exon", ex), ("span", sp)):
            for cat in CATEGORY_ORDER:
                if cat in tbl:
                    c = counts(tbl[cat])
                    detail.append([name, level, cat, c["n"], c["mapped"], c["exact"],
                                   c["off"], c["structural"],
                                   int(tbl[cat].get("different_locus", 0)), c["not_mapped"],
                                   f"{c['pct_of_mapped']:.2f}", f"{c['pct_of_all']:.2f}"])
    with open(a.out_detail, "w") as f:
        for r in detail:
            f.write("\t".join(map(str, r)) + "\n")

    header = ["category", "n"]
    partial = set()
    for name, ex, sp in tools:
        level = "span" if name in a.span_only else "exon"
        header.append(f"{name} %" + (" (span)" if level == "span" else ""))
        tbl = sp if level == "span" else ex
        if counts(tbl["OVERALL"])["not_mapped"]:
            partial.add(name)
            header.append(f"{name} mapped")
    rows = [header]
    for cat in CATEGORY_ORDER:
        n = counts(tools[0][1][cat])["n"]
        row = [cat, f"{n:,}"]
        for name, ex, sp in tools:
            tbl = sp if name in a.span_only else ex
            c = counts(tbl[cat])
            row.append(fmt_pct(c["pct_of_mapped"]))
            if name in partial:
                row.append(f"{c['mapped']:,}")
        rows.append(row)
    with open(a.out, "w") as f:
        for r in rows:
            f.write("\t".join(r) + "\n")

    widths = [max(len(r[i]) for r in rows) for i in range(len(header))]
    for r in rows:
        print("  ".join(c.ljust(w) for c, w in zip(r, widths)))
    print(f"\nwrote {a.out} and {a.out_detail}")


if __name__ == "__main__":
    main()
