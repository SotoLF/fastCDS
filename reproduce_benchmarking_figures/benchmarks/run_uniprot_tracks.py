"""UniProt genomic mapping from its bulk genome annotation track, for when the
Proteins API /coordinates service is unavailable.

UniProt publishes the genome mapping of every isoform of the human reference
proteome as one BED12 file per release:
    https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/
        genome_annotation_tracks/UP000005640_9606_beds/UP000005640_9606_proteome.bed
Each row is one UniProt isoform on the genome; thickStart..thickEnd is the
coding part and the blocks are its exons. This is the mapping the /coordinates
endpoint serves, as a file.

Queries are ENSP ranges. Each ENSP is linked to a UniProt isoform with the
Ensembl_PRO rows of HUMAN_9606_idmapping.dat.gz. The coding bases of the
isoform's track row are listed 5' to 3' and the aa range is cut at nt
(start-1)*3 .. end*3, as matched/run_uniprot.py does with the API exon table.

An isoform can sit on several rows of the track (PAR copies on X and Y,
histone and other duplicated genes, one row per transcript). Every row is kept
and the one on the query protein's own locus is used: same chromosome and a
coding span that overlaps the ENSP's CDS span in the Ensembl GTF (--ensp-cds;
the overlap with the largest share wins). If no row is on that locus the query
is other_locus and is not scored, because UniProt then describes another copy
of the gene, not this protein.

Ensembl translations of CDS with an incomplete 5' end (cds_start_NF) and a
first-exon phase of 1 or 2 start with an X for the partial codon, which counts
as residue 1. UniProt sequences drop it, so the two residue numberings differ
by one there. Those queries are numbering_differs and are not scored.

The output also records how many ENSPs share the isoform (n_ensp_for_isoform).

Output: the common 6-column TSV (query_id chrom start end strand status) plus
uniprot_isoform and n_ensp_for_isoform. status is ok, no_xref (ENSP not linked
to any UniProt isoform), no_track (isoform not in the track), other_locus,
numbering_differs, or out_of_range (aa range beyond the mapped CDS).

Usage:
    python run_uniprot_tracks.py <queries.bed> <out.tsv> \
        --track UP000005640_9606_proteome.bed --idmap HUMAN_9606_idmapping.dat.gz \
        --ensp-cds ensp_v116_cds.tsv
    (--ensp-cds: protein_id chrom strand cds_min cds_max first_phase cds_start_NF,
     one row per ENSP, from the GTF CDS lines.)
"""

from __future__ import annotations

import argparse
import gzip
from collections import defaultdict
from pathlib import Path


def load_idmap(path: Path):
    ensp2iso: dict[str, set[str]] = defaultdict(set)
    iso2ensp: dict[str, set[str]] = defaultdict(set)
    with gzip.open(path, "rt") as f:
        for line in f:
            acc, db, xid = line.rstrip("\n").split("\t")
            if db != "Ensembl_PRO":
                continue
            ensp = xid.split(".")[0]
            ensp2iso[ensp].add(acc)
            iso2ensp[acc].add(ensp)
    return ensp2iso, iso2ensp


def load_track(path: Path):
    """isoform -> list of (chrom, strand, coding positions 5'->3'), one per row."""
    out: dict[str, list] = defaultdict(list)
    with open(path) as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) < 12:
                continue
            chrom, cs, strand, name = p[0], int(p[1]), p[5], p[3]
            # thickEnd follows BED (0-based, half-open), but UniProt writes
            # thickStart 1-based: on UBR3 (Q6ZT12) thickStart = 169827508, the
            # first CDS base of ENST00000272793 in the GTF. Hence ts - 1.
            ts, te = int(p[6]) - 1, int(p[7])
            sizes = [int(x) for x in p[10].strip(",").split(",")]
            starts = [int(x) for x in p[11].strip(",").split(",")]
            pos = []
            for sz, st in zip(sizes, starts):
                a, b = max(cs + st, ts), min(cs + st + sz, te)
                pos.extend(range(a + 1, b + 1))           # 1-based
            if strand == "-":
                pos.reverse()
            chrom = chrom[3:] if chrom.startswith("chr") else chrom
            if pos:
                out[name].append((chrom, strand, pos))
    return out


def lookup(track, acc):
    """The track names canonical isoforms without '-1'; idmapping keeps it."""
    if acc in track:
        return track[acc]
    if acc.endswith("-1") and acc[:-2] in track:
        return track[acc[:-2]]
    return []


def load_ensp_cds(path: Path) -> dict:
    out = {}
    with open(path) as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            out[p[0]] = dict(chrom=p[1], lo=int(p[3]), hi=int(p[4]),
                             phase=p[5], start_nf=p[6] == "1")
    return out


def pick_row(rows, cds):
    """The track row on the protein's own locus, or None."""
    best, best_ov = None, 0
    for chrom, strand, pos in rows:
        if cds is None or chrom != cds["chrom"]:
            continue
        lo, hi = min(pos), max(pos)
        ov = min(hi, cds["hi"]) - max(lo, cds["lo"]) + 1
        if ov > 0:
            share = ov / max(hi - lo + 1, cds["hi"] - cds["lo"] + 1)
            if share > best_ov:
                best, best_ov = (chrom, strand, pos), share
    return best


def blocks(chrom, strand, pos, s, e):
    window = sorted(pos[(s - 1) * 3:e * 3])
    if len(window) < (e - s + 1) * 3:
        return []
    out, start = [], None
    for i, x in enumerate(window):
        if start is None:
            start = x
        if i + 1 == len(window) or window[i + 1] != x + 1:
            out.append((chrom, start, x, strand))
            start = None
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("bed", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("--track", type=Path, required=True)
    ap.add_argument("--idmap", type=Path, required=True)
    ap.add_argument("--ensp-cds", type=Path, required=True)
    a = ap.parse_args()

    ensp2iso, iso2ensp = load_idmap(a.idmap)
    track = load_track(a.track)
    ensp_cds = load_ensp_cds(a.ensp_cds)
    na = ("NA",) * 4
    with open(a.bed) as fin, open(a.out, "w") as f:
        f.write("query_id\tchrom\tstart\tend\tstrand\tstatus\tuniprot_isoform\tn_ensp_for_isoform\n")
        for line in fin:
            p = line.rstrip("\n").split("\t")
            if len(p) < 4 or line.startswith("#"):
                continue
            ensp, s, e, qid = p[0].split(".")[0], int(p[1]), int(p[2]), p[3]
            isos = sorted(ensp2iso.get(ensp, ()))
            if not isos:
                f.write("\t".join((qid, *na, "no_xref", "NA", "NA")) + "\n")
                continue
            hits = [(i, lookup(track, i)) for i in isos if lookup(track, i)]
            if not hits:
                f.write("\t".join((qid, *na, "no_track", isos[0], "NA")) + "\n")
                continue
            cds = ensp_cds.get(ensp)
            if cds and cds["start_nf"] and cds["phase"] in ("1", "2"):
                f.write("\t".join((qid, *na, "numbering_differs", hits[0][0],
                                   str(len(iso2ensp[hits[0][0]])))) + "\n")
                continue
            placed = [(i, pick_row(rows, cds)) for i, rows in hits]
            placed = [(i, r) for i, r in placed if r]
            if not placed:
                f.write("\t".join((qid, *na, "other_locus", hits[0][0],
                                   str(len(iso2ensp[hits[0][0]])))) + "\n")
                continue
            iso, (chrom, strand, pos) = placed[0]
            n = str(len(iso2ensp[iso]))
            bl = blocks(chrom, strand, pos, s, e)
            if not bl:
                f.write("\t".join((qid, *na, "out_of_range", iso, n)) + "\n")
                continue
            for c, gs, ge, st in bl:
                f.write("\t".join((qid, c, str(gs), str(ge), st, "ok", iso, n)) + "\n")


if __name__ == "__main__":
    main()
