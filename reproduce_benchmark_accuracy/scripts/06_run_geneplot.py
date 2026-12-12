#!/usr/bin/env python3
"""Run geneplot on all 176 GRCh38 discordant RefSeq transcripts (20,649 tiles).

Converts work/discordant_refseq.gtf to a geneplot-compatible GFF3 (gene -> mRNA
-> exon/CDS), builds the 13-column InterProScan .ipr table for all 20,649 tiles,
builds the gffutils database via geneplot.createGFFdb(), and runs geneplot's
exact per-transcript coordinate mapper (`_proteindoms` + `_transcriptpos_to_genomepos`)
to extract genomic CDS blocks for every tile.

Output: results/geneplot_raw.tsv
  Columns: query_id  chrom  start  end  strand  status
"""

from __future__ import annotations

import contextlib
import csv
import gzip
import io
import logging
import os
import re
import sys
import time
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
WORK = ROOT / "work"
RESULTS = ROOT / "results"

_ATTR_RE = re.compile(r'(\S+)\s+"([^"]*)"')


def parse_attrs(s: str) -> dict[str, str]:
    out = {}
    for k, v in _ATTR_RE.findall(s):
        out.setdefault(k, v)
    return out


def build_gff3(gtf_path: Path, gff3_path: Path) -> int:
    """Convert subset RefSeq GTF into clean GFF3 expected by geneplot (mRNA + CDS + exon)."""
    genes: dict[tuple[str, str], tuple[str, str, int, int, str, str]] = {}
    mrnas: list[tuple] = []
    children: list[tuple] = []

    with open(gtf_path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 9:
                continue
            chrom, src, ftype, start, end, score, strand, phase, attr_s = cols
            a = parse_attrs(attr_s)
            gid = a.get("gene_id", "")
            tid = a.get("transcript_id", "")
            if ftype == "gene" and gid:
                genes[(chrom, gid)] = (chrom, src, int(start), int(end), strand, gid)
            elif ftype == "transcript" and tid:
                mrnas.append((chrom, src, int(start), int(end), strand, tid, gid))
            elif ftype in ("exon", "CDS") and tid:
                children.append((chrom, src, ftype, int(start), int(end), strand, phase, tid, a.get("exon_number", "")))

    with open(gff3_path, "w") as out:
        out.write("##gff-version 3\n")
        for (chrom, gid), (_, src, s, e, st, _) in sorted(genes.items()):
            safe_gid = f"gene:{chrom}:{gid}"
            out.write(f"{chrom}\t{src}\tgene\t{s}\t{e}\t.\t{st}\t.\tID={safe_gid};Name={gid}\n")
        for chrom, src, s, e, st, tid, gid in mrnas:
            safe_gid = f"gene:{chrom}:{gid}"
            out.write(f"{chrom}\t{src}\tmRNA\t{s}\t{e}\t.\t{st}\t.\tID=transcript:{tid};Parent={safe_gid};Name={tid}\n")
        cds_idx: dict[str, int] = defaultdict(int)
        ex_idx: dict[str, int] = defaultdict(int)
        for chrom, src, ftype, s, e, st, phase, tid, exnum in children:
            if ftype == "CDS":
                cds_idx[tid] += 1
                fid = f"cds:{tid}:{cds_idx[tid]}"
            else:
                ex_idx[tid] += 1
                fid = f"exon:{tid}:{ex_idx[tid]}"
            out.write(f"{chrom}\t{src}\t{ftype}\t{s}\t{e}\t.\t{st}\t{phase}\tID={fid};Parent=transcript:{tid}\n")
    return len(mrnas)


def build_ipr(tiles_path: Path, ipr_path: Path) -> list[dict]:
    """Write all 20,649 tiles in InterProScan 13-column TSV format for geneplot."""
    tiles = []
    with gzip.open(tiles_path, "rt") as fin, open(ipr_path, "w") as out:
        for r in csv.DictReader(fin, delimiter="\t"):
            tiles.append(r)
            out.write("\t".join([
                r["protein_id"],
                "-",
                "0",
                "TileBench",
                r["query_id"],
                r["query_id"],
                r["aa_start"],
                r["aa_end"],
                "-",
                "T",
                "-",
                "IPR000000",
                "-",
            ]) + "\n")
    return tiles


def positions_to_blocks(pos_list: list[int]) -> list[tuple[int, int]]:
    s = sorted(set(pos_list))
    out: list[tuple[int, int]] = []
    if not s:
        return out
    a = b = s[0]
    for p in s[1:]:
        if p == b + 1:
            b = p
        else:
            out.append((a, b))
            a = b = p
    out.append((a, b))
    return out


def main() -> None:
    RESULTS.mkdir(parents=True, exist_ok=True)
    gff3_path = WORK / "discordant_refseq.gff3"
    ipr_path = WORK / "discordant_tiles.ipr"
    out_path = RESULTS / "geneplot_raw.tsv"

    n_mrna = build_gff3(WORK / "discordant_refseq.gtf", gff3_path)
    tiles = build_ipr(WORK / "discordant_tiles.tsv.gz", ipr_path)
    print(f"Built {gff3_path} ({n_mrna} mRNAs) and {ipr_path} ({len(tiles)} tiles)", file=sys.stderr)

    # Import geneplot in WORK dir so geneplot.all.err.log lands in work/tmp
    orig_cwd = os.getcwd()
    os.chdir(WORK / "tmp")
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            import geneplot as gp
        logging.getLogger("geneplot").setLevel(logging.ERROR)

        t0 = time.perf_counter()
        with contextlib.redirect_stdout(io.StringIO()):
            gp.createGFFdb(str(gff3_path))
            genome = gp.genome(str(gff3_path), iprfile=str(ipr_path), vcffiles="./")

        # Group tiles by (transcript_id, protein_id)
        tx_to_pid: dict[str, str] = {}
        for r in tiles:
            tx_to_pid[r["transcript_id"]] = r["protein_id"]

        # Run geneplot once per transcript to obtain its dcoors and doms
        tx_results: dict[str, tuple[str, str, dict[int, int], list]] = {}
        tx_errors: dict[str, str] = {}
        for tid, pid in sorted(tx_to_pid.items()):
            try:
                with contextlib.redirect_stdout(io.StringIO()):
                    g = genome.gene(mRNAid="transcript:" + tid, proteinid=pid)
                    doms = g._proteindoms(str(ipr_path), pid)
                    dcoors = g._transcriptpos_to_genomepos()
                tx_results[tid] = (g.chrom, g.strand, dcoors, doms.get("TileBench", []))
            except Exception as e:
                tx_errors[tid] = f"error:{type(e).__name__}"

        elapsed = time.perf_counter() - t0
        print(f"geneplot processed {len(tx_results)}/{len(tx_to_pid)} transcripts in {elapsed:.2f}s "
              f"(errors: {len(tx_errors)})", file=sys.stderr)

        # Extract per-tile genomic intervals from geneplot's dcoors
        n_ok = 0
        n_fail = 0
        with open(out_path, "w") as out:
            out.write("query_id\tchrom\tstart\tend\tstrand\tstatus\n")
            for r in tiles:
                qid = r["query_id"]
                tid = r["transcript_id"]
                aa_s, aa_e = int(r["aa_start"]), int(r["aa_end"])
                if tid not in tx_results:
                    out.write(f"{qid}\tNA\tNA\tNA\tNA\t{tx_errors.get(tid, 'no_result')}\n")
                    n_fail += 1
                    continue
                chrom, strand, dcoors, _ = tx_results[tid]
                nt_beg = aa_s * 3 - 2
                nt_end = aa_e * 3
                if nt_beg < 1 or nt_end not in dcoors or nt_beg not in dcoors:
                    out.write(f"{qid}\tNA\tNA\tNA\tNA\tout_of_range\n")
                    n_fail += 1
                    continue
                pos = [dcoors[k] for k in range(nt_beg, nt_end + 1)]
                for a, b in positions_to_blocks(pos):
                    out.write(f"{qid}\t{chrom}\t{a}\t{b}\t{strand}\tok\n")
                n_ok += 1
        print(f"Wrote {out_path} (ok={n_ok:,}, fail/out_of_range={n_fail:,})", file=sys.stderr)
    finally:
        os.chdir(orig_cwd)


if __name__ == "__main__":
    main()
