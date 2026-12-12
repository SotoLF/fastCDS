#!/usr/bin/env python3
"""Run geneplot on all 69,457 GRCh38 concordant transcripts (parallel across CPUs)."""

from __future__ import annotations

import contextlib
import csv
import gzip
import io
import logging
import os
import re
import shutil
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
WORK = ROOT / "work" / "concordant"
OUT_DIR = ROOT / "results" / "concordant"

_ATTR_RE = re.compile(r'(\S+)\s+"([^"]*)"')


def parse_attrs(s: str) -> dict[str, str]:
    out = {}
    for k, v in _ATTR_RE.findall(s):
        out.setdefault(k, v)
    return out


def build_gff3(gtf_path: Path, gff3_path: Path) -> None:
    genes = {}
    mrnas = []
    children = []
    with open(gtf_path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            c = line.rstrip("\n").split("\t")
            if len(c) < 9:
                continue
            chrom, src, ftype, start, end, score, strand, phase, attr_s = c
            a = parse_attrs(attr_s)
            gid = a.get("gene_id", "")
            tid = a.get("transcript_id", "")
            if ftype == "gene" and gid:
                genes[(chrom, gid)] = (chrom, src, start, end, strand, gid)
            elif ftype == "transcript" and tid:
                mrnas.append((chrom, src, start, end, strand, tid, gid))
            elif ftype in ("exon", "CDS") and tid:
                children.append((chrom, src, ftype, start, end, strand, phase, tid))

    with open(gff3_path, "w") as out:
        out.write("##gff-version 3\n")
        for (chrom, gid), (_, src, s, e, st, _) in genes.items():
            out.write(f"{chrom}\t{src}\tgene\t{s}\t{e}\t.\t{st}\t.\tID=gene:{gid};Name={gid}\n")
        for chrom, src, s, e, st, tid, gid in mrnas:
            out.write(f"{chrom}\t{src}\tmRNA\t{s}\t{e}\t.\t{st}\t.\tID=transcript:{tid};Parent=gene:{gid}\n")
        for i, (chrom, src, ft, s, e, st, ph, tid) in enumerate(children):
            out.write(f"{chrom}\t{src}\t{ft}\t{s}\t{e}\t.\t{st}\t{ph}\tID={ft}:{i};Parent=transcript:{tid}\n")


def collapse_positions(pos_list: list[int]) -> list[tuple[int, int]]:
    if not pos_list:
        return []
    s = sorted(pos_list)
    out = []
    a = b = s[0]
    for p in s[1:]:
        if p == b + 1:
            b = p
        else:
            out.append((a, b))
            a = b = p
    out.append((a, b))
    return out


def run_worker(args: tuple[int, list[tuple[str, str, int, int]], str, str, str]) -> list[str]:
    wid, batch, gff_path, db_src, ipr_path = args
    out_lines: list[str] = []
    with tempfile.TemporaryDirectory(prefix=f"gp_w{wid}_", dir="/tmp") as td:
        tdp = Path(td)
        # Symlink gff3 and copy its .db into local worker dir so geneplot reads local SQLite cleanly
        local_gff = tdp / Path(gff_path).name
        os.symlink(gff_path, local_gff)
        local_db = tdp / Path(db_src).name
        shutil.copy2(db_src, local_db)
        orig = os.getcwd()
        os.chdir(td)
        try:
            with contextlib.redirect_stdout(io.StringIO()):
                import geneplot as gp
            logging.getLogger("geneplot").setLevel(logging.ERROR)
            with contextlib.redirect_stdout(io.StringIO()):
                genome = gp.genome(str(local_gff), iprfile=ipr_path, vcffiles="./")
            for qid, tx, a0, a1 in batch:
                try:
                    with contextlib.redirect_stdout(io.StringIO()):
                        g = genome.gene(mRNAid="transcript:" + tx, proteinid=tx)
                        dcoors = g._transcriptpos_to_genomepos()
                    nt_beg = a0 * 3 - 2
                    nt_end = a1 * 3
                    if nt_beg < 1 or nt_beg not in dcoors or nt_end not in dcoors:
                        out_lines.append(f"{qid}\tNA\tNA\tNA\tNA\tout_of_range\n")
                        continue
                    gpos = [dcoors[i] for i in range(nt_beg, nt_end + 1) if i in dcoors]
                    if len(gpos) != (nt_end - nt_beg + 1):
                        out_lines.append(f"{qid}\tNA\tNA\tNA\tNA\tout_of_range\n")
                        continue
                    for s, e in collapse_positions(gpos):
                        out_lines.append(f"{qid}\t{g.chrom}\t{s}\t{e}\t{g.strand}\tok\n")
                except Exception as e:
                    out_lines.append(f"{qid}\tNA\tNA\tNA\tNA\terror:{type(e).__name__}\n")
        finally:
            os.chdir(orig)
    return out_lines


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    t0 = time.perf_counter()
    rows = []
    with gzip.open(WORK / "concordant_truth.tsv.gz", "rt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            rows.append((r["query_id"], r["transcript_id"], int(r["aa_start"]), int(r["aa_end"])))

    with tempfile.TemporaryDirectory(prefix="gp_conc_master_", dir="/tmp") as td:
        tdp = Path(td)
        gff_path = tdp / "concordant.gff3"
        ipr_path = tdp / "concordant.ipr"
        print(f"Building GFF3 & IPR for {len(rows):,} concordant transcripts...", flush=True)
        build_gff3(WORK / "concordant_refseq.gtf", gff_path)
        with open(ipr_path, "w") as fipr:
            for qid, tx, a0, a1 in rows:
                fipr.write(f"{tx}\tmd5\t{a1}\tTileBench\t{qid}\tdesc\t{a0}\t{a1}\t0.0\tT\t2026\tIPR000001\tdom\n")

        # Build gffutils SQLite DB once (geneplot creates <gff3>.db)
        orig = os.getcwd()
        os.chdir(tdp)
        try:
            with contextlib.redirect_stdout(io.StringIO()):
                import geneplot as gp
            logging.getLogger("geneplot").setLevel(logging.ERROR)
            with contextlib.redirect_stdout(io.StringIO()):
                gp.createGFFdb(str(gff_path))
            db_path = Path(str(gff_path) + ".db")
            if not db_path.exists():
                # geneplot sometimes writes .gff3.db or replaces suffix
                cands = list(tdp.glob("*.db"))
                db_path = cands[0]
        finally:
            os.chdir(orig)
        print(f"Built gffutils DB ({db_path.name}) in {time.perf_counter()-t0:.1f}s", flush=True)

        workers = int(os.environ.get("SLURM_CPUS_PER_TASK", "16"))
        batches = [rows[i::workers] for i in range(workers)]
        tasks = [(i, b, str(gff_path), str(db_path), str(ipr_path)) for i, b in enumerate(batches)]
        print(f"Running geneplot across {workers} workers...", flush=True)

        out_path = OUT_DIR / "geneplot_raw.tsv"
        with open(out_path, "w") as out:
            out.write("query_id\tchrom\tstart\tend\tstrand\tstatus\n")
            with ProcessPoolExecutor(max_workers=workers) as ex:
                for res_lines in ex.map(run_worker, tasks):
                    out.writelines(res_lines)

    print(f"geneplot concordant done in {time.perf_counter()-t0:.1f}s -> {out_path}", flush=True)


if __name__ == "__main__":
    main()
