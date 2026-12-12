#!/usr/bin/env python3
"""Run TransVar (panno, position-only mode) on all 69,457 GRCh38 concordant transcripts."""

from __future__ import annotations

import csv
import gzip
import os
import re
import shutil
import subprocess
import tempfile
import time
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
REPO = ROOT.parent
WORK = ROOT / "work" / "concordant"
OUT_DIR = ROOT / "results" / "concordant"
GENOME_FNA = REPO / "reproduce_grch37_grch38_results" / "data" / "grch38" / "GCF_000001405.40_GRCh38.p14_genomic.fna"


def parse_gcoord(coord_col: str) -> tuple[str, int, int] | None:
    g = coord_col.split("/", 1)[0]
    if ":" not in g or g == ".":
        return None
    chrom, _, rest = g.partition(":")
    if rest.startswith("g."):
        rest = rest[2:]
    rest = rest.replace("(", "").replace(")", "")
    nums = [int(x) for x in re.findall(r"\d+", rest)]
    if len(nums) >= 2:
        return chrom, min(nums), max(nums)
    if len(nums) == 1:
        return chrom, nums[0], nums[0]
    return None


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    env = os.environ.copy()
    env["PATH"] = f"/usersoftware/peerd/sotougl/.conda/envs/fastcds_bench/bin:{env.get('PATH', '')}"

    tx_to_gene = {}
    with open(WORK / "concordant_gene_symbols.tsv") as f:
        next(f)
        for line in f:
            tx, g = line.rstrip("\n").split("\t")
            tx_to_gene[tx] = g

    rows = []
    with gzip.open(WORK / "concordant_truth.tsv.gz", "rt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            rows.append(r)

    with tempfile.TemporaryDirectory(prefix="tv_conc_", dir="/tmp") as td:
        tdp = Path(td)
        tv_gtf = tdp / "concordant_tv.gtf"
        t0 = time.perf_counter()
        with open(WORK / "concordant_refseq.gtf") as fin, open(tv_gtf, "w") as fout:
            for line in fin:
                fout.write(line.replace('transcript_biotype "mRNA"', 'transcript_biotype "protein_coding"'))
        print(f"Prepared TransVar GTF in {time.perf_counter()-t0:.1f}s; indexing...", flush=True)
        subprocess.run(["transvar", "index", "--ensembl", str(tv_gtf)], check=True, env=env)
        tv_db = tdp / "concordant_tv.gtf.transvardb"
        print(f"Indexed TransVar DB in {time.perf_counter()-t0:.1f}s", flush=True)

        lines = []
        key_to_qid: dict[str, list[str]] = defaultdict(list)
        for r in rows:
            tx = r["transcript_id"]
            gene = tx_to_gene.get(tx, tx)
            s, e = int(r["aa_start"]), int(r["aa_end"])
            mut = f"p.{s}_{e}" if s != e else f"p.{s}"
            k = f"{gene}|{tx}|{mut}"
            if k not in key_to_qid:
                lines.append(f"{gene}\t{tx}\t{mut}\n")
            key_to_qid[k].append(r["query_id"])

        base_cmd = [
            "transvar", "panno",
            "-l", "/dev/stdin",
            "-g", "1", "-t", "2", "-m", "3",
            "--refversion", "hg38",
            "--reference", str(GENOME_FNA),
            "--ensembl", str(tv_db),
            "--noheader",
        ]
        workers = int(os.environ.get("SLURM_CPUS_PER_TASK", "16"))
        chunk_sz = 2000
        chunks = [lines[i : i + chunk_sz] for i in range(0, len(lines), chunk_sz)]
        print(f"Running transvar panno on {len(lines):,} queries across {workers} workers...", flush=True)

        def run_chunk(ch: list[str]) -> str:
            proc = subprocess.run(base_cmd, input="".join(ch), capture_output=True, text=True, env=env)
            return proc.stdout

        res_by_key: dict[tuple[str, str], tuple[str, int, int, str]] = {}
        with ThreadPoolExecutor(max_workers=workers) as ex:
            for stdout in ex.map(run_chunk, chunks):
                for ln in stdout.splitlines():
                    if not ln.strip() or ln.startswith("#"):
                        continue
                    cols = ln.split("\t")
                    if len(cols) < 6:
                        continue
                    inp_key = cols[0]
                    tx_col = cols[1].split()[0]
                    strand = cols[3] if cols[3] in ("+", "-") else "."
                    parsed = parse_gcoord(cols[4])
                    if parsed is not None:
                        res_by_key.setdefault((inp_key, tx_col), (parsed[0], parsed[1], parsed[2], strand))

        out_path = OUT_DIR / "transvar_raw.tsv"
        n_ok = 0
        with open(out_path, "w") as out:
            out.write("query_id\tchrom\tstart\tend\tstrand\tstatus\n")
            for k, qids in key_to_qid.items():
                tx = k.split("|")[1]
                hit = res_by_key.get((k, tx))
                for qid in qids:
                    if hit is not None:
                        c, s, e, st = hit
                        out.write(f"{qid}\t{c}\t{s}\t{e}\t{st}\tok\n")
                        n_ok += 1
                    else:
                        out.write(f"{qid}\tNA\tNA\tNA\tNA\tno_result\n")
        print(f"TransVar concordant done in {time.perf_counter()-t0:.1f}s: {n_ok:,} / {len(rows):,} mapped -> {out_path}")


if __name__ == "__main__":
    main()
