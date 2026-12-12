#!/usr/bin/env python3
"""Measure runtime and peak RAM of the four fastCDS accuracy modes on the
GRCh38 discordant-transcript workload (176 transcripts, 20,649 tiles):
  1. fastCDS Map
  2. fastCDS Internal (validate, --no-placements)
  3. fastCDS BAM (validate --alignments, --no-placements)
  4. fastCDS BAM + patches (validate --alignments)

Run under both Laptop (4 CPUs, 16 GB RAM) and HPC (16 CPUs, 64 GB RAM).
"""

from __future__ import annotations

import argparse
import gzip
import os
import shutil
import socket
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
REPO = ROOT.parent
WORK = ROOT / "work"
BGW = REPO / "reproduce_grch37_grch38_results"
DATA = BGW / "data" / "grch38"
FASTCDS_BIN = REPO / "build" / "fastCDS"
VALIDATE_PY = REPO / "python" / "fastCDS" / "validate.py"


def measure(cmd: list[str], log_path: Path, env: dict[str, str]) -> dict:
    t0 = time.perf_counter()
    pid = os.fork()
    if pid == 0:
        fd = os.open(str(log_path), os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o644)
        os.dup2(fd, 1)
        os.dup2(fd, 2)
        os.close(fd)
        os.execvpe(cmd[0], cmd, env)
    _, status, ru = os.wait4(pid, 0)
    wall = time.perf_counter() - t0
    ok = os.WIFEXITED(status) and os.WEXITSTATUS(status) == 0
    ec = os.WEXITSTATUS(status) if os.WIFEXITED(status) else -os.WTERMSIG(status)
    return {
        "wall_s": round(wall, 3),
        "peak_rss_mb": round(ru.ru_maxrss / 1024.0, 1),
        "ok": int(ok),
        "exit_code": ec,
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--profile", required=True, choices=["laptop_16g", "hpc_normal"])
    ap.add_argument("--threads", type=int, required=True)
    ap.add_argument("--out", required=True, type=Path)
    args = ap.parse_args()

    args.out.parent.mkdir(parents=True, exist_ok=True)
    log_dir = WORK / "logs" / f"modes20k_{args.profile}"
    log_dir.mkdir(parents=True, exist_ok=True)

    host = socket.gethostname()
    cpus = int(os.environ.get("SLURM_CPUS_PER_TASK", "1"))
    mem_gb = 16 if args.profile == "laptop_16g" else 64

    env = os.environ.copy()
    env["FASTCDS_BIN"] = str(FASTCDS_BIN)

    tmp_root = Path(tempfile.mkdtemp(prefix=f"fcds20k_{args.profile}_", dir="/tmp"))
    try:
        # Decompress the 20,649 GRCh38 discordant tile queries once
        q_tsv = tmp_root / "queries_discordant_w20_s10.tsv"
        with gzip.open(BGW / "grch38" / "inputs" / "queries_discordant_w20_s10.tsv.gz", "rb") as fin, \
             open(q_tsv, "wb") as fout:
            shutil.copyfileobj(fin, fout)

        idx = WORK / "refseq_grch38.idx"
        genome = DATA / "GCF_000001405.40_GRCh38.p14_genomic.fna"
        rna = DATA / "GCF_000001405.40_GRCh38.p14_rna.fna.gz"
        prot = DATA / "GCF_000001405.40_GRCh38.p14_protein.faa.gz"
        bam = DATA / "GCF_000001405.40_GRCh38.p14_knownrefseq_alns.bam"

        map_dir = tmp_root / "out_map"
        n_queries = 20649

        with open(args.out, "w") as out:
            out.write("profile\thost\tcpus_alloc\tmem_gb_alloc\tmode\tthreads\tn_tiles\twall_s\tpeak_rss_mb\tok\texit_code\n")

            # 1. fastCDS Map
            cmd_map = [
                str(FASTCDS_BIN), "map",
                "--index", str(idx),
                "--bed", str(q_tsv),
                "--out-dir", str(map_dir),
                "--output", "coding",
                "--threads", str(args.threads),
                "--batch-size", "5000",
            ]
            r_map = measure(cmd_map, log_dir / "map.log", env)
            out.write(f"{args.profile}\t{host}\t{cpus}\t{mem_gb}\tfastCDS Map\t{args.threads}\t{n_queries}\t{r_map['wall_s']}\t{r_map['peak_rss_mb']}\t{r_map['ok']}\t{r_map['exit_code']}\n")
            out.flush()
            print(f"[{args.profile}] fastCDS Map: wall={r_map['wall_s']}s, rss={r_map['peak_rss_mb']} MB, ok={r_map['ok']}", flush=True)

            # 2-4. Validate modes
            for mode_name, extra in [
                ("fastCDS Internal", ["--no-placements"]),
                ("fastCDS BAM", ["--alignments", str(bam), "--no-placements"]),
                ("fastCDS BAM + patches", ["--alignments", str(bam)]),
            ]:
                v_dir = tmp_root / ("out_" + mode_name.lower().replace(" ", "_").replace("+", "plus"))
                cmd_v = [
                    sys.executable, str(VALIDATE_PY),
                    "--results", str(map_dir),
                    "--genome", str(genome),
                    "--transcripts", str(rna),
                    "--proteins", str(prot),
                    "--index", str(idx),
                    "--out-dir", str(v_dir),
                ] + extra
                rv = measure(cmd_v, log_dir / (mode_name.lower().replace(" ", "_") + ".log"), env)
                out.write(f"{args.profile}\t{host}\t{cpus}\t{mem_gb}\t{mode_name}\t{args.threads}\t{n_queries}\t{rv['wall_s']}\t{rv['peak_rss_mb']}\t{rv['ok']}\t{rv['exit_code']}\n")
                out.flush()
                print(f"[{args.profile}] {mode_name}: wall={rv['wall_s']}s, rss={rv['peak_rss_mb']} MB, ok={rv['ok']}", flush=True)
    finally:
        shutil.rmtree(tmp_root, ignore_errors=True)


if __name__ == "__main__":
    main()
