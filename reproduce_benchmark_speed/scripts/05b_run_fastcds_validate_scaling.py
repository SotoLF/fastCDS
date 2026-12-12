#!/usr/bin/env python3
"""Measure end-to-end runtime and peak RAM across query counts N = 100 .. 100,000
for all four fastCDS modes on RefSeq GRCh38:
  - fastCDS Map
  - fastCDS Internal        (map + validate --no-placements)
  - fastCDS BAM             (map + validate --alignments BAM --no-placements)
  - fastCDS BAM + patches   (map + validate --alignments BAM)

Run under both Laptop (4 CPUs, 16 GB RAM) and HPC (16 CPUs, 64 GB RAM).
"""

from __future__ import annotations

import argparse
import csv
import gzip
import os
import random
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


def build_refseq_ladder(sizes: list[int]) -> Path:
    ldir = WORK / "refseq_ladder"
    ldir.mkdir(parents=True, exist_ok=True)
    if all((ldir / f"q_{n}.bed").exists() for n in sizes):
        return ldir

    pool = []
    with gzip.open(BGW / "grch38" / "truth" / "transcripts.tsv.gz", "rt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if int(r["protein_len"]) >= 60:
                pool.append(r["protein_id"])
    pool.sort()
    rng = random.Random(42)
    picks = [rng.choice(pool) for _ in range(max(sizes))]
    for n in sizes:
        p = ldir / f"q_{n}.bed"
        tmp = p.with_suffix(".bed.tmp")
        with open(tmp, "w") as out:
            for i, pid in enumerate(picks[:n], 1):
                out.write(f"{pid}\t1\t50\tdom_{i}\n")
        os.replace(tmp, p)
    return ldir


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
    ap.add_argument("--sizes", nargs="+", type=int, default=[100, 1000, 10000, 100000])
    ap.add_argument("--out", required=True, type=Path)
    args = ap.parse_args()

    args.out.parent.mkdir(parents=True, exist_ok=True)
    log_dir = WORK / "logs" / f"val_scaling_{args.profile}"
    log_dir.mkdir(parents=True, exist_ok=True)

    ldir = build_refseq_ladder(args.sizes)
    host = socket.gethostname()
    cpus = int(os.environ.get("SLURM_CPUS_PER_TASK", "1"))
    mem_gb = 16 if args.profile == "laptop_16g" else 64

    env = os.environ.copy()
    env["FASTCDS_BIN"] = str(FASTCDS_BIN)

    idx = WORK / "refseq_grch38.idx"
    genome = DATA / "GCF_000001405.40_GRCh38.p14_genomic.fna"
    rna = DATA / "GCF_000001405.40_GRCh38.p14_rna.fna.gz"
    prot = DATA / "GCF_000001405.40_GRCh38.p14_protein.faa.gz"
    bam = DATA / "GCF_000001405.40_GRCh38.p14_knownrefseq_alns.bam"

    with open(args.out, "w") as out:
        out.write("profile\thost\tcpus_alloc\tmem_gb_alloc\ttool\tthreads\tn\twall_s\tpeak_rss_mb\tqueries_per_s\tok\texit_code\n")

        for n in args.sizes:
            tmp_root = Path(tempfile.mkdtemp(prefix=f"vscal_{args.profile}_{n}_", dir="/tmp"))
            try:
                map_dir = tmp_root / "out_map"
                cmd_map = [
                    str(FASTCDS_BIN), "map",
                    "--index", str(idx),
                    "--bed", str(ldir / f"q_{n}.bed"),
                    "--out-dir", str(map_dir),
                    "--output", "coding",
                    "--threads", str(args.threads),
                    "--batch-size", "50000",
                ]
                rm = measure(cmd_map, log_dir / f"map_n{n}.log", env)
                qps_m = round(n / rm["wall_s"], 2) if rm["wall_s"] > 0 and rm["ok"] else 0.0
                out.write(
                    f"{args.profile}\t{host}\t{cpus}\t{mem_gb}\tfastCDS_map_refseq\t{args.threads}\t{n}\t"
                    f"{rm['wall_s']}\t{rm['peak_rss_mb']}\t{qps_m}\t{rm['ok']}\t{rm['exit_code']}\n"
                )
                out.flush()
                print(f"[{args.profile}] fastCDS Map (RefSeq) N={n:,}: wall={rm['wall_s']}s, rss={rm['peak_rss_mb']} MB", flush=True)

                for tool_key, extra in [
                    ("fastCDS_internal", ["--no-placements"]),
                    ("fastCDS_bam", ["--alignments", str(bam), "--no-placements"]),
                    ("fastCDS_bamplacements", ["--alignments", str(bam)]),
                ]:
                    v_dir = tmp_root / f"out_{tool_key}"
                    cmd_v = [
                        sys.executable, str(VALIDATE_PY),
                        "--results", str(map_dir),
                        "--genome", str(genome),
                        "--transcripts", str(rna),
                        "--proteins", str(prot),
                        "--index", str(idx),
                        "--out-dir", str(v_dir),
                    ] + extra
                    rv = measure(cmd_v, log_dir / f"{tool_key}_n{n}.log", env)
                    tot_wall = round(rm["wall_s"] + rv["wall_s"], 3)
                    peak_rss = max(rm["peak_rss_mb"], rv["peak_rss_mb"])
                    ok = int(rm["ok"] == 1 and rv["ok"] == 1)
                    qps = round(n / tot_wall, 2) if tot_wall > 0 and ok else 0.0
                    out.write(
                        f"{args.profile}\t{host}\t{cpus}\t{mem_gb}\t{tool_key}\t{args.threads}\t{n}\t"
                        f"{tot_wall}\t{peak_rss}\t{qps}\t{ok}\t{rv['exit_code']}\n"
                    )
                    out.flush()
                    print(
                        f"[{args.profile}] {tool_key} N={n:,}: total_wall={tot_wall}s "
                        f"(map={rm['wall_s']}s + val={rv['wall_s']}s), rss={peak_rss} MB, ok={ok}",
                        flush=True,
                    )
            finally:
                shutil.rmtree(tmp_root, ignore_errors=True)


if __name__ == "__main__":
    main()
