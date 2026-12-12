#!/usr/bin/env python3
"""Measure fastCDS --threads x --batch-size grid at N = 1,000,000 queries.

Compares Laptop (4 CPUs, 16 GB RAM) vs standard HPC job (16 CPUs, 64 GB RAM),
showing both parallel scaling and peak memory control under a 16 GB RAM limit.
"""

from __future__ import annotations

import argparse
import os
import shutil
import socket
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
REPO = ROOT.parent
WORK = ROOT / "work"
FASTCDS_BIN = REPO / "build" / "fastCDS"


def measure(cmd: list[str], log_path: Path) -> dict:
    t0 = time.perf_counter()
    pid = os.fork()
    if pid == 0:
        fd = os.open(str(log_path), os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o644)
        os.dup2(fd, 1)
        os.dup2(fd, 2)
        os.close(fd)
        os.execvp(cmd[0], cmd)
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
    ap.add_argument("--threads", nargs="+", type=int, required=True)
    ap.add_argument("--batches", nargs="+", type=int, default=[10000, 50000, 100000, 0])
    ap.add_argument("--n", type=int, default=1000000)
    ap.add_argument("--out", required=True, type=Path)
    args = ap.parse_args()

    args.out.parent.mkdir(parents=True, exist_ok=True)
    log_dir = WORK / "logs" / f"grid_{args.profile}"
    log_dir.mkdir(parents=True, exist_ok=True)

    host = socket.gethostname()
    cpus = int(os.environ.get("SLURM_CPUS_PER_TASK", "1"))
    mem_gb = 16 if args.profile == "laptop_16g" else 64
    bed = WORK / "ladder" / f"q_{args.n}.bed"

    with open(args.out, "w") as out:
        out.write("profile\thost\tcpus_alloc\tmem_gb_alloc\tn\tthreads\tbatch_size\tbatch_label\twall_s\tpeak_rss_mb\tqueries_per_s\tok\texit_code\n")
        for bs in args.batches:
            blab = "one-shot" if bs == 0 else f"{bs:,}"
            for th in args.threads:
                tmp_out = Path(tempfile.mkdtemp(prefix=f"grid_{args.profile}_t{th}_b{bs}_", dir="/tmp"))
                cmd = [
                    str(FASTCDS_BIN), "map",
                    "--index", str(WORK / "human_grch38.idx"),
                    "--bed", str(bed),
                    "--out-dir", str(tmp_out),
                    "--output", "coding",
                    "--threads", str(th),
                    "--batch-size", str(bs),
                ]
                res = measure(cmd, log_dir / f"t{th}_b{bs}.log")
                shutil.rmtree(tmp_out, ignore_errors=True)
                qps = round(args.n / res["wall_s"], 1) if res["wall_s"] > 0 and res["ok"] else 0.0
                out.write(
                    f"{args.profile}\t{host}\t{cpus}\t{mem_gb}\t{args.n}\t{th}\t{bs}\t{blab}\t"
                    f"{res['wall_s']}\t{res['peak_rss_mb']}\t{qps}\t{res['ok']}\t{res['exit_code']}\n"
                )
                out.flush()
                print(
                    f"[{args.profile}] N={args.n:,} threads={th} batch={blab}: "
                    f"wall={res['wall_s']}s, rss={res['peak_rss_mb']} MB, ok={res['ok']}",
                    flush=True,
                )


if __name__ == "__main__":
    main()
