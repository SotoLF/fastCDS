#!/usr/bin/env python3
"""End-to-end speed and peak RAM measurement harness (via os.wait4).

Measures wall-clock time (s), peak resident set size (MB), and throughput
(queries/s) for any tool across a list of query counts N.

Usage:
  python scripts/03_run_tool_timing.py --profile laptop_16g --tool fastCDS --sizes 100 1000 10000 100000 1000000 --out results/laptop_fastcds.tsv
"""

from __future__ import annotations

import argparse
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
LADDER = WORK / "ladder"
HELPERS = Path(__file__).resolve().parent / "helpers"

FASTCDS_BIN = REPO / "build" / "fastCDS"
GENOME_FA = Path("/data1/peerd/sotougl/bulk_analysis/atac_2025/genomes/GRCh38.primary_assembly.genome.fa")


def measure_cmd(cmd: list[str], stdin_path: Path | None = None, cwd: Path | None = None, log_path: Path | None = None) -> dict:
    """Fork/exec cmd and measure wall seconds + exact peak RSS via wait4()."""
    t0 = time.perf_counter()
    pid = os.fork()
    if pid == 0:
        try:
            if stdin_path is not None:
                fd_in = os.open(str(stdin_path), os.O_RDONLY)
                os.dup2(fd_in, 0)
                os.close(fd_in)
            if log_path is not None:
                fd_out = os.open(str(log_path), os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o644)
                os.dup2(fd_out, 1)
                os.dup2(fd_out, 2)
                os.close(fd_out)
            if cwd is not None:
                os.chdir(str(cwd))
            os.execvp(cmd[0], cmd)
        except Exception as e:
            sys.stderr.write(f"exec failed: {e}\n")
            os._exit(127)
    _, status, ru = os.wait4(pid, 0)
    wall = time.perf_counter() - t0
    ok = os.WIFEXITED(status) and os.WEXITSTATUS(status) == 0
    exit_code = os.WEXITSTATUS(status) if os.WIFEXITED(status) else -os.WTERMSIG(status)
    rss_mb = ru.ru_maxrss / 1024.0
    return {
        "wall_s": round(wall, 3),
        "peak_rss_mb": round(rss_mb, 1),
        "ok": int(ok),
        "exit_code": exit_code,
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--profile", required=True, choices=["laptop_16g", "hpc_normal"])
    ap.add_argument("--tool", required=True,
                    choices=["fastCDS", "fastCDS_mt", "genomicfeatures", "ensembldb", "geneplot", "transvar", "rest", "uniprot"])
    ap.add_argument("--sizes", nargs="+", type=int, required=True)
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--ensdb-sqlite", type=Path, default=None,
                    help="Local EnsDb SQLite path (for ensembldb)")
    ap.add_argument("--threads", type=int, default=1,
                    help="Thread count for fastCDS_mt (default 1)")
    ap.add_argument("--batch-size", type=int, default=50000,
                    help="Batch size for fastCDS (default 50000 so 1M fits easily in 16 GB)")
    args = ap.parse_args()

    args.out.parent.mkdir(parents=True, exist_ok=True)
    log_dir = WORK / "logs" / f"timing_{args.profile}"
    log_dir.mkdir(parents=True, exist_ok=True)

    host = socket.gethostname()
    cpus = int(os.environ.get("SLURM_CPUS_PER_TASK", "1"))
    mem_gb = 16 if args.profile == "laptop_16g" else 64
    py = sys.executable
    rscript = shutil.which("Rscript") or "/usersoftware/peerd/sotougl/.conda/envs/fastcds_bench/bin/Rscript"

    write_hdr = not args.out.exists() or args.out.stat().st_size == 0
    with open(args.out, "a") as out:
        if write_hdr:
            out.write("profile\thost\tcpus_alloc\tmem_gb_alloc\ttool\tthreads\tn\twall_s\tpeak_rss_mb\tqueries_per_s\tok\texit_code\n")

        for n in args.sizes:
            stdin_path = None
            tmp_out_dir = None
            threads_used = 1
            if args.tool in ("fastCDS", "fastCDS_mt"):
                threads_used = args.threads if args.tool == "fastCDS_mt" else 1
                tmp_out_dir = Path(tempfile.mkdtemp(prefix=f"fcds_{args.profile}_{n}_", dir="/tmp"))
                cmd = [
                    str(FASTCDS_BIN), "map",
                    "--index", str(WORK / "human_grch38.idx"),
                    "--bed", str(LADDER / f"q_{n}.bed"),
                    "--out-dir", str(tmp_out_dir),
                    "--output", "coding",
                    "--threads", str(threads_used),
                    "--batch-size", str(args.batch_size),
                ]
            elif args.tool == "genomicfeatures":
                cmd = [
                    rscript, str(HELPERS / "run_gf_granges.R"),
                    str(LADDER / f"enst_{n}.txt"),
                    str(WORK / "cds_by_tx_v113.rds"),
                ]
            elif args.tool == "ensembldb":
                db = args.ensdb_sqlite or (REPO / "reproduce_benchmark_accuracy" / "data" / "ah_cache" / "b10ae5fc19f76_126071")
                cmd = [
                    rscript, str(HELPERS / "run_ensembldb.R"),
                    str(LADDER / f"ids_{n}.txt"),
                    str(db),
                ]
            elif args.tool == "geneplot":
                cmd = [
                    py, str(HELPERS / "run_geneplot.py"),
                    str(n), str(LADDER / f"ids_{n}.txt"),
                    "--gff", str(WORK / "geneplot_human.gff3"),
                    "--ipr", str(WORK / "geneplot_human.ipr"),
                    "--ensp-enst", str(WORK / "ensp_enst.tsv"),
                ]
            elif args.tool == "transvar":
                stdin_path = LADDER / f"tv_{n}.tsv"
                cmd = [
                    "transvar", "panno",
                    "-l", "/dev/stdin",
                    "-g", "1", "-t", "2", "-m", "3",
                    "--refversion", "hg38",
                    "--reference", str(GENOME_FA),
                    "--ensembl", str(WORK / "transvar_human.gtf.transvardb"),
                    "--noheader",
                ]
            elif args.tool == "rest":
                cmd = [py, str(HELPERS / "run_rest.py"), str(n), str(LADDER / f"ids_{n}.txt")]
            elif args.tool == "uniprot":
                cmd = [py, str(HELPERS / "run_uniprot.py"), str(n), str(LADDER / f"ids_{n}.txt")]
            else:
                raise SystemExit(f"Unknown tool: {args.tool}")

            log_path = log_dir / f"{args.tool}_t{threads_used}_n{n}.log"
            res = measure_cmd(cmd, stdin_path=stdin_path, log_path=log_path)
            if tmp_out_dir is not None:
                shutil.rmtree(tmp_out_dir, ignore_errors=True)

            qps = round(n / res["wall_s"], 2) if res["wall_s"] > 0 and res["ok"] else 0.0
            row = (
                f"{args.profile}\t{host}\t{cpus}\t{mem_gb}\t{args.tool}\t{threads_used}\t"
                f"{n}\t{res['wall_s']}\t{res['peak_rss_mb']}\t{qps}\t{res['ok']}\t{res['exit_code']}\n"
            )
            out.write(row)
            out.flush()
            print(
                f"[{args.profile}] {args.tool} (t={threads_used}) N={n:,}: "
                f"wall={res['wall_s']}s, rss={res['peak_rss_mb']} MB, q/s={qps}, ok={res['ok']}",
                flush=True,
            )


if __name__ == "__main__":
    main()
