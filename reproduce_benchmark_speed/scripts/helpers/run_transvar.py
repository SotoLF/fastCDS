#!/usr/bin/env python3
"""Single-threaded TransVar runner for matched speed/RAM benchmark."""

from __future__ import annotations

import argparse
import os
import subprocess
from pathlib import Path


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("n", type=int)
    ap.add_argument("tv_tsv", type=Path)
    ap.add_argument("--tvdb", required=True, type=Path)
    ap.add_argument("--ref", required=True, type=Path)
    args = ap.parse_args()

    lines = [l for l in open(args.tv_tsv) if l.strip()][: args.n]
    env = os.environ.copy()
    env["PATH"] = (
        "/usersoftware/peerd/sotougl/.conda/envs/samtools_env/bin:"
        "/usersoftware/peerd/sotougl/.conda/envs/fastcds_bench/bin:"
        + env.get("PATH", "")
    )
    # Run transvar panno directly on stdin (1 thread)
    cmd = [
        "transvar", "panno",
        "-l", "/dev/stdin",
        "-g", "1", "-t", "2", "-m", "3",
        "--refversion", "hg38",
        "--reference", str(args.ref),
        "--ensembl", str(args.tvdb),
        "--noheader",
    ]
    proc = subprocess.run(cmd, input="".join(lines), capture_output=True, text=True, env=env)
    mapped = sum(1 for ln in proc.stdout.splitlines() if ":g." in ln)
    print(f"transvar mapped {mapped} / {len(lines)}")
    if lines and mapped == 0:
        raise SystemExit(f"transvar mapped 0 queries: {proc.stderr[:300]}")


if __name__ == "__main__":
    main()
