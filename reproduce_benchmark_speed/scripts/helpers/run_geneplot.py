#!/usr/bin/env python3
"""Single-threaded geneplot runner for matched speed/RAM benchmark."""

from __future__ import annotations

import argparse
import contextlib
import io
import logging
import os
import tempfile
from pathlib import Path


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("n", type=int)
    ap.add_argument("ids", type=Path)
    ap.add_argument("--gff", required=True, type=Path)
    ap.add_argument("--ipr", required=True, type=Path)
    ap.add_argument("--ensp-enst", required=True, type=Path)
    args = ap.parse_args()

    ids = [l.strip() for l in open(args.ids) if l.strip()][: args.n]
    ensp_to_enst = {}
    for line in open(args.ensp_enst):
        parts = line.split()
        if len(parts) >= 2:
            ensp_to_enst[parts[0]] = parts[1]

    with tempfile.TemporaryDirectory() as td:
        orig = os.getcwd()
        os.chdir(td)
        try:
            with contextlib.redirect_stdout(io.StringIO()):
                import geneplot as gp
            logging.getLogger("geneplot").setLevel(logging.ERROR)
            with contextlib.redirect_stdout(io.StringIO()):
                genome = gp.genome(str(args.gff), iprfile=str(args.ipr), vcffiles="./")
            mapped = 0
            for pid in ids:
                enst = ensp_to_enst.get(pid)
                if not enst:
                    continue
                try:
                    with contextlib.redirect_stdout(io.StringIO()):
                        g = genome.gene(mRNAid="transcript:" + enst, proteinid=pid)
                        g._proteindoms(str(args.ipr), pid)
                        g._transcriptpos_to_genomepos()
                    mapped += 1
                except Exception:
                    pass
        finally:
            os.chdir(orig)

    print(f"geneplot mapped {mapped} / {len(ids)}")
    if ids and mapped == 0:
        raise SystemExit("geneplot mapped 0 queries")


if __name__ == "__main__":
    main()
