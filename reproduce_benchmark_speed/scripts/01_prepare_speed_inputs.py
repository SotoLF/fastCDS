#!/usr/bin/env python3
"""Prepare matched GRCh38 speed & memory benchmark inputs for all tools.

Builds:
  - work/human_grch38.gtf             Ensembl 115 human GRCh38 GTF
  - work/human_grch38.idx             fastCDS binary index (Ensembl 115)
  - work/refseq_grch38.idx            fastCDS binary index (RefSeq GRCh38.p14, for 4-mode benchmark)
  - work/ladder/q_<N>.bed             Matched prefix query ladder (N = 100 .. 1,000,000, aa 1..50)
  - work/ladder/ids_<N>.txt           ENSP IDs (ensembldb, geneplot, Ensembl REST, UniProt API)
  - work/ladder/enst_<N>.txt          ENST IDs (GenomicFeatures GRanges)
  - work/ladder/tv_<N>.tsv            GENE <tab> ENST <tab> p.1_50 (TransVar)
  - work/geneplot_human.gff3(.db)     Human protein-coding GFF3 + gffutils SQLite DB for geneplot
  - work/geneplot_human.ipr           InterProScan-format domain table for geneplot
  - work/ensp_enst.tsv                ENSP -> ENST lookup for geneplot
  - work/transvar_human.gtf.transvardb TransVar indexed annotation DB (chr-prefixed for hg38 FASTA)
"""

from __future__ import annotations

import contextlib
import gzip
import io
import os
import random
import re
import shutil
import sqlite3
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
REPO = ROOT.parent
WORK = ROOT / "work"
LADDER_DIR = WORK / "ladder"

ENS115_GTF_GZ = Path("/data1/peerd/sotougl/fastcds_old/Homo_sapiens.GRCh38.115.gtf.gz")
REFSEQ_GTF = REPO / "reproduce_grch37_grch38_results" / "data" / "grch38" / "GCF_000001405.40_GRCh38.p14_genomic.gtf"
ENSDB_SQLITE = REPO / "reproduce_benchmark_accuracy" / "data" / "ah_cache" / "b10ae5fc19f76_126071"
GENOME_FA = Path("/data1/peerd/sotougl/bulk_analysis/atac_2025/genomes/GRCh38.primary_assembly.genome.fa")
FASTCDS_BIN = REPO / "build" / "fastCDS"

SIZES = [100, 1000, 10000, 100000, 1000000]
AA_START, AA_END = 1, 50
SEED = 42

_PID = re.compile(r'protein_id "([^"]+)"')
_TID = re.compile(r'transcript_id "([^"]+)"')
_GID = re.compile(r'gene_id "([^"]+)"')
_GNAME = re.compile(r'gene_name "([^"]+)"')

PRIMARY_CHROMS = {str(i) for i in range(1, 23)} | {"X", "Y"}


def load_ensdb_valid_proteins(sqlite_path: Path) -> set[tuple[str, str]]:
    """Return set of (protein_id, tx_id) present in EnsDb v113 with length >= 60 aa."""
    con = sqlite3.connect(str(sqlite_path))
    rows = con.execute(
        "SELECT protein_id, tx_id, length(protein_sequence) FROM protein WHERE length(protein_sequence) >= 60"
    ).fetchall()
    con.close()
    return {(p, t) for p, t, _ in rows}


def decompress_gtf(src_gz: Path, dst: Path) -> None:
    if dst.exists() and dst.stat().st_size > 500_000_000:
        print(f"Using existing {dst}")
        return
    print(f"Decompressing {src_gz} -> {dst} ...")
    with gzip.open(src_gz, "rb") as fin, open(dst, "wb") as fout:
        shutil.copyfileobj(fin, fout, length=1024 * 1024)


def parse_gtf_pool(gtf_path: Path, ensdb_valid: set[tuple[str, str]]):
    """Find coding (ENSP, ENST, gene_name, chrom) with CDS >= 180 nt in both GTF and EnsDb."""
    cds_len: dict[str, int] = defaultdict(int)
    pid_to_info: dict[str, tuple[str, str, str]] = {}  # pid -> (tid, gname, chrom)

    with open(gtf_path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            cols = line.split("\t", 9)
            if len(cols) < 9 or cols[2] != "CDS":
                continue
            chrom = cols[0]
            if chrom not in PRIMARY_CHROMS:
                continue
            attr = cols[8]
            mp = _PID.search(attr)
            mt = _TID.search(attr)
            if not mp or not mt:
                continue
            pid = mp.group(1)
            tid = mt.group(1)
            cds_len[pid] += int(cols[4]) - int(cols[3]) + 1
            if pid not in pid_to_info:
                mg = _GNAME.search(attr)
                gname = mg.group(1) if mg else (_GID.search(attr).group(1) if _GID.search(attr) else tid)
                pid_to_info[pid] = (tid, gname, chrom)

    pool = []
    for pid, clen in sorted(cds_len.items()):
        if clen < 180:
            continue
        tid, gname, chrom = pid_to_info[pid]
        if (pid, tid) in ensdb_valid:
            pool.append((pid, tid, gname, chrom))
    return pool


def build_ladder(pool: list[tuple[str, str, str, str]]) -> set[str]:
    """Emit matched prefix ladder for N = 100 .. 1,000,000. Return set of ENSTs in N <= 10,000."""
    LADDER_DIR.mkdir(parents=True, exist_ok=True)
    rng = random.Random(SEED)
    max_n = max(SIZES)
    picks = [rng.choice(pool) for _ in range(max_n)]

    for n in SIZES:
        sub = picks[:n]
        with open(LADDER_DIR / f"q_{n}.bed", "w") as fb, \
             open(LADDER_DIR / f"ids_{n}.txt", "w") as fi, \
             open(LADDER_DIR / f"enst_{n}.txt", "w") as fe, \
             open(LADDER_DIR / f"tv_{n}.tsv", "w") as ft:
            for i, (pid, tid, gname, _) in enumerate(sub, 1):
                fb.write(f"{pid}\t{AA_START}\t{AA_END}\tdom_{i}\n")
                fi.write(f"{pid}\n")
                fe.write(f"{tid}\n")
                ft.write(f"{gname}\t{tid}\tp.{AA_START}_{AA_END}\n")
        print(f"Wrote ladder N={n:,}")

    # Return unique ENSTs across first 10,000 queries (used for geneplot and TransVar databases)
    return {tid for _, tid, _, _ in picks[:10000]}


def build_geneplot_and_transvar_inputs(
    gtf_path: Path,
    pool: list[tuple[str, str, str, str]],
    target_tids: set[str],
) -> None:
    """Build realistic human GFF3/DB + .ipr for geneplot and chr-prefixed GTF/DB for TransVar."""
    # Include all queried transcripts (up to N=10,000 -> ~9,000+ distinct human transcripts)
    # plus ensure geneplot/TransVar see a large multi-thousand-gene human annotation.
    pool_by_tid = {tid: (pid, gname, chrom) for pid, tid, gname, chrom in pool}
    keep_tids = set(target_tids)
    # Pad up to 15,000 distinct human coding transcripts for realistic DB size
    for pid, tid, gname, chrom in pool:
        if len(keep_tids) >= 15000:
            break
        keep_tids.add(tid)

    gff3_path = WORK / "geneplot_human.gff3"
    tv_gtf_path = WORK / "transvar_human.gtf"
    ipr_path = WORK / "geneplot_human.ipr"
    map_path = WORK / "ensp_enst.tsv"

    genes_needed: set[tuple[str, str]] = set()
    mrnas = []
    children = []
    tv_lines = []

    with open(gtf_path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 9:
                continue
            chrom, src, ftype, start, end, score, strand, phase, attr = cols
            if chrom not in PRIMARY_CHROMS:
                continue
            mt = _TID.search(attr)
            if not mt:
                continue
            tid = mt.group(1)
            if tid not in keep_tids:
                continue
            mg = _GID.search(attr)
            gid = mg.group(1) if mg else tid
            genes_needed.add((chrom, gid))

            # TransVar chr-prefixed GTF line
            tv_chrom = "chrM" if chrom == "MT" else f"chr{chrom}"
            tv_lines.append(f"{tv_chrom}\t" + "\t".join(cols[1:]) + "\n")

            if ftype == "transcript":
                mrnas.append((chrom, src, int(start), int(end), strand, tid, gid))
            elif ftype in ("exon", "CDS"):
                children.append((chrom, src, ftype, int(start), int(end), strand, phase, tid))

    gene_rows = {}
    tv_gene_lines = []
    with open(gtf_path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 9 or cols[2] != "gene":
                continue
            chrom = cols[0]
            mg = _GID.search(cols[8])
            if mg and (chrom, mg.group(1)) in genes_needed:
                gid = mg.group(1)
                gene_rows[(chrom, gid)] = (chrom, cols[1], int(cols[3]), int(cols[4]), cols[6], gid)
                tv_chrom = "chrM" if chrom == "MT" else f"chr{chrom}"
                tv_gene_lines.append(f"{tv_chrom}\t" + "\t".join(cols[1:]) + "\n")

    # Write geneplot GFF3
    with open(gff3_path, "w") as out:
        out.write("##gff-version 3\n")
        for (chrom, gid), (_, src, s, e, st, _) in sorted(gene_rows.items()):
            out.write(f"{chrom}\t{src}\tgene\t{s}\t{e}\t.\t{st}\t.\tID=gene:{gid};Name={gid}\n")
        for chrom, src, s, e, st, tid, gid in mrnas:
            out.write(f"{chrom}\t{src}\tmRNA\t{s}\t{e}\t.\t{st}\t.\tID=transcript:{tid};Parent=gene:{gid};Name={tid}\n")
        c_idx = defaultdict(int)
        e_idx = defaultdict(int)
        for chrom, src, ftype, s, e, st, phase, tid in children:
            if ftype == "CDS":
                c_idx[tid] += 1
                fid = f"cds:{tid}:{c_idx[tid]}"
            else:
                e_idx[tid] += 1
                fid = f"exon:{tid}:{e_idx[tid]}"
            out.write(f"{chrom}\t{src}\t{ftype}\t{s}\t{e}\t.\t{st}\t{phase}\tID={fid};Parent=transcript:{tid}\n")
    print(f"Wrote {gff3_path} ({len(gene_rows):,} genes, {len(mrnas):,} mRNAs)")

    # Write ensp_enst.tsv and geneplot_human.ipr
    with open(map_path, "w") as fm, open(ipr_path, "w") as fi:
        for tid in sorted(keep_tids):
            if tid not in pool_by_tid:
                continue
            pid, _, _ = pool_by_tid[tid]
            fm.write(f"{pid}\t{tid}\n")
            fi.write("\t".join([
                pid, "-", "0", "Pfam", "PF00001", "domain", str(AA_START), str(AA_END),
                "-", "T", "-", "IPR000001", "-",
            ]) + "\n")
    print(f"Wrote {map_path} and {ipr_path}")

    # Build gffutils SQLite DB for geneplot
    if not Path(str(gff3_path) + ".db").exists():
        print("Building geneplot gffutils SQLite DB ...")
        orig = os.getcwd()
        os.chdir(WORK / "logs")
        try:
            with contextlib.redirect_stdout(io.StringIO()):
                import geneplot as gp
                gp.createGFFdb(str(gff3_path))
        finally:
            os.chdir(orig)
        print(f"Built {gff3_path}.db")

    # Write TransVar GTF and build transvardb
    with open(tv_gtf_path, "w") as out:
        for line in tv_gene_lines:
            out.write(line)
        for line in tv_lines:
            out.write(line)
    tv_db = Path(str(tv_gtf_path) + ".transvardb")
    if not tv_db.exists():
        env = os.environ.copy()
        env["PATH"] = (
            "/usersoftware/peerd/sotougl/.conda/envs/samtools_env/bin:"
            "/usersoftware/peerd/sotougl/.conda/envs/fastcds_bench/bin:"
            + env.get("PATH", "")
        )
        print("Indexing TransVar GTF database ...")
        subprocess.run(["transvar", "index", "--ensembl", str(tv_gtf_path)], check=True, env=env)
        subprocess.run(
            ["transvar", "config", "-k", "reference", "-v", str(GENOME_FA), "--refversion", "hg38"],
            check=True,
            env=env,
            stdout=subprocess.DEVNULL,
        )
        print(f"Built {tv_db}")


def main() -> None:
    WORK.mkdir(parents=True, exist_ok=True)
    (WORK / "logs").mkdir(parents=True, exist_ok=True)

    # 1. Decompress Ensembl 115 GTF and build fastCDS indexes
    gtf_path = WORK / "human_grch38.gtf"
    decompress_gtf(ENS115_GTF_GZ, gtf_path)

    ens_idx = WORK / "human_grch38.idx"
    if not ens_idx.exists():
        print(f"Building fastCDS index {ens_idx} ...")
        subprocess.run([str(FASTCDS_BIN), "index", "--gtf", str(gtf_path), "--out", str(ens_idx)], check=True)

    refseq_idx = WORK / "refseq_grch38.idx"
    if not refseq_idx.exists():
        print(f"Building fastCDS RefSeq index {refseq_idx} ...")
        subprocess.run([str(FASTCDS_BIN), "index", "--gtf", str(REFSEQ_GTF), "--out", str(refseq_idx)], check=True)

    # 2. Load EnsDb v113 protein pool and intersect with Ensembl 115 GTF
    ensdb_valid = load_ensdb_valid_proteins(ENSDB_SQLITE)
    pool = parse_gtf_pool(gtf_path, ensdb_valid)
    print(f"Matched coding protein pool (length >= 60 aa in both GTF & EnsDb v113): {len(pool):,}")

    # 3. Build matched prefix query ladder (N = 100 .. 1,000,000)
    target_tids = build_ladder(pool)

    # 4. Build geneplot & TransVar human databases
    build_geneplot_and_transvar_inputs(gtf_path, pool, target_tids)
    print("Speed benchmark input preparation complete.")


if __name__ == "__main__":
    main()
