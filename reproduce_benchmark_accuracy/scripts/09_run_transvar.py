#!/usr/bin/env python3
"""Run TransVar (panno) on all 20,649 GRCh38 discordant-transcript tiles.

Indexes work/discordant_refseq.gtf (with transcript_biotype normalized from
RefSeq "mRNA" to "protein_coding", which TransVar's coding_tpts() requires)
against the exact GRCh38.p14 genomic FASTA, then runs `transvar panno` in two
modes:
  1. Position-only range (`p.<start>_<end>`): skips TransVar's reference-AA
     verification so discordant-sequence transcripts are not automatically
     rejected at the endpoints. -> results/transvar_raw.tsv
  2. Standard HGVS range (`p.<AA_s><start>_<AA_e><end>`): includes the RefSeq
     protein endpoint residues, testing standard HGVS behavior when RefSeq
     disagrees with the reference genome. -> results/transvar_hgvs_raw.tsv

Note: TransVar's `annotate_region_protein_transcript1` only emits a single
enclosing genomic span (`chrom:g.START_END`), never per-exon CDS intervals.
Both exon-level and span-level accuracy are scored downstream.
"""

from __future__ import annotations

import csv
import gzip
import os
import re
import subprocess
import sys
import time
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
REPO = ROOT.parent
WORK = ROOT / "work"
RESULTS = ROOT / "results"
GENOME_FNA = REPO / "reproduce_grch37_grch38_results" / "data" / "grch38" / "GCF_000001405.40_GRCh38.p14_genomic.fna"


def load_fasta(path: Path) -> dict[str, str]:
    seqs: dict[str, str] = {}
    cur = None
    buf: list[str] = []
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                if cur is not None:
                    seqs[cur] = "".join(buf)
                cur = line[1:].split()[0]
                buf = []
            elif cur is not None:
                buf.append(line.strip())
    if cur is not None:
        seqs[cur] = "".join(buf)
    return seqs


def parse_gcoord(coord_col: str) -> tuple[str, int, int] | None:
    """Parse `NC_000019.10:g.5844780_5844839/c.1_60/p.M1_L20` -> (chrom, start, end)."""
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


def ensure_transvar_db(env: dict[str, str]) -> Path:
    tv_gtf = WORK / "discordant_refseq_tv.gtf"
    tv_db = WORK / "discordant_refseq_tv.gtf.transvardb"
    if not tv_db.exists():
        with open(WORK / "discordant_refseq.gtf") as fin, open(tv_gtf, "w") as fout:
            for line in fin:
                fout.write(line.replace('transcript_biotype "mRNA"', 'transcript_biotype "protein_coding"'))
        subprocess.run(
            ["transvar", "index", "--ensembl", str(tv_gtf)],
            check=True,
            env=env,
        )
    # Ensure hg38 reference is configured
    subprocess.run(
        ["transvar", "config", "-k", "reference", "-v", str(GENOME_FNA), "--refversion", "hg38"],
        check=True,
        env=env,
        stdout=subprocess.DEVNULL,
    )
    return tv_db


def run_mode(
    tiles: list[dict],
    prot_seqs: dict[str, str],
    tv_db: Path,
    out_path: Path,
    with_aa: bool,
    env: dict[str, str],
) -> None:
    # Build input table: gene_symbol \t transcript_id \t mutation \t query_id
    lines = []
    key_to_qids: dict[str, list[str]] = defaultdict(list)
    for r in tiles:
        gene = r["gene_symbol"]
        tid = r["transcript_id"]
        pid = r["protein_id"]
        s, e = int(r["aa_start"]), int(r["aa_end"])
        if with_aa:
            seq = prot_seqs.get(pid, "")
            aa_s = seq[s - 1] if 1 <= s <= len(seq) else ""
            aa_e = seq[e - 1] if 1 <= e <= len(seq) else ""
            mut = f"p.{aa_s}{s}_{aa_e}{e}" if s != e else f"p.{aa_s}{s}"
        else:
            mut = f"p.{s}_{e}" if s != e else f"p.{s}"
        inp_key = f"{gene}|{tid}|{mut}"
        if inp_key not in key_to_qids:
            lines.append(f"{gene}\t{tid}\t{mut}\n")
        key_to_qids[inp_key].append(r["query_id"])

    base_cmd = [
        "transvar", "panno",
        "-l", "/dev/stdin",
        "-g", "1", "-t", "2", "-m", "3",
        "--refversion", "hg38",
        "--ensembl", str(tv_db),
        "--noheader",
    ]
    t0 = time.perf_counter()
    # Parallelize in chunks across 12 workers
    chunk_sz = 1000
    chunks = [lines[i : i + chunk_sz] for i in range(0, len(lines), chunk_sz)]

    def run_chunk(chunk_lines: list[str]) -> str:
        proc = subprocess.run(base_cmd, input="".join(chunk_lines), capture_output=True, text=True, env=env)
        return proc.stdout

    all_stdout: list[str] = []
    with ThreadPoolExecutor(max_workers=12) as ex:
        for out_txt in ex.map(run_chunk, chunks):
            all_stdout.append(out_txt)
    el = time.perf_counter() - t0
    print(f"TransVar ({'HGVS' if with_aa else 'pos-only'}) finished in {el:.1f}s ({len(chunks)} chunks)",
          file=sys.stderr)

    # Parse stdout keyed by (input_col, transcript_id)
    parsed: dict[tuple[str, str], tuple[str, int, int, str, str]] = {}
    for out_txt in all_stdout:
      for line in out_txt.splitlines():
        if not line or line.startswith("#"):
            continue
        parts = line.split("\t")
        if len(parts) < 6:
            continue
        inp_key = parts[0]
        tx_col = parts[1].split()[0]  # e.g. NM_000149.4
        strand = parts[3]
        coord = parse_gcoord(parts[4])
        region = parts[5]
        if coord is not None:
            parsed[(inp_key, tx_col)] = (coord[0], coord[1], coord[2], strand, region)

    n_ok = 0
    with open(out_path, "w") as out:
        out.write("query_id\tchrom\tstart\tend\tstrand\tstatus\n")
        for r in tiles:
            gene, tid, pid = r["gene_symbol"], r["transcript_id"], r["protein_id"]
            s, e = int(r["aa_start"]), int(r["aa_end"])
            if with_aa:
                seq = prot_seqs.get(pid, "")
                aa_s = seq[s - 1] if 1 <= s <= len(seq) else ""
                aa_e = seq[e - 1] if 1 <= e <= len(seq) else ""
                mut = f"p.{aa_s}{s}_{aa_e}{e}" if s != e else f"p.{aa_s}{s}"
            else:
                mut = f"p.{s}_{e}" if s != e else f"p.{s}"
            inp_key = f"{gene}|{tid}|{mut}"
            hit = parsed.get((inp_key, tid))
            if hit is None:
                out.write(f"{r['query_id']}\tNA\tNA\tNA\tNA\tno_result\n")
            else:
                c, gs, ge, st, _ = hit
                out.write(f"{r['query_id']}\t{c}\t{gs}\t{ge}\t{st}\tok\n")
                n_ok += 1
    print(f"Wrote {out_path} (ok={n_ok:,}/{len(tiles):,})", file=sys.stderr)


def main() -> None:
    RESULTS.mkdir(parents=True, exist_ok=True)
    env = os.environ.copy()
    env["PATH"] = (
        "/usersoftware/peerd/sotougl/.conda/envs/samtools_env/bin:"
        "/usersoftware/peerd/sotougl/.conda/envs/fastcds_bench/bin:"
        + env.get("PATH", "")
    )
    tv_db = ensure_transvar_db(env)
    prot_seqs = load_fasta(WORK / "discordant_proteins.faa")
    tiles = list(csv.DictReader(gzip.open(WORK / "discordant_tiles.tsv.gz", "rt"), delimiter="\t"))

    run_mode(tiles, prot_seqs, tv_db, RESULTS / "transvar_raw.tsv", with_aa=False, env=env)
    run_mode(tiles, prot_seqs, tv_db, RESULTS / "transvar_hgvs_raw.tsv", with_aa=True, env=env)


if __name__ == "__main__":
    main()
