#!/usr/bin/env python3
"""Run Ensembl REST API and UniProt Proteins API on the fixed 1,000-transcript
GRCh38 concordant sample (work/concordant/concordant_sample_1000.tsv)."""

from __future__ import annotations

import csv
import json
import threading
import time
import urllib.error
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
WORK = ROOT / "work" / "concordant"
OUT_DIR = ROOT / "results" / "concordant"

REST_URL = "https://rest.ensembl.org/map/translation/{pid}/{start}..{end}?content-type=application/json"
UNIPROT_URL = "https://www.ebi.ac.uk/proteins/api/coordinates?size=1&ensembl={ensp}"

_rate_lock = threading.Lock()
_last_t = [0.0]


def throttle(qps: float) -> None:
    min_dt = 1.0 / qps
    with _rate_lock:
        now = time.perf_counter()
        wait = _last_t[0] + min_dt - now
        if wait > 0:
            time.sleep(wait)
            now = time.perf_counter()
        _last_t[0] = now


def fetch_rest(r: dict) -> list[str]:
    qid = r["query_id"]
    ensp = r["ensp_base"]
    if not ensp:
        return [f"{qid}\tNA\tNA\tNA\tNA\tno_xref\n"]
    url = REST_URL.format(pid=ensp, start=r["aa_start"], end=r["aa_end"])
    backoff = 1.0
    for attempt in range(4):
        throttle(12.0)
        try:
            req = urllib.request.Request(url, headers={"Accept": "application/json", "User-Agent": "fastCDS-conc-bench"})
            with urllib.request.urlopen(req, timeout=30) as resp:
                data = json.loads(resp.read().decode("utf-8"))
            maps = [m for m in data.get("mappings", []) if not m.get("gap", 0)]
            if not maps:
                return [f"{qid}\tNA\tNA\tNA\tNA\tno_result\n"]
            lines = []
            for m in maps:
                st = "+" if m.get("strand") == 1 else ("-" if m.get("strand") == -1 else ".")
                lines.append(f"{qid}\t{m['seq_region_name']}\t{int(m['start'])}\t{int(m['end'])}\t{st}\tok\n")
            return lines
        except urllib.error.HTTPError as e:
            if e.code == 429:
                ra = e.headers.get("Retry-After")
                time.sleep(float(ra) if ra else backoff)
                backoff *= 2
                continue
            if e.code in (400, 404):
                return [f"{qid}\tNA\tNA\tNA\tNA\tno_result\n"]
            time.sleep(backoff)
            backoff *= 2
        except Exception:
            time.sleep(backoff)
            backoff *= 2
    return [f"{qid}\tNA\tNA\tNA\tNA\terror\n"]


def slice_uniprot_exons(gn: dict, aa_start: int, aa_end: int) -> tuple[str, str, list[tuple[int, int]]]:
    gloc = gn.get("genomicLocation", {})
    chrom = str(gloc.get("chromosome", ""))
    strand = "-" if gloc.get("reverseStrand") else "+"
    exons = gloc.get("exon", [])
    q_bp0 = (aa_start - 1) * 3
    q_bp1 = aa_end * 3
    cur = 0
    blocks = []
    for ex in exons:
        gl = ex.get("genomeLocation", {})
        b_pos = gl.get("begin", {}).get("position")
        e_pos = gl.get("end", {}).get("position")
        if b_pos is None or e_pos is None:
            continue
        b_pos, e_pos = int(b_pos), int(e_pos)
        lo, hi = min(b_pos, e_pos), max(b_pos, e_pos)
        elen = hi - lo + 1
        ov0 = max(q_bp0, cur)
        ov1 = min(q_bp1, cur + elen)
        if ov1 > ov0:
            off0 = ov0 - cur
            off1 = ov1 - cur
            if strand == "+":
                s = lo + off0
                e = lo + off1 - 1
            else:
                e = hi - off0
                s = hi - off1 + 1
            blocks.append((min(s, e), max(s, e)))
        cur += elen
    return chrom, strand, sorted(blocks)


def fetch_uniprot(r: dict) -> list[str]:
    qid = r["query_id"]
    ensp = r["ensp_base"]
    if not ensp:
        return [f"{qid}\tNA\tNA\tNA\tNA\tno_xref\n"]
    url = UNIPROT_URL.format(ensp=ensp)
    backoff = 1.0
    for attempt in range(4):
        try:
            req = urllib.request.Request(url, headers={"Accept": "application/json", "User-Agent": "fastCDS-conc-bench"})
            with urllib.request.urlopen(req, timeout=45) as resp:
                data = json.loads(resp.read().decode("utf-8"))
            if not isinstance(data, list) or not data:
                return [f"{qid}\tNA\tNA\tNA\tNA\tno_result\n"]
            # Find gnCoordinate matching exact ENSP
            chosen = None
            for entry in data:
                for gn in entry.get("gnCoordinate", []):
                    tid = str(gn.get("ensemblTranslationId", "")).split(".", 1)[0]
                    if tid == ensp:
                        chosen = gn
                        break
                if chosen:
                    break
            if chosen is None:
                gns = data[0].get("gnCoordinate", [])
                chosen = gns[0] if gns else None
            if chosen is None:
                return [f"{qid}\tNA\tNA\tNA\tNA\tno_result\n"]
            chrom, strand, blks = slice_uniprot_exons(chosen, int(r["aa_start"]), int(r["aa_end"]))
            if not blks:
                return [f"{qid}\tNA\tNA\tNA\tNA\tno_result\n"]
            return [f"{qid}\t{chrom}\t{s}\t{e}\t{strand}\tok\n" for s, e in blks]
        except urllib.error.HTTPError as e:
            if e.code in (400, 404):
                return [f"{qid}\tNA\tNA\tNA\tNA\tno_result\n"]
            time.sleep(backoff)
            backoff *= 2
        except Exception:
            time.sleep(backoff)
            backoff *= 2
    return [f"{qid}\tNA\tNA\tNA\tNA\terror\n"]


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    with open(WORK / "concordant_sample_1000.tsv") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))

    t0 = time.perf_counter()
    print(f"Running Ensembl REST API on {len(rows)} concordant transcripts...", flush=True)
    rest_lines = []
    with ThreadPoolExecutor(max_workers=12) as ex:
        for lines in ex.map(fetch_rest, rows):
            rest_lines.extend(lines)
    with open(OUT_DIR / "ensembl_rest_sample1000_raw.tsv", "w") as out:
        out.write("query_id\tchrom\tstart\tend\tstrand\tstatus\n")
        out.writelines(rest_lines)
    print(f"Ensembl REST sample1000 done in {time.perf_counter()-t0:.1f}s", flush=True)

    t1 = time.perf_counter()
    print(f"Running UniProt Proteins API on {len(rows)} concordant transcripts...", flush=True)
    up_lines = []
    with ThreadPoolExecutor(max_workers=8) as ex:
        for lines in ex.map(fetch_uniprot, rows):
            up_lines.extend(lines)
    with open(OUT_DIR / "uniprot_api_sample1000_raw.tsv", "w") as out:
        out.write("query_id\tchrom\tstart\tend\tstrand\tstatus\n")
        out.writelines(up_lines)
    print(f"UniProt API sample1000 done in {time.perf_counter()-t1:.1f}s", flush=True)


if __name__ == "__main__":
    main()
