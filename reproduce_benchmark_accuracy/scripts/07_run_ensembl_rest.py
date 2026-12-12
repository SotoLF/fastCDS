#!/usr/bin/env python3
"""Run Ensembl REST API (/map/translation) on the GRCh38 discordant-transcript tiles.

Maps each RefSeq transcript_id -> Ensembl protein ID (ENSP) via work/crossrefs.tsv,
then queries https://rest.ensembl.org/map/translation/{ENSP}/{aa_start}..{aa_end}
with rate limiting (--qps 12, --workers 12) and checkpoint/resume support.

Output: results/ensembl_rest_raw.tsv
  Columns: query_id  chrom  start  end  strand  status
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import sys
import threading
import time
import urllib.error
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
WORK = ROOT / "work"
RESULTS = ROOT / "results"

REST_URL = "https://rest.ensembl.org/map/translation/{pid}/{start}..{end}?content-type=application/json"


def query_one(pid: str, start: int, end: int, retries: int = 4) -> tuple[list[tuple[str, int, int, str]], str]:
    url = REST_URL.format(pid=pid, start=start, end=end)
    backoff = 1.0
    for attempt in range(retries):
        try:
            req = urllib.request.Request(
                url,
                headers={"Accept": "application/json", "User-Agent": "fastCDS-benchmark/2.5"},
            )
            with urllib.request.urlopen(req, timeout=30) as r:
                data = json.loads(r.read().decode("utf-8"))
            mappings = data.get("mappings", [])
            if not mappings:
                return [], "no_result"
            out = []
            for m in mappings:
                if m.get("gap", 0):
                    continue
                st = m.get("strand")
                strand = "+" if st == 1 else ("-" if st == -1 else ".")
                out.append((str(m["seq_region_name"]), int(m["start"]), int(m["end"]), strand))
            return out, ("ok" if out else "no_result")
        except urllib.error.HTTPError as e:
            if e.code == 429:
                ra = e.headers.get("Retry-After")
                time.sleep(float(ra) if ra else backoff)
                backoff *= 2
                continue
            if e.code in (400, 404):
                return [], "no_result"
            if attempt == retries - 1:
                return [], f"error_http{e.code}"
            time.sleep(backoff)
            backoff *= 2
        except (urllib.error.URLError, TimeoutError, json.JSONDecodeError, OSError):
            if attempt == retries - 1:
                return [], "error_retries_exhausted"
            time.sleep(backoff)
            backoff *= 2
    return [], "error_retries_exhausted"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--tiles", type=Path, default=WORK / "discordant_tiles.tsv.gz")
    ap.add_argument("--crossrefs", type=Path, default=WORK / "crossrefs.tsv")
    ap.add_argument("--out", type=Path, default=RESULTS / "ensembl_rest_raw.tsv")
    ap.add_argument("--qps", type=float, default=12.0)
    ap.add_argument("--workers", type=int, default=12)
    args = ap.parse_args()

    args.out.parent.mkdir(parents=True, exist_ok=True)
    ckpt = args.out.with_suffix(".ckpt.jsonl")

    tx_to_ensp: dict[str, str] = {}
    with open(args.crossrefs) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            tx_to_ensp[r["transcript_id"]] = r["ensp_base"]

    tiles = []
    with gzip.open(args.tiles, "rt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            tiles.append((r["query_id"], r["transcript_id"], int(r["aa_start"]), int(r["aa_end"])))

    # Load existing checkpoint if resuming
    done: dict[str, tuple[list[tuple[str, int, int, str]], str]] = {}
    if ckpt.exists():
        with open(ckpt) as f:
            for line in f:
                if not line.strip():
                    continue
                rec = json.loads(line)
                done[rec["qid"]] = ([tuple(x) for x in rec["blocks"]], rec["status"])
        print(f"Loaded {len(done):,} cached results from {ckpt}", file=sys.stderr)

    to_query = []
    for qid, tid, s, e in tiles:
        if qid in done:
            continue
        ensp = tx_to_ensp.get(tid, "")
        if not ensp:
            done[qid] = ([], "no_ensembl_xref")
        else:
            to_query.append((qid, ensp, s, e))

    print(f"Total tiles: {len(tiles):,}; to query live: {len(to_query):,}", file=sys.stderr)

    if to_query:
        lock = threading.Lock()
        next_slot = [time.monotonic()]
        min_gap = 1.0 / args.qps

        def paced_task(item):
            qid, ensp, s, e = item
            with lock:
                now = time.monotonic()
                wait = next_slot[0] - now
                if wait > 0:
                    slot = next_slot[0]
                    next_slot[0] = slot + min_gap
                else:
                    slot = now
                    next_slot[0] = now + min_gap
            if wait > 0:
                time.sleep(wait)
            blocks, status = query_one(ensp, s, e)
            return qid, blocks, status

        t0 = time.monotonic()
        completed = 0
        with open(ckpt, "a") as ck_f, ThreadPoolExecutor(max_workers=args.workers) as ex:
            futs = [ex.submit(paced_task, item) for item in to_query]
            for fut in as_completed(futs):
                qid, blocks, status = fut.result()
                done[qid] = (blocks, status)
                ck_f.write(json.dumps({"qid": qid, "blocks": blocks, "status": status}) + "\n")
                completed += 1
                if completed % 1000 == 0 or completed == len(to_query):
                    ck_f.flush()
                    el = time.monotonic() - t0
                    rate = completed / el if el > 0 else 0
                    eta = (len(to_query) - completed) / rate if rate > 0 else 0
                    print(
                        f"  Ensembl REST: {completed:,}/{len(to_query):,} "
                        f"({rate:.1f} q/s, elapsed {el/60:.1f}m, ETA {eta/60:.1f}m)",
                        file=sys.stderr,
                    )

    # Write final ordered TSV
    n_ok = 0
    with open(args.out, "w") as out:
        out.write("query_id\tchrom\tstart\tend\tstrand\tstatus\n")
        for qid, _, _, _ in tiles:
            blocks, status = done.get(qid, ([], "error_missing"))
            if status == "ok" and blocks:
                n_ok += 1
                for c, s, e, st in blocks:
                    out.write(f"{qid}\t{c}\t{s}\t{e}\t{st}\tok\n")
            else:
                out.write(f"{qid}\tNA\tNA\tNA\tNA\t{status}\n")
    print(f"Wrote {args.out} (ok={n_ok:,}/{len(tiles):,})", file=sys.stderr)


if __name__ == "__main__":
    main()
