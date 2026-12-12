#!/usr/bin/env python3
"""Run UniProt Proteins API (/coordinates) on the GRCh38 discordant-transcript tiles.

Maps each RefSeq transcript_id -> UniProt accession (and ENSP) via work/crossrefs.tsv,
fetches GET https://www.ebi.ac.uk/proteins/api/coordinates/{acc} once per unique
UniProt accession (<=176 requests), caches the raw API JSON in work/uniprot_api_cache.json,
and extracts the genomic exon blocks for every tile (aa_start..aa_end) using the same
exon-table slicing logic as fastCDS's UniProt benchmark (matched/run_uniprot.py).

Selection of gnCoordinate entry within a UniProt record:
  1. Exact match on ensemblTranslationId == cross-referenced ENSP (version-stripped).
  2. Fallback: gnCoordinate on the query transcript's primary chromosome whose genomic
     span overlaps the RefSeq CDS span (largest overlap wins).

Output: results/uniprot_api_raw.tsv
  Columns: query_id  chrom  start  end  strand  status
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import re
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
WORK = ROOT / "work"
RESULTS = ROOT / "results"

ACC_URL = "https://www.ebi.ac.uk/proteins/api/coordinates/{acc}"
ENSP_URL = "https://www.ebi.ac.uk/proteins/api/coordinates?size=1&ensembl={ensp}"


def fetch_json(url: str, retries: int = 4):
    req = urllib.request.Request(
        url,
        headers={"Accept": "application/json", "User-Agent": "fastCDS-benchmark/2.5"},
    )
    backoff = 1.0
    for attempt in range(retries):
        try:
            with urllib.request.urlopen(req, timeout=60) as r:
                return json.loads(r.read().decode("utf-8"))
        except urllib.error.HTTPError as e:
            if e.code in (400, 404):
                return None
            if attempt == retries - 1:
                return None
            time.sleep(backoff)
            backoff *= 2
        except (urllib.error.URLError, TimeoutError, json.JSONDecodeError, OSError):
            if attempt == retries - 1:
                return None
            time.sleep(backoff)
            backoff *= 2
    return None


def load_refseq_cds_spans(gtf_path: Path) -> dict[str, tuple[int, int]]:
    """transcript_id -> (min_cds_pos, max_cds_pos) from discordant_refseq.gtf."""
    tid_re = re.compile(r'transcript_id "([^"]+)"')
    spans: dict[str, list[int]] = {}
    with open(gtf_path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            cols = line.split("\t")
            if len(cols) < 9 or cols[2] != "CDS":
                continue
            m = tid_re.search(cols[8])
            if not m:
                continue
            tid = m.group(1)
            s, e = int(cols[3]), int(cols[4])
            if tid not in spans:
                spans[tid] = [s, e]
            else:
                spans[tid][0] = min(spans[tid][0], s)
                spans[tid][1] = max(spans[tid][1], e)
    return {k: (v[0], v[1]) for k, v in spans.items()}


def extract_coding_positions(g: dict) -> tuple[str, str, list[int]]:
    """From one gnCoordinate object, return (chrom, strand, coding_genome_positions_5to3)."""
    loc = g.get("genomicLocation") or {}
    chrom = str(loc.get("chromosome", ""))
    if chrom.startswith("chr"):
        chrom = chrom[3:]
    rev = bool(loc.get("reverseStrand", False))
    strand = "-" if rev else "+"
    pos: list[int] = []
    for ex in loc.get("exon", []):
        gl = ex.get("genomeLocation") or {}
        if "proteinLocation" not in ex or "begin" not in gl or "end" not in gl:
            continue
        gb = gl["begin"].get("position")
        ge = gl["end"].get("position")
        if gb is None or ge is None:
            continue
        gb, ge = int(gb), int(ge)
        if rev:
            # On reverse strand, UniProt stores begin > end (or begin <= end); handle both safely
            hi, lo = max(gb, ge), min(gb, ge)
            pos.extend(range(hi, lo - 1, -1))
        else:
            lo, hi = min(gb, ge), max(gb, ge)
            pos.extend(range(lo, hi + 1))
    return chrom, strand, pos


def find_ensp_gn(entry: dict | None, ensp_base: str) -> tuple[str, str, list[int], str] | None:
    """Return exact ensemblTranslationId match inside a UniProt /coordinates entry."""
    if not entry or not ensp_base:
        return None
    for g in entry.get("gnCoordinate") or []:
        tid = (g.get("ensemblTranslationId") or "").split(".")[0]
        if tid == ensp_base:
            c, st, pos = extract_coding_positions(g)
            if pos:
                return c, st, pos, "ensp_match"
    return None


def select_gn_coordinate(
    entry: dict | None,
    ensp_base: str,
    target_chrom: str,
    target_span: tuple[int, int] | None,
) -> tuple[str, str, list[int], str] | None:
    """Pick the best gnCoordinate in a UniProt /coordinates entry."""
    exact = find_ensp_gn(entry, ensp_base)
    if exact is not None:
        return exact
    if not entry:
        return None
    gns = entry.get("gnCoordinate") or []
    if not gns:
        return None

    # Fallback: locus overlap on same chromosome (only when no exact ENSP match exists anywhere)
    best = None
    best_ov = 0
    for g in gns:
        c, st, pos = extract_coding_positions(g)
        if not pos or c != target_chrom:
            continue
        if target_span is not None:
            lo, hi = min(pos), max(pos)
            ov = min(hi, target_span[1]) - max(lo, target_span[0]) + 1
            if ov > best_ov:
                best_ov = ov
                best = (c, st, pos, "locus_match")
        elif best is None:
            best = (c, st, pos, "chrom_match")
    return best


def slice_blocks(chrom: str, strand: str, pos: list[int], aa_start: int, aa_end: int) -> list[tuple[str, int, int, str]]:
    window = sorted(pos[(aa_start - 1) * 3 : aa_end * 3])
    if len(window) < (aa_end - aa_start + 1) * 3:
        return []
    out: list[tuple[str, int, int, str]] = []
    start = None
    for i, p in enumerate(window):
        if start is None:
            start = p
        if i + 1 == len(window) or window[i + 1] != p + 1:
            out.append((chrom, start, p, strand))
            start = None
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--tiles", type=Path, default=WORK / "discordant_tiles.tsv.gz")
    ap.add_argument("--crossrefs", type=Path, default=WORK / "crossrefs.tsv")
    ap.add_argument("--gtf", type=Path, default=WORK / "discordant_refseq.gtf")
    ap.add_argument("--cache", type=Path, default=WORK / "uniprot_api_cache.json")
    ap.add_argument("--out", type=Path, default=RESULTS / "uniprot_api_raw.tsv")
    args = ap.parse_args()

    args.out.parent.mkdir(parents=True, exist_ok=True)
    cds_spans = load_refseq_cds_spans(args.gtf)

    xrefs: dict[str, dict] = {}
    unique_accs: set[str] = set()
    with open(args.crossrefs) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            xrefs[r["transcript_id"]] = r
            if r["uniprot_acc"]:
                unique_accs.add(r["uniprot_acc"])

    # Fetch /coordinates/{acc} for every unique accession (with disk cache)
    cache: dict[str, dict | None] = {}
    if args.cache.exists():
        cache = json.load(open(args.cache))
        print(f"Loaded {len(cache)} cached UniProt entries from {args.cache}", file=sys.stderr)

    missing_accs = sorted(unique_accs - set(cache.keys()))
    if missing_accs:
        print(f"Fetching {len(missing_accs)} entries from UniProt Proteins API /coordinates ...", file=sys.stderr)
        for i, acc in enumerate(missing_accs, 1):
            cache[acc] = fetch_json(ACC_URL.format(acc=acc))
            time.sleep(0.12)
            if i % 25 == 0 or i == len(missing_accs):
                print(f"  fetched {i}/{len(missing_accs)}", file=sys.stderr)
        with open(args.cache, "w") as f:
            json.dump(cache, f)

    # Query /coordinates?size=5&ensembl={ensp} for EVERY transcript that did not
    # have an exact ENSP match inside /coordinates/{canonical_acc} (important for
    # alternative isoforms like Q9BVN2-3 whose exon table is NOT returned under Q9BVN2).
    ensp_cache_path = args.cache.with_name("uniprot_api_ensp_cache.json")
    ensp_cache: dict[str, list | None] = json.load(open(ensp_cache_path)) if ensp_cache_path.exists() else {}
    need_ensp_fallback = []
    for tid, xr in xrefs.items():
        acc = xr["uniprot_acc"]
        ensp = xr["ensp_base"]
        if not ensp:
            continue
        exact = find_ensp_gn(cache.get(acc), ensp) if acc else None
        if exact is None and ensp not in ensp_cache:
            need_ensp_fallback.append(ensp)
    need_ensp_fallback = sorted(set(need_ensp_fallback))
    if need_ensp_fallback:
        print(f"Fetching {len(need_ensp_fallback)} isoform ENSPs from UniProt API ?ensembl= ...", file=sys.stderr)
        for i, ensp in enumerate(need_ensp_fallback, 1):
            ensp_cache[ensp] = fetch_json(ENSP_URL.replace("size=1", "size=5").format(ensp=ensp))
            time.sleep(0.15)
            if i % 20 == 0 or i == len(need_ensp_fallback):
                print(f"  fetched {i}/{len(need_ensp_fallback)}", file=sys.stderr)
        with open(ensp_cache_path, "w") as f:
            json.dump(ensp_cache, f)

    # Pre-resolve coding positions per discordant transcript:
    #   1. Exact ENSP match in /coordinates/{acc}
    #   2. Exact ENSP match in /coordinates?ensembl={ensp} (returns isoform entry e.g. Q9BVN2-3)
    #   3. Locus match in /coordinates/{acc} ONLY if isoform sequence length matches or no ENSP xref
    tx_coords: dict[str, tuple[str, str, list[int], str] | None] = {}
    tx_status: dict[str, str] = {}
    for tid, xr in xrefs.items():
        acc = xr["uniprot_acc"]
        ensp = xr["ensp_base"]
        sel = find_ensp_gn(cache.get(acc), ensp) if (acc and ensp) else None
        if sel is None and ensp and ensp_cache.get(ensp):
            for ent in ensp_cache[ensp]:
                sel = find_ensp_gn(ent, ensp)
                if sel is not None:
                    sel = (sel[0], sel[1], sel[2], "ensp_api_isoform_match")
                    break
        if sel is None and acc and not ensp:
            sel = select_gn_coordinate(cache.get(acc), "", xr["chrom"], cds_spans.get(tid))
        if sel is not None:
            tx_coords[tid] = sel
            tx_status[tid] = sel[3]
        elif not acc and not ensp:
            tx_coords[tid] = None
            tx_status[tid] = "no_uniprot_xref"
        elif acc and not cache.get(acc) and not (ensp and ensp_cache.get(ensp)):
            tx_coords[tid] = None
            tx_status[tid] = "no_api_coordinates"
        else:
            tx_coords[tid] = None
            tx_status[tid] = "isoform_not_in_uniprot_coords"

    # Summary of transcript-level resolution
    from collections import Counter
    print("UniProt API transcript coordinate resolution:", Counter(tx_status.values()), file=sys.stderr)

    # Emit tile coordinates
    n_ok = 0
    n_total = 0
    with gzip.open(args.tiles, "rt") as fin, open(args.out, "w") as out:
        out.write("query_id\tchrom\tstart\tend\tstrand\tstatus\n")
        for r in csv.DictReader(fin, delimiter="\t"):
            n_total += 1
            qid = r["query_id"]
            tid = r["transcript_id"]
            aa_s, aa_e = int(r["aa_start"]), int(r["aa_end"])
            sel = tx_coords.get(tid)
            if sel is None:
                out.write(f"{qid}\tNA\tNA\tNA\tNA\t{tx_status.get(tid, 'no_result')}\n")
                continue
            chrom, strand, pos, _ = sel
            bl = slice_blocks(chrom, strand, pos, aa_s, aa_e)
            if not bl:
                out.write(f"{qid}\tNA\tNA\tNA\tNA\tout_of_range\n")
            else:
                n_ok += 1
                for c, s, e, st in bl:
                    out.write(f"{qid}\t{c}\t{s}\t{e}\t{st}\tok\n")

    print(f"Wrote {args.out} (ok={n_ok:,}/{n_total:,})", file=sys.stderr)


if __name__ == "__main__":
    main()
