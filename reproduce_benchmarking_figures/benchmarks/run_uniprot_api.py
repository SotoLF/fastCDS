"""Query the UniProt Proteins API for a batch of (protein_id, aa_start, aa_end,
query_id) rows and emit the common 6-column TSV (query_id, chrom, start, end,
strand, status) that classify_external.py reads, as run_ensembl_rest.py does.

One /coordinates?ensembl=<ENSP> call per query returns the UniProt entry with
the exon table of each Ensembl translation. The blocks of the query's aa range
are cut from the table of the query ENSP (matched/run_uniprot.py:blocks). An
ENSP that UniProt does not cross-reference is reported as no_result.

--idmap uses /coordinates/<accession> instead: each ENSP is linked to its
UniProt accessions with HUMAN_9606_idmapping.dat.gz, and the entry's exon
tables (one per Ensembl translation, each tagged with its ENSP) are fetched by
accession. Same exon tables, a different lookup; use it when the ?ensembl=
search is down. With --ensp-cds, ENSPs whose CDS lacks its 5' end and starts
in phase 1 or 2 are numbering_differs and not scored (Ensembl numbers the
partial codon as residue 1, UniProt does not; see run_uniprot_tracks.py).

Usage:
    python run_uniprot_api.py <queries.bed> <out.tsv> [--limit N] [--qps 8]
                              [--workers N] [--envelope]
"""

from __future__ import annotations

import argparse
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent / "matched"))
from run_uniprot import blocks, fetch  # noqa: E402
import gzip  # noqa: E402
import json  # noqa: E402
import urllib.error  # noqa: E402
import urllib.request  # noqa: E402

ACC_URL = "https://www.ebi.ac.uk/proteins/api/coordinates/{acc}"


def fetch_acc(acc: str, retries: int = 3):
    req = urllib.request.Request(ACC_URL.format(acc=acc), headers={
        "Accept": "application/json", "User-Agent": "fastCDS-bench"})
    for attempt in range(retries):
        try:
            with urllib.request.urlopen(req, timeout=60) as r:
                return [json.loads(r.read())]
        except urllib.error.HTTPError as e:
            if e.code in (400, 404) or attempt == retries - 1:
                return None
        except (urllib.error.URLError, TimeoutError):
            if attempt == retries - 1:
                return None
        time.sleep(2 ** attempt)
    return None


def load_idmap(path: Path) -> dict:
    out: dict = {}
    with gzip.open(path, "rt") as f:
        for line in f:
            acc, db, xid = line.rstrip("\n").split("\t")
            if db == "Ensembl_PRO":
                base = acc.split("-")[0]
                lst = out.setdefault(xid.split(".")[0], [])
                if base not in lst:
                    lst.append(base)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("bed", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("--limit", type=int, default=10000)
    ap.add_argument("--qps", type=float, default=8.0,
                    help="Aggregate requests per second across workers")
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--idmap", type=Path,
                    help="Look up by accession (HUMAN_9606_idmapping.dat.gz)")
    ap.add_argument("--ensp-cds", type=Path,
                    help="ENSP CDS table (see run_uniprot_tracks.py)")
    ap.add_argument("--envelope", action="store_true",
                    help="One row per query: (chrom, min start, max end)")
    a = ap.parse_args()

    rows = []
    for line in open(a.bed):
        p = line.rstrip("\n").split("\t")
        if len(p) >= 4 and not line.startswith("#"):
            rows.append((p[0], int(p[1]), int(p[2]), p[3]))
    rows = rows[:a.limit]
    idmap = load_idmap(a.idmap) if a.idmap else None
    bad_phase = set()
    if a.ensp_cds:
        for line in open(a.ensp_cds):
            q = line.rstrip("\n").split("\t")
            if q[6] == "1" and q[5] in ("1", "2"):
                bad_phase.add(q[0])
    cache: dict = {}
    cache_lock = threading.Lock()

    lock, next_slot, gap = threading.Lock(), [0.0], 1.0 / a.qps

    def pace():
        with lock:
            now = time.monotonic()
            wait = max(0.0, next_slot[0] - now)
            next_slot[0] = max(now, next_slot[0]) + gap
        if wait:
            time.sleep(wait)

    def one(row):
        pid, s, e, qid = row
        stable = pid.split(".")[0]
        if stable in bad_phase:
            return [(qid, "NA", "NA", "NA", "NA", "numbering_differs")]
        if idmap is None:
            pace()
            entries = fetch(pid)
        else:
            accs = idmap.get(stable, [])
            if not accs:
                return [(qid, "NA", "NA", "NA", "NA", "no_xref")]
            entries = []
            for acc in accs:
                with cache_lock:
                    hit = cache.get(acc)
                if hit is None:
                    pace()
                    hit = fetch_acc(acc) or []
                    with cache_lock:
                        cache[acc] = hit
                entries.extend(hit)
                if blocks(entries, pid, s, e):
                    break
        if not entries:
            return [(qid, "NA", "NA", "NA", "NA", "no_result")]
        bl = blocks(entries, pid, s, e)
        if not bl:
            return [(qid, "NA", "NA", "NA", "NA", "no_result")]
        if a.envelope:
            return [(qid, bl[0][0], str(min(b[1] for b in bl)),
                     str(max(b[2] for b in bl)), bl[0][3], "ok")]
        return [(qid, c, str(gs), str(ge), st, "ok") for c, gs, ge, st in bl]

    t0 = time.perf_counter()
    with open(a.out, "w") as f, ThreadPoolExecutor(a.workers) as ex:
        f.write("query_id\tchrom\tstart\tend\tstrand\tstatus\n")
        for i, out in enumerate(ex.map(one, rows), 1):
            for r in out:
                f.write("\t".join(r) + "\n")
            if i % 250 == 0:
                print(f"  {i:,}/{len(rows):,}", file=sys.stderr, flush=True)
    print(f"done {len(rows):,} in {time.perf_counter() - t0:.0f}s", file=sys.stderr)


if __name__ == "__main__":
    main()
