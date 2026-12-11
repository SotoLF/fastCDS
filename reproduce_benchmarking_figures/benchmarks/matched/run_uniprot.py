"""UniProt Proteins API route: one /coordinates call per query.

The Proteins API has no endpoint that maps an aa range of an Ensembl protein
straight to genomic blocks. The route a script would use with ENSP input is
/coordinates?ensembl=<ENSP>, which returns the UniProt entry with an exon table
(protein begin/end and genome begin/end per exon) for each Ensembl translation
of that entry. We keep the translation whose id is the query ENSP and cut the
same aa 1..50 window as run_rest.py out of its exon table locally. That local
step takes microseconds; the time is the HTTP round-trip.

/coordinates/location/<accession>:<start>-<end> also exists, but it needs a
UniProt accession (an ENSP to UniProt mapping first) and returns every isoform
of the entry with the range envelope only, no exon blocks. It is not used.

Serial and network-bound, like run_rest.py, so the ladder stops at N = 1,000.

Ids from older Ensembl releases (v86 here) are matched by stable id without
the version; UniProt follows the current release, so some v86 ENSPs are no
longer cross-referenced and count as not mapped. The final line reports how
many mapped, as run_rest.py does.

Usage: python run_uniprot.py <N> <ids.txt> [--out blocks.tsv]
"""

from __future__ import annotations

import argparse
import json
import sys
import urllib.error
import urllib.request
from pathlib import Path

URL = "https://www.ebi.ac.uk/proteins/api/coordinates?size=1&ensembl={pid}"
AA_START, AA_END = 1, 50


def fetch(pid: str, retries: int = 3) -> list | None:
    req = urllib.request.Request(
        URL.format(pid=pid),
        headers={"Accept": "application/json", "User-Agent": "fastCDS-bench"})
    for attempt in range(retries):
        try:
            with urllib.request.urlopen(req, timeout=60) as r:
                return json.loads(r.read())
        except urllib.error.HTTPError as e:
            if e.code in (400, 404):
                return None
            if attempt == retries - 1:
                return None
        except (urllib.error.URLError, TimeoutError):
            if attempt == retries - 1:
                return None
    return None


def blocks(entries: list, pid: str, aa_start: int = AA_START,
           aa_end: int = AA_END) -> list[tuple[str, int, int, str]]:
    """Genomic blocks of residues aa_start..aa_end of translation `pid`: the
    coding bases of its exons, in transcript order, cut at nt (start-1)*3 to
    end*3, so codons split across exons land on both exons."""
    stable = pid.split(".")[0]
    for e in entries or []:
        for g in e.get("gnCoordinate", []):
            if (g.get("ensemblTranslationId") or "").split(".")[0] != stable:
                continue
            loc = g["genomicLocation"]
            rev = loc.get("reverseStrand", False)
            pos = []                      # coding genome positions, 5' to 3'
            for ex in loc.get("exon", []):
                gl = ex.get("genomeLocation", {})
                if "proteinLocation" not in ex or "begin" not in gl or "end" not in gl:
                    continue              # UTR-only exon or single-position record
                gb, ge = gl["begin"]["position"], gl["end"]["position"]
                pos.extend(range(gb, ge - 1, -1) if rev else range(gb, ge + 1))
            window = sorted(pos[(aa_start - 1) * 3:aa_end * 3])
            if len(window) < (aa_end - aa_start + 1) * 3:
                return []                 # range runs past the mapped CDS
            out, start = [], None
            for i, p in enumerate(window):
                if start is None:
                    start = p
                if i + 1 == len(window) or window[i + 1] != p + 1:
                    out.append((loc["chromosome"], start, p, "-" if rev else "+"))
                    start = None
            return out
    return []


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("n", type=int)
    ap.add_argument("ids", type=Path)
    ap.add_argument("--out", type=Path, help="Optional TSV of the blocks found.")
    a = ap.parse_args()
    if not a.ids.exists():
        raise SystemExit(f"run_uniprot.py: ids file not found: {a.ids}")
    ids = [l.strip() for l in open(a.ids) if l.strip()][:a.n]
    ok = 0
    sink = open(a.out, "w") if a.out else None
    for pid in ids:
        bl = blocks(fetch(pid), pid)
        if bl:
            ok += 1
            if sink:
                for c, s, e, st in bl:
                    sink.write(f"{pid}\t{c}\t{s}\t{e}\t{st}\n")
    if sink:
        sink.close()
    print(f"uniprot mapped {ok} / {len(ids)}")


if __name__ == "__main__":
    main()
