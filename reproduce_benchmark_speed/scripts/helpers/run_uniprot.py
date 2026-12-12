#!/usr/bin/env python3
"""Serial UniProt Proteins API /coordinates runner for matched speed/RAM benchmark."""

from __future__ import annotations

import argparse
import json
import time
import urllib.error
import urllib.request
from pathlib import Path

URL = "https://www.ebi.ac.uk/proteins/api/coordinates?size=1&ensembl={pid}"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("n", type=int)
    ap.add_argument("ids", type=Path)
    args = ap.parse_args()

    ids = [l.strip() for l in open(args.ids) if l.strip()][: args.n]
    ok = 0
    for pid in ids:
        req = urllib.request.Request(
            URL.format(pid=pid),
            headers={"Accept": "application/json", "User-Agent": "fastCDS-speed-bench"},
        )
        for attempt in range(3):
            try:
                with urllib.request.urlopen(req, timeout=45) as r:
                    data = json.loads(r.read())
                if isinstance(data, list) and data:
                    ok += 1
                break
            except urllib.error.HTTPError as e:
                if e.code in (400, 404):
                    break
                time.sleep(1.0)
            except Exception:
                time.sleep(1.0)
    print(f"uniprot mapped {ok} / {len(ids)}")
    if ids and ok == 0:
        raise SystemExit("uniprot mapped 0 queries (API outage / HTTP 500)")


if __name__ == "__main__":
    main()
