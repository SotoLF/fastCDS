#!/usr/bin/env python3
"""Serial Ensembl REST /map/translation runner for matched speed/RAM benchmark."""

from __future__ import annotations

import argparse
import json
import time
import urllib.error
import urllib.request
from pathlib import Path

URL = "https://rest.ensembl.org/map/translation/{pid}/1..50?content-type=application/json"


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
                with urllib.request.urlopen(req, timeout=30) as r:
                    data = json.loads(r.read())
                if data.get("mappings"):
                    ok += 1
                break
            except urllib.error.HTTPError as e:
                if e.code == 429:
                    time.sleep(float(e.headers.get("Retry-After", 1.0)))
                    continue
                break
            except Exception:
                time.sleep(0.5)
    print(f"rest mapped {ok} / {len(ids)}")


if __name__ == "__main__":
    main()
