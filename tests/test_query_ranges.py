"""Query ranges: `map` refuses an invalid aa range as invalid_aa_range (listed
in unmapped_domains.tsv, aa_start / aa_end NA) and goes on with the batch;
the Python client raises ValueError for the same inputs. Structure only stays
`id`, `id 0 0` (and, from Python, no coordinates). Tab-separated rows keep
spaces inside the domain_id. Valid rows give the same output as before."""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from conftest import read_tsv

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))
import fastCDS as fc  # noqa: E402
from fastCDS._client import _query_to_bed_row  # noqa: E402

MAX = 0xFFFFFFFF // 3        # 1431655765

INVALID = [                  # (BED row, input_id written)
    ("ENSP1\t5\t3\tREV", "REV"),
    ("ENSP1\t-3\t10", "ENSP1:-3-10"),
    ("ENSP1\t0\t10", "ENSP1:0-10"),
    ("ENSP1\t10\t0\tZERO_END", "ZERO_END"),
    ("ENSP1\tabc\t10", "ENSP1:abc-10"),
    ("ENSP1\t1.5\t10", "ENSP1:1.5-10"),
    ("ENSP1\t+5\t10", "ENSP1:+5-10"),
    ("ENSP1\t5", "ENSP1:5"),
    ("ENSP1\t99999999999\t99999999999", "ENSP1:99999999999-99999999999"),
    ("ENSP1\t4294967296\t4294967296", "ENSP1:4294967296-4294967296"),
    (f"ENSP1\t{MAX + 1}\t{MAX + 1}", f"ENSP1:{MAX + 1}-{MAX + 1}"),
    ("NOT_THERE\t3\t1", "NOT_THERE:3-1"),          # refused before the id lookup
]
VALID = [
    ("ENSP1\t1\t10\tD1", "D1", "complete"),
    ("ENSP1\t1\t10", "ENSP1:1-10", "complete"),
    ("ENSP1\t5\t5\tONE", "ONE", "complete"),
    ("ENSP2 1 20 SPACED extra metadata", "SPACED", "complete"),   # no tab: whitespace split
    ("ENSP1\t11\t20\tzinc finger 1\tsource", "zinc finger 1", "complete"),
    ("ENSP1\t0\t0\tSTRUCT", "STRUCT", "structure_only"),
    ("ENST1", "ENST1", "structure_only"),
    (f"ENSP1\t{MAX}\t{MAX}\tBIG", "BIG", "unmapped"),          # valid, beyond the protein
]


def run(binary, index, rows, out):
    out.mkdir(parents=True, exist_ok=True)
    (out / "q.bed").write_text("\n".join(rows) + "\n")
    p = subprocess.run([str(binary), "map", "--index", str(index), "--bed", str(out / "q.bed"),
                        "--out-dir", str(out), "--output", "all"], capture_output=True, text=True)
    assert p.returncode == 0, p.stderr
    return {r["input_id"]: r for r in read_tsv(out / "domain_mapping_summary.tsv")}


def test_invalid_ranges_refused_and_batch_goes_on(binary, with_tags_index, tmp_path):
    rows = [r for r, *_ in INVALID] + [r for r, *_ in VALID]
    s = run(binary, with_tags_index, rows, tmp_path / "all")
    assert len(s) == len(rows)
    for _, iid in INVALID:
        r = s[iid]
        assert (r["map_completeness"], r["map_incomplete_reason"]) == ("unmapped", "invalid_aa_range"), iid
        assert (r["aa_start"], r["aa_end"], r["requested_length_nt"], r["input_id_type"]) == ("NA",) * 4, iid
        assert r["transcript_id"] == "NA" and r["gtf_protein_length_aa"] == "NA", iid
    for _, iid, comp in VALID:
        assert s[iid]["map_completeness"] == comp, iid
    assert s["BIG"]["map_incomplete_reason"] == "domain_beyond_protein_length"
    assert (s["BIG"]["aa_start"], s["BIG"]["requested_length_nt"]) == (str(MAX), "3")
    un = {r["input_id"]: r for r in read_tsv(tmp_path / "all" / "unmapped_domains.tsv")}
    for _, iid in INVALID:
        assert (un[iid]["reason"], un[iid]["aa_start"], un[iid]["aa_end"]) == ("invalid_aa_range", "NA", "NA")
    assert un["REV"]["domain_id"] == "REV" and un["NOT_THERE:3-1"]["protein_id"] == "NOT_THERE"
    meta = json.loads((tmp_path / "all" / "run_metadata.json").read_text())["query_counts"]
    assert meta == {"total": len(rows), "mapped": 7, "unmapped": len(INVALID) + 1, "no_domain_mode": 2}
    names = {l.split("\t")[3] for l in (tmp_path / "all" / "domain_blocks.bed").read_text().splitlines()}
    assert names == {"ENSP1_D1_1-10", "ENSP1_1-10", "ENSP1_ONE_5-5", "ENSP2_SPACED_1-20",
                     "ENSP1_zinc finger 1_11-20"}


def test_valid_rows_unchanged_by_invalid_neighbours(binary, with_tags_index, tmp_path):
    """The valid rows give the same tables alone as mixed with invalid ones."""
    both = tmp_path / "both"
    run(binary, with_tags_index, [r for r, *_ in INVALID] + [r for r, *_ in VALID], both)
    alone = tmp_path / "alone"
    run(binary, with_tags_index, [r for r, *_ in VALID], alone)
    for f in ("isoform_structure.tsv", "domain_cds_segments.tsv", "domain_introns.tsv",
              "domain_blocks.bed", "domain_cds_segments.bed", "domain_introns.bed",
              "domain_span_with_introns.bed"):
        assert (both / f).read_text() == (alone / f).read_text(), f
    valid_ids = {iid for _, iid, _ in VALID}
    a = [r for r in read_tsv(both / "domain_mapping_summary.tsv") if r["input_id"] in valid_ids]
    assert a == read_tsv(alone / "domain_mapping_summary.tsv")


BAD = [
    dict(aa_start=5, aa_end=3),
    dict(aa_start=-3, aa_end=10),
    dict(aa_start=0, aa_end=10),
    dict(aa_start=10, aa_end=0),
    dict(aa_start="abc", aa_end=10),
    dict(aa_start="-3", aa_end=10),
    dict(aa_start=1.5, aa_end=10),
    dict(aa_start=float("inf"), aa_end=10),
    dict(aa_start=True, aa_end=10),
    dict(aa_start=5),
    dict(aa_end=5),
    dict(aa_start=MAX + 1, aa_end=MAX + 1),
    dict(aa_start=10**20, aa_end=10**20),
    dict(aa_start=1, aa_end=10, domain_id="a\tb"),
    dict(aa_start=1, aa_end=10, domain_id="a\nb"),
    dict(protein_id="ENSP 1", aa_start=1, aa_end=10),
]
GOOD = [
    (dict(), "ENSP1\t0\t0"),
    (dict(aa_start=0, aa_end=0), "ENSP1\t0\t0"),
    (dict(aa_start=None, aa_end=0), "ENSP1\t0\t0"),
    (dict(aa_start=float("nan"), aa_end=float("nan")), "ENSP1\t0\t0"),
    (dict(aa_start=pd.NA, aa_end=pd.NA), "ENSP1\t0\t0"),
    (dict(aa_start=1, aa_end=10), "ENSP1\t1\t10"),
    (dict(aa_start=1.0, aa_end=np.int64(10)), "ENSP1\t1\t10"),
    (dict(aa_start="3", aa_end="7"), "ENSP1\t3\t7"),
    (dict(aa_start=MAX, aa_end=MAX), f"ENSP1\t{MAX}\t{MAX}"),
    (dict(aa_start=1, aa_end=10, domain_id="zinc finger 1"), "ENSP1\t1\t10\tzinc finger 1"),
    (dict(aa_start=1, aa_end=10, domain_id="  "), "ENSP1\t1\t10"),
]


@pytest.mark.parametrize("q", BAD)
def test_python_rejects_invalid_queries(q):
    with pytest.raises(ValueError):
        _query_to_bed_row({"protein_id": "ENSP1", **q})


@pytest.mark.parametrize("q,line", GOOD)
def test_python_accepts_valid_queries(q, line):
    assert _query_to_bed_row({"protein_id": "ENSP1", **q}) == line


def test_python_batch(binary, with_tags_index, tmp_path, monkeypatch):
    import tempfile
    monkeypatch.setattr(tempfile, "tempdir", str(tmp_path))
    m = fc.Mapper(index=str(with_tags_index), binary=str(binary))
    with pytest.raises(ValueError):
        m.map_batch([{"protein_id": "ENSP1", "aa_start": 1, "aa_end": 10},
                     {"protein_id": "ENSP1", "aa_start": 5, "aa_end": 3}])
    assert list(tmp_path.iterdir()) == []          # nothing written, nothing left
    r = m.map_batch([{"protein_id": "ENSP1", "aa_start": 11, "aa_end": 20, "domain_id": "zinc finger 1"},
                     {"protein_id": "ENSP1"}])
    assert list(r.summary["input_id"]) == ["zinc finger 1", "ENSP1"]
    assert list(r.summary["map_completeness"]) == ["complete", "structure_only"]
    assert set(r.by_input_id("zinc finger 1").bed12["name"]) == {"ENSP1_zinc finger 1_11-20"}
