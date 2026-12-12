"""input_id is a label, not necessarily unique: the plots (static, the single
interactive viewer, the stack viewer and the CLI) draw one query at a time.

An input_id shared by several queries (isoforms / proteins on other
chromosomes, other ranges of one protein, identical repeated rows) gets one
key per query, `<input_id>__<protein>_<start>-<end>` (ranges from the
summary; `_q<k>` without it; `_<n>` for repeats); plot(input_id=<shared>)
asks for one of them; plot_all writes one page / file per query and
overwrites nothing. Rows whose order was lost are not grouped. A unique
input_id keeps its key and segments."""

from __future__ import annotations

import importlib
import shutil
import sys
from pathlib import Path

import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))
import fastCDS as fc  # noqa: E402

P = importlib.import_module("fastCDS.plot")
H = importlib.import_module("fastCDS._interactive_html")
S = importlib.import_module("fastCDS._interactive_stack_html")

QUERIES = [
    ("ENSP1", 1, 10, "U1"),                 # unique
    ("ENSP1", 1, 10, "SH"),                 # one label on three proteins, three contigs
    ("ENSP2", 1, 10, "SH"),
    ("ENSP4", 1, 2, "SH"),
    ("ENSP1", 1, 10, "REP"),                # one protein, two ranges
    ("ENSP1", 20, 30, "REP"),
    ("ENSP1", 5, 14, "DUP"),                # identical repeated rows
    ("ENSP1", 5, 14, "DUP"),
    ("ENSP2", 2, 8, "U2"),                  # unique
]
KEYS = {
    "U1": ["U1"], "U2": ["U2"],
    "SH": ["SH__ENSP1_1-10", "SH__ENSP2_1-10", "SH__ENSP4_1-2"],
    "REP": ["REP__ENSP1_1-10", "REP__ENSP1_20-30"],
    "DUP": ["DUP__ENSP1_5-14", "DUP__ENSP1_5-14_2"],
}
ALL_KEYS = [k for ks in KEYS.values() for k in ks]


@pytest.fixture(scope="module")
def run(binary, with_tags_index, tmp_path_factory):
    out = tmp_path_factory.mktemp("shared")
    r = fc.Mapper(index=str(with_tags_index), binary=str(binary)).map_batch(
        [dict(protein_id=p, aa_start=a, aa_end=b, domain_id=d) for p, a, b, d in QUERIES],
        keep_outputs=str(out))
    return r, out


def _blocks(isoform: pd.DataFrame):
    """The rows of each query, straight from the table (independent of the
    plot code): consecutive rows with one (input_id, protein_id), split where
    feature_order_genomic restarts."""
    out, prev = [], None
    for _, r in isoform.iterrows():
        key, o = (r["input_id"], r["protein_id"]), int(r["feature_order_genomic"])
        if prev is None or key != prev[0] or o <= prev[1]:
            out.append([])
        out[-1].append(r)
        prev = (key, o)
    return out


@pytest.mark.parametrize("how", ["file", "result", "frame"])
def test_one_key_per_query(run, how):
    r, out = run
    by_id = {"file": lambda: P.load_isoform_tsv(str(out / "isoform_structure.tsv")),
             "result": lambda: P._segments_from_source(r),
             "frame": lambda: P._segments_from_dataframe(r.isoform, r.summary)}[how]()
    assert list(by_id) == ["U1"] + KEYS["SH"] + KEYS["REP"] + KEYS["DUP"] + ["U2"]
    assert by_id.by_label == KEYS and not by_id.unsplit
    blocks = _blocks(r.isoform)
    assert len(blocks) == len(QUERIES)
    for key, b in zip(by_id, blocks):
        segs = by_id[key]
        assert len(segs) == len(b), key
        assert {s.transcript_id for s in segs} == {b[0]["transcript_id"]}
        assert len({s.chrom for s in segs}) == 1
        assert [(s.feature_genomic_start, s.feature_genomic_end, s.plot_group) for s in segs] == \
               [(x["feature_genomic_start"], x["feature_genomic_end"], x["plot_group"]) for x in b]
    # every query draws its own domain
    for key in ALL_KEYS:
        assert any(s.plot_group == "CDS_domain" for s in by_id[key]), key


def test_unique_ids_unchanged(run):
    r, out = run
    by_id = P.load_isoform_tsv(str(out / "isoform_structure.tsv"))
    iso = r.isoform
    for iid in ("U1", "U2"):
        rows = iso[iso["input_id"] == iid]
        assert [s.feature_id for s in by_id[iid]] == list(rows["feature_id"])
        assert by_id[iid][0].domain_id == iid                 # no added label
    assert "domain=U1  " in P._title_for(by_id["U1"])     # no [protein aa ...] added


def test_titles_name_the_query(run):
    r, _ = run
    by_id = P._segments_from_source(r)
    assert by_id["SH__ENSP2_1-10"][0].domain_id == "SH [ENSP2 aa 1-10]"
    assert by_id["REP__ENSP1_20-30"][0].domain_id == "REP [ENSP1 aa 20-30]"
    assert by_id["DUP__ENSP1_5-14_2"][0].domain_id == "DUP [ENSP1 aa 5-14 #2]"
    assert "domain=SH [ENSP4 aa 1-2]" in P._title_for(by_id["SH__ENSP4_1-2"])


def test_plot_asks_for_one_query(run, tmp_path):
    r, out = run
    for src in (r, str(out / "isoform_structure.tsv"), r.isoform):
        with pytest.raises(ValueError, match="names 3 queries"):
            fc.plot(src, input_id="SH", out=str(tmp_path / "x.pdf"))
    assert not (tmp_path / "x.pdf").exists()
    fc.plot(r, input_id="SH__ENSP2_1-10", out=str(tmp_path / "sh2.pdf"))
    fc.plot(r, input_id="U1", out=str(tmp_path / "u1.pdf"))
    assert (tmp_path / "sh2.pdf").exists() and (tmp_path / "u1.pdf").exists()
    with pytest.raises(KeyError):
        fc.plot(r, input_id="NOPE")


def test_plot_all_one_file_per_query(run, tmp_path):
    r, _ = run
    n = fc.plot_all(r, out=str(tmp_path / "q.png"))
    assert n == len(QUERIES)
    files = sorted(p.name for p in tmp_path.iterdir())
    assert files == sorted(f"q.{k}.png" for k in ALL_KEYS)
    assert fc.plot_all(r, out=str(tmp_path / "all.pdf")) == len(QUERIES)


def test_interactive_viewers(run, tmp_path):
    r, _ = run
    with pytest.raises(ValueError, match="names 2 queries"):
        fc.render_interactive_html(r, str(tmp_path / "x.html"), input_id="REP")
    fc.render_interactive_html(r, str(tmp_path / "rep.html"), input_id="REP__ENSP1_20-30")
    assert "REP [ENSP1 aa 20-30]" in (tmp_path / "rep.html").read_text()
    fc.plot(r, input_id="DUP__ENSP1_5-14_2", out=str(tmp_path / "dup.html"))
    # the stack: one track per query
    payloads = S._payloads(S._coerce_segments_by_id(r))
    assert [p["inputId"] for p in payloads] == list(P._segments_from_source(r))
    fc.render_interactive_html_stack(r, str(tmp_path / "stack.html"))


def test_cli(run, tmp_path):
    _, out = run
    iso = str(out / "isoform_structure.tsv")
    assert P.main(["--isoform", iso, "--input-id", "SH", "--out", str(tmp_path / "x.pdf")]) == 2
    assert P.main(["--isoform", iso, "--input-id", "SH__ENSP4_1-2", "--out", str(tmp_path / "sh4.pdf")]) == 0
    assert P.main(["--isoform", iso, "--all", "--out", str(tmp_path / "c.svg")]) == 0
    assert sorted(p.name for p in tmp_path.glob("c.*.svg")) == sorted(f"c.{k}.svg" for k in ALL_KEYS)


def test_without_summary_queries_are_numbered(run, tmp_path):
    _, out = run
    shutil.copy(out / "isoform_structure.tsv", tmp_path / "isoform_structure.tsv")
    by_id = P.load_isoform_tsv(str(tmp_path / "isoform_structure.tsv"))
    assert by_id.by_label["SH"] == ["SH__ENSP1_q1", "SH__ENSP2_q2", "SH__ENSP4_q3"]
    assert by_id.by_label["REP"] == ["REP__ENSP1_q1", "REP__ENSP1_q2"]
    assert by_id.by_label["DUP"] == ["DUP__ENSP1_q1", "DUP__ENSP1_q2"]
    assert by_id["REP__ENSP1_q2"][0].domain_id == "REP [ENSP1 query 2 of 2]"
    # a plain frame has no summary either
    raw = pd.read_csv(out / "isoform_structure.tsv", sep="\t")
    assert P._segments_from_dataframe(raw).by_label["DUP"] == ["DUP__ENSP1_q1", "DUP__ENSP1_q2"]


def test_lost_order_is_not_grouped(run, tmp_path):
    r, _ = run
    shuffled = r.isoform.sort_values(["feature_genomic_start", "input_id"], kind="stable")
    by_id = P._segments_from_dataframe(shuffled, r.summary)
    assert set(by_id.unsplit) == {"REP", "DUP"}
    assert "not in map's order" in by_id.unsplit["REP"]
    # isoforms of a shared label stay apart (protein / transcript), matched to
    # the summary per protein; unique ids as before
    assert sorted(by_id.by_label["SH"]) == sorted(KEYS["SH"])
    for k in KEYS["SH"]:
        assert len({s.transcript_id for s in by_id[k]}) == 1
    assert len(by_id["U1"]) == len(r.isoform[r.isoform["input_id"] == "U1"])
    with pytest.raises(ValueError, match="not in map's order"):
        fc.plot(shuffled, input_id="REP", out=str(tmp_path / "x.pdf"))
    fc.plot(shuffled, input_id="U1", out=str(tmp_path / "u1.pdf"))
    with pytest.raises(ValueError, match="not in map's order"):
        fc.plot_all(shuffled, out=str(tmp_path / "all.pdf"))
    with pytest.raises(ValueError):
        fc.render_interactive_html_stack(shuffled, str(tmp_path / "s.html"))
    assert not (tmp_path / "all.pdf").exists() and not (tmp_path / "s.html").exists()


def test_summary_out_of_step_falls_back_to_numbers(run, capsys):
    r, _ = run
    other = r.summary.copy()
    other.loc[other["input_id"] == "SH", "protein_id"] = ["ENSP2", "ENSP2", "ENSP4"]
    by_id = P._segments_from_dataframe(r.isoform, other)
    assert by_id.by_label["SH"] == ["SH__ENSP1_q1", "SH__ENSP2_q2", "SH__ENSP4_q3"]
    assert "does not match" in capsys.readouterr().err
