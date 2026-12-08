"""Python API: MappingResult / read_results_dir / map_batch / plot input.

- by_input_id keeps exactly the BED rows `map` wrote for that query (no
  regular expression, no substring: `X|1-10` vs `X|11-20`, `AD1` vs `AD10`,
  a query without domain_id vs one with);
- write() + read_results_dir() round-trips every table with its types,
  booleans and NA included, for current and fastCDS 2.4.0 outputs;
- every numeric / boolean summary column is typed (also the 2.4.0 names);
- map_batch removes the temporary output directory it created, after a
  successful and after a failed run, and keeps the ones it hands back;
- the plot DataFrame path reads the MANE / canonical flags from a plain
  pd.read_csv frame (Python booleans) as from read_results_dir."""

from __future__ import annotations

import importlib
import os
import sys
import tempfile
from pathlib import Path

import pandas as pd
import pytest
from pandas.testing import assert_frame_equal

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))
import fastCDS as fc  # noqa: E402
from fastCDS import _result  # noqa: E402

plot_mod = importlib.import_module("fastCDS.plot")

QUERIES = [
    {"protein_id": "ENSP1", "aa_start": 1, "aa_end": 10, "domain_id": "D|1-10"},
    {"protein_id": "ENSP1", "aa_start": 11, "aa_end": 20, "domain_id": "D|11-20"},
    {"protein_id": "ENSP1", "aa_start": 21, "aa_end": 30, "domain_id": "AD1"},
    {"protein_id": "ENSP1", "aa_start": 31, "aa_end": 40, "domain_id": "AD10"},
    {"protein_id": "ENSP1", "aa_start": 21, "aa_end": 30},           # no domain_id
    {"protein_id": "ENSP2", "aa_start": 1, "aa_end": 20, "domain_id": "MINUS"},
    {"protein_id": "ENST1"},                                         # structure only
    {"protein_id": "NOT_THERE", "aa_start": 1, "aa_end": 5, "domain_id": "MISSING"},
    # one domain_id on two isoforms / proteins
    {"protein_id": "ENSP1", "aa_start": 5, "aa_end": 14, "domain_id": "KD"},
    {"protein_id": "ENSP2", "aa_start": 5, "aa_end": 14, "domain_id": "KD"},
]
BEDS = ("cds_bed", "introns_bed", "span_bed", "bed12", "isoform_bed")
TABLES = ("summary", "isoform", "cds_segments", "introns", "unmapped", "span") + BEDS

# fastCDS 2.4.0 domain_mapping_summary.tsv (real rows: complete, partial,
# structure only), to check that old outputs keep their types
OLD_SUMMARY = (
    "input_id\tprotein_id\ttranscript_id\tgene_id\tgene_name\tdomain_id\tchrom\tstrand\taa_start\taa_end\t"
    "domain_length_aa\tdomain_length_nt\tprotein_length_aa\tdomain_genomic_start\tdomain_genomic_end\t"
    "n_coding_segments\tfully_mapped\tno_domain_mode\tinput_id_type\tis_mane_select\tis_ensembl_canonical\t"
    "cds_length_mismatch\tcds_nt_remainder\tcds_start_phase\tcds_incomplete\tn_short_introns\t"
    "n_coding_exons_touched\tn_introns_spanned\tis_single_exon_domain\tfraction_domain_in_largest_exon\t"
    "intron_burden_nt\tstatus\n"
    "NM_000149.4|1-10\tNP_000140\tNM_000149\tFUT3\tFUT3\tNM_000149.4|1-10\tNC_000019.10\t-\t1\t10\t10\t30\t361\t"
    "5844810\t5844839\t1\ttrue\tfalse\tENSP\tfalse\tfalse\tfalse\t0\t0\tno\t0\t1\t0\ttrue\t1.0000\t0\tok\n"
    "NM_001137667.2|1961-1970\tNP_001131139\tNM_001137667\tCASP8AP2\tCASP8AP2\tNM_001137667.2|1961-1970\t"
    "NC_000006.12\t+\t1961\t1970\t10\t30\t1966\t89871377\t89873806\t2\tfalse\tfalse\tENSP\tfalse\tfalse\tfalse\t"
    "0\t0\tno\t0\t2\t1\tfalse\t0.4000\t2412\tpartial\n"
    "NM_001438709\tNP_001425638\tNM_001438709\tWDR90\tWDR90\tNA\tNC_000016.10\t+\tNA\tNA\tNA\tNA\t1756\tNA\tNA\t"
    "NA\ttrue\ttrue\tENST\tfalse\tfalse\tfalse\t0\t0\tno\t0\tNA\tNA\tNA\tNA\tNA\tstructure_only\n"
)
# isoform_structure.tsv written by fastCDS 2.4.0 (the former tutorial example), kept as
# a fixed old-format sample: the tutorial example now follows the current schema.
OLD_ISOFORM = Path(__file__).resolve().parent / "data" / "tp53_isoforms_2.4.0.tsv"


@pytest.fixture(scope="module")
def result(binary, with_tags_index, tmp_path_factory):
    out = tmp_path_factory.mktemp("res")
    return fc.Mapper(index=str(with_tags_index), binary=str(binary)).map_batch(
        QUERIES, keep_outputs=str(out))


def test_by_input_id_keeps_exactly_its_bed_rows(result):
    ids = list(dict.fromkeys(result.summary["input_id"]))
    assert "ENSP1:21-30" in ids and "AD1" in ids and "D|1-10" in ids
    for b in BEDS:
        df = getattr(result, b)
        if df.empty:
            continue
        got = {iid: set(getattr(result.by_input_id(iid), b)["name"]) for iid in ids}
        # every row goes to exactly one query, and to its own
        assert sum(len(getattr(result.by_input_id(iid), b)) for iid in ids) == len(df), b
        assert got["MISSING"] == set(), b
        # the structure-only query has a row in isoform_structure.bed only
        assert got["ENST1"] == ({"ENSP1_no_domain"} if b == "isoform_bed" else set()), b
        assert got["KD"] == {"ENSP1_KD_5-14", "ENSP2_KD_5-14"} & set(df["name"]), b
        own = {"D|1-10": "ENSP1_D|1-10_1-10", "D|11-20": "ENSP1_D|11-20_11-20", "AD1": "ENSP1_AD1_21-30",
               "AD10": "ENSP1_AD10_31-40", "ENSP1:21-30": "ENSP1_21-30", "MINUS": "ENSP2_MINUS_1-20"}
        for iid, name in own.items():
            assert got[iid] <= {name}, (b, iid, got[iid])     # a BED may have no row for a query
            assert got[iid] == ({name} & set(df["name"])), (b, iid)
    # the TSV tables were already exact
    assert len(result.by_input_id("AD1").summary) == 1
    assert list(result.by_input_id("AD1").span["span_genomic_start"]) == \
        list(result.by_input_id("AD1").summary["mapped_genomic_start"])
    kd = result.by_input_id("KD")
    assert len(kd.summary) == 2 and len(kd.bed12) == 2 and set(kd.bed12["name"]) == {"ENSP1_KD_5-14", "ENSP2_KD_5-14"}


def test_types_of_summary_columns(result):
    s = result.summary
    assert str(s["fraction_domain_in_largest_cds_segment"].dtype) == "float64"
    assert str(s["is_single_cds_segment"].dtype) == "boolean"
    assert str(s["cds_length_mismatch"].dtype) == "boolean"
    assert str(s["mapped_genomic_start"].dtype) == "Int64"
    row = s.set_index("input_id")
    assert pd.isna(row.loc["ENST1", "is_single_cds_segment"])          # structure only
    assert pd.isna(row.loc["MISSING", "cds_length_mismatch"])           # not in the index
    assert bool(row.loc["AD1", "is_single_cds_segment"]) in (True, False)


def _assert_same(a, b):
    for t in TABLES:
        x, y = getattr(a, t), getattr(b, t)
        if x.empty and y.empty:
            continue
        assert_frame_equal(x.reset_index(drop=True), y.reset_index(drop=True), check_dtype=True, obj=t)


def test_write_and_read_back(result, tmp_path):
    result.write(str(tmp_path / "w"))
    back = fc.read_results_dir(str(tmp_path / "w"))
    _assert_same(result, back)
    # booleans are written as the binary writes them
    txt = (tmp_path / "w" / "domain_mapping_summary.tsv").read_text()
    assert "\tTrue" not in txt and "\tFalse" not in txt
    assert "\ttrue" in txt and "\tfalse" in txt and "\tNA" in txt


def test_old_outputs_keep_their_types_and_round_trip(tmp_path):
    old = tmp_path / "old"
    old.mkdir()
    (old / "domain_mapping_summary.tsv").write_text(OLD_SUMMARY)
    (old / "isoform_structure.tsv").write_text(OLD_ISOFORM.read_text())
    r = fc.read_results_dir(str(old))
    s = r.summary
    assert str(s["fraction_domain_in_largest_exon"].dtype) == "float64"
    assert str(s["is_single_exon_domain"].dtype) == "boolean"
    assert str(s["fully_mapped"].dtype) == "boolean"
    assert str(s["domain_genomic_start"].dtype) == "Int64"
    assert list(s["fraction_domain_in_largest_exon"].iloc[:2]) == [1.0, 0.4]
    assert pd.isna(s["is_single_exon_domain"].iloc[2])
    i = r.isoform
    assert str(i["cds_length_mismatch"].dtype) == "boolean"
    assert str(i["domain_overlap_genomic_start"].dtype) == "Int64"
    assert str(i["domain_overlap_fraction_of_feature"].dtype) == "float64"
    r.write(str(tmp_path / "w"))
    _assert_same(r, fc.read_results_dir(str(tmp_path / "w")))


@pytest.fixture
def own_tmp(tmp_path, monkeypatch):
    d = tmp_path / "tmp"
    d.mkdir()
    monkeypatch.setattr(tempfile, "tempdir", str(d))
    return d


def _left(d):
    return sorted(p.name for p in d.iterdir())


def test_temporary_output_removed_after_success(binary, with_tags_index, own_tmp):
    r = fc.Mapper(index=str(with_tags_index), binary=str(binary)).map_batch(QUERIES[:2])
    assert r.out_dir is None and len(r.summary) == 2
    assert _left(own_tmp) == []


def test_temporary_output_removed_after_failure(binary, own_tmp, tmp_path):
    bad = tmp_path / "bad.idx"
    bad.write_bytes(b"not an index")
    m = fc.Mapper(index=str(bad), binary=str(binary))
    for keep in (False, True):
        with pytest.raises(RuntimeError):
            m.map_batch(QUERIES[:2], keep_outputs=keep)
        assert _left(own_tmp) == [], keep
    # a directory the caller named is the caller's: kept
    mine = tmp_path / "mine"
    with pytest.raises(RuntimeError):
        m.map_batch(QUERIES[:2], keep_outputs=str(mine))
    assert mine.is_dir()
    assert _left(own_tmp) == []


def test_kept_outputs_stay(binary, with_tags_index, own_tmp):
    r = fc.Mapper(index=str(with_tags_index), binary=str(binary)).map_batch(QUERIES[:2], keep_outputs=True)
    assert r.out_dir and os.path.isdir(r.out_dir)
    assert (Path(r.out_dir) / "domain_mapping_summary.tsv").exists()
    assert _left(own_tmp) == [Path(r.out_dir).name]


def test_plot_flags_from_plain_read_csv(result):
    path = Path(result.out_dir) / "isoform_structure.tsv"
    raw = pd.read_csv(path, sep="\t")
    assert raw["is_mane_select"].dtype == bool               # what a user gets
    typed = result.isoform
    for df in (raw, typed):
        segs = plot_mod._segments_from_dataframe(df[df["input_id"] == "D|1-10"])["D|1-10"]
        assert (segs[0].is_mane_select, segs[0].is_ensembl_canonical) == ("true", "true")
        segs = plot_mod._segments_from_dataframe(df[df["input_id"] == "MINUS"])["MINUS"]
        assert (segs[0].is_mane_select, segs[0].is_ensembl_canonical) == ("false", "false")
    # the file path gives the same
    segs = plot_mod.load_isoform_tsv(str(path))["D|1-10"]
    assert (segs[0].is_mane_select, segs[0].is_ensembl_canonical) == ("true", "true")
    assert plot_mod._flag_text(pd.NA) == "NA" and plot_mod._flag_text(float("nan")) == "NA"
