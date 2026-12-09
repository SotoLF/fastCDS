"""v14: map_displacement / map_offset_pattern are no longer computed nor
written (validation_summary.tsv, validation_summary_placements.tsv); the protein-level
statuses are ok / substitution / indel."""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))

import fastCDS.validate as fv  # noqa: E402
import test_validate as tv  # noqa: E402
from conftest import read_tsv  # noqa: E402

GONE = {"map_displacement", "map_offset_pattern"}


def test_columns_and_helpers_removed():
    assert not GONE & set(fv.ADJUSTED_HEADER)
    assert fv.ADJUSTED_HEADER[fv.ADJUSTED_HEADER.index("corrected_vs_protein") + 1] == "substituted_nt"
    assert not hasattr(fv, "map_displacement") and not hasattr(fv, "offset_model")
    assert not {"offsets", "gpos"} & set(fv.TxAlignment.__dataclass_fields__)


def test_tables_without_the_columns(binary, tmp_path):
    """Run and placements tables: no such column; the correction of an mRNA
    indel (adjusted) is unchanged."""
    out, fa, rna, pep, _ = tv.placements_case(binary, tmp_path)
    fv.main(["--results", str(out), "--genome", str(fa), "--transcripts", str(rna),
             "--proteins", str(pep)])
    for t in ("validation_summary.tsv", "validation_summary_placements.tsv"):
        header = (out / t).read_text().splitlines()[0].split("\t")
        assert header == fv.SUMMARY_HEADER and not GONE & set(header)
    run = read_tsv(out / "validation_summary.tsv")
    assert [(r["input_id"], r["coordinate_status"], r["corrected_blocks"]) for r in run] == [
        ("D", "unchanged", "27-38")]


def test_protein_statuses():
    statuses = {fv.compare("MAAAAAAAAAA", "MAAAAAAAAAA").status,
                fv.compare("MAAAAWAAAAA", "MAAAAAAAAAA").status,
                fv.compare("MAAAAAAAAA", "MAAAAAAAAAA").status,
                fv.compare("MWWWWWWWWWW", "MAAAAAAAAAA").status}
    assert statuses == {"ok", "substitution", "indel"}     # 10 differences: substitution
    assert fv.UNCONFIRMED == ("indel", fv.NOT_COMPARED)
