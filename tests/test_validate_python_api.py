"""Tests for the Python `fastCDS.validate` / `Mapper.validate` API."""
from __future__ import annotations

import os
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "python"))

import fastCDS as fc  # noqa: E402


def _make_mini_fixture(tmp_path: Path):
    # Minimal 1-exon gene on chr1 (+): CDS 11..40 = 30 nt = 10 aa (ATG + 8xGCT + TAA)
    # seq[0..9] = 10 A's, seq[10..39] = ATG + GCT*8 + TAA, seq[40..49] = 10 A's
    cds = "ATG" + "GCT" * 8 + "TAA"
    genome_seq = "A" * 10 + cds + "A" * 10
    genome = tmp_path / "genome.fa"
    genome.write_text(f">chr1\n{genome_seq}\n")

    gtf = tmp_path / "ann.gtf"
    attrs = 'gene_id "G1"; transcript_id "T1"; protein_id "P1"; exon_number "1";'
    gtf.write_text(
        f"chr1\tsrc\ttranscript\t11\t40\t.\t+\t.\t{attrs}\n"
        f"chr1\tsrc\texon\t11\t40\t.\t+\t.\t{attrs}\n"
        f"chr1\tsrc\tCDS\t11\t37\t.\t+\t0\t{attrs}\n"
        f"chr1\tsrc\tstop_codon\t38\t40\t.\t+\t0\t{attrs}\n"
    )
    prot = tmp_path / "prot.fa"
    prot.write_text(">P1\nMAAAAAAAA\n")

    mrna = tmp_path / "mrna.fa"
    mrna.write_text(f">T1\n{cds}\n")

    idx = tmp_path / "ann.idx"
    fc.build_index(gtf, out=idx)
    return idx, genome, prot, mrna


def test_mapper_validate_proteins_and_transcripts(tmp_path: Path):
    idx, genome, prot, mrna = _make_mini_fixture(tmp_path)
    mapper = fc.Mapper(idx)
    res = mapper.map("P1", aa_start=2, aa_end=6, domain_id="D1", output="coding")

    # 1. Protein validation directly on an in-memory MappingResult (out_dir=None)
    val_p = mapper.validate(res, genome=genome, proteins=prot, no_placements=True)
    assert isinstance(val_p, fc.ValidationResult)
    assert val_p.out_dir is None
    assert val_p.n_transcripts == 1
    assert val_p.n_ok_proteins == 1
    assert val_p.n_flagged_proteins == 0
    assert val_p.n_queries == 1
    assert val_p.summary.iloc[0]["map_vs_protein"] == "ok"

    # 2. Full protein + transcript validation with keep_outputs directory
    out_dir = tmp_path / "val_out"
    val_t = fc.validate(
        res, genome=genome, proteins=prot, transcripts=mrna,
        index=idx, no_placements=True, keep_outputs=out_dir,
    )
    assert val_t.out_dir == str(out_dir)
    assert val_t.transcripts.iloc[0]["genome_vs_mrna"] == "identical"
    assert val_t.summary.iloc[0]["coordinate_status"] == "unchanged"
    assert not val_t.summary_bed.empty

    # 3. Reload saved validation directory
    reloaded = fc.read_validation_dir(out_dir)
    assert reloaded.n_queries == val_t.n_queries
    assert reloaded.n_ok_proteins == 1


def test_validate_requires_reference_input(tmp_path: Path):
    idx, genome, _, _ = _make_mini_fixture(tmp_path)
    mapper = fc.Mapper(idx)
    res = mapper.map("P1", aa_start=2, aa_end=6, domain_id="D1", output="coding")
    with pytest.raises(ValueError, match="requires at least one"):
        mapper.validate(res, genome=genome)
