"""v14/07 (RYBP, MOB2, RFLNB with validate's own alignment): the start of the
alignment needs an anchor too. An mRNA 5' end the annotated exons do not
cover, whose first 1-2 bases match the first annotated bases by chance, is
not an insertion after those bases: the alignment starts after the mRNA-only
bases (mrna_unaligned_terminal_nt), as with an --alignments soft clip. A real
indel or substitution near the start, also in a repeat, is kept."""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))

import fastCDS.validate as fv  # noqa: E402
import test_validate as tv  # noqa: E402
from conftest import read_tsv, run_mapping  # noqa: E402

CDS = "ATG" + "".join(tv.CODONS) + "".join(tv.CODONS[:4])      # 75 nt, 25 codons
FILL = "CCTTCCTTCCTTCCTTCCTTCCTTCCTTCC"                      # mRNA-only 5' bases


def extra5(chance: str) -> str:
    """30 mRNA-only bases whose first len(chance) match the CDS start."""
    return chance + FILL[: 30 - len(chance)]


@pytest.mark.parametrize("chance", ["A", "AT"])
def test_align_starts_after_an_mrna_only_5p_end(chance):
    G = CDS
    T = extra5(chance) + CDS
    blocks, events = fv.align(G, T)
    # before: blocks (0, 0, k), (k, 30 + k, ...) and an insertion at t = k
    assert blocks == [(0, 30, len(CDS))]
    assert [(e.kind, e.g, e.t, e.n) for e in events] == [("ins", 0, 0, 30)]


def test_genome_only_5p_start_is_a_deletion_at_the_start():
    G = "CCTTCCTT" + CDS
    assert [(e.kind, e.g, e.t, e.n) for e in fv.align(G, CDS)[1]] == [("del", 0, 0, 8)]


@pytest.mark.parametrize("make,expected", [
    # insertion of CT inside a CT repeat, 8 nt from the start: kept, 3'-most
    (lambda s: s[:6] + "CT" + s[6:], [("ins", 8, 8, 2)]),
    # deletion of 3 nt, 5 nt from the start
    (lambda s: s[:5] + s[8:], [("del", 5, 5, 3)]),
    # substitution at the third base
    (lambda s: s[:2] + "G" + s[3:], [("sub", 2, 2, 1)]),
])
def test_real_events_near_the_start_are_kept(make, expected):
    G = "GACTGACTGA" + CDS
    blocks, events = fv.align(G, make(G))
    assert [(e.kind, e.g, e.t, e.n) for e in events] == expected
    assert blocks[0][:2] == (0, 0)


@pytest.mark.parametrize("k,expected_t", [(15, 15), (2, 0)])
def test_repeat_start_scores_the_run_against_the_gap(k, expected_t):
    """CTC repeat at the start and 3 more mRNA bases in it. A 15-nt identical
    start outweighs the gap (15 >= 10 + 3): the insertion stays after it, as
    before (3'-most in the repeat). With only 2 bases of repeat the start is
    re-anchored: the 3 bases are an mRNA 5' end (t = 0)."""
    rep = ("CTC" * 5)[:k]
    G = rep + CDS
    T = "CTC" + G if k == 15 else "CTA" + G
    events = fv.align(G, T)[1]
    assert [(e.kind, e.n) for e in events] == [("ins", 3)] and events[0].t == expected_t


def test_genome_only_bases_after_a_short_start_are_kept():
    """DMRTC1 (GRCh37): an identical start shorter than ANCHOR followed by
    genome-only bases in a repeat is not re-anchored (genome-only bases are an
    event, never free): the alignment is the one before v14/07."""
    G = "CTCCTCCTCCTCCTCCTGCTCCTCCTC" + CDS
    T = G[:17] + G[26:]
    blocks, events = fv.align(G, T)
    assert blocks[0][:2] == (0, 0) and events and events[0].kind == "del" and events[0].t > 0


def test_a_long_first_run_is_kept():
    """A first identical stretch of ANCHOR bases or more is an anchor: the
    insertion after it stays where it was."""
    G = CDS
    T = CDS[:24] + "TTT" + CDS[24:]
    blocks, events = fv.align(G, T)
    assert blocks[0][:2] == (0, 0) and blocks[0][2] >= fv.ANCHOR
    assert [(e.kind, e.n) for e in events] == [("ins", 3)] and events[0].t >= 24


def _run(binary, tmp_path, chance, proteins, sam_contig=None):
    gtf, fa = tv.build(tmp_path, chrom="chrA", strand="+", exons=[(20, 94)], cds=[(20, 94)],
                       cds_seq=CDS)
    mrna = extra5(chance) + tv.genome_seq(fa)[19:94]
    out = tmp_path / "out"
    run_mapping(binary, tv.index(binary, gtf, tmp_path), "ENSPT\t3\t8\tD\n", out)
    extra = ["--proteins", tv.protein_fasta(tmp_path, fv.translate(CDS))] if proteins else []
    if sam_contig:
        sam = tmp_path / "a.sam"
        sam.write_text(f"@HD\tVN:1.6\nENSTT.1\t0\t{sam_contig}\t20\t60\t30S75=\t*\t0\t0\t{mrna}\t*\n")
        extra += ["--alignments", sam]
    tx, adj = tv.run_tx(out, fa, tv.transcript_fasta(tmp_path, mrna), *extra)
    diffs = read_tsv(out / "validation_differences.tsv")
    t, d = tx[0], adj["D"]
    return ((t["alignment_source"], t["genome_vs_mrna"], t["cds_unaligned_nt"], t["mrna_unaligned_terminal_nt"]),
            diffs, (d["coordinate_status"], d["original_blocks"], d["corrected_blocks"]))


@pytest.mark.parametrize("chance", ["A", "AT"])
def test_chance_anchor_with_proteins(binary, tmp_path, chance):
    """Verified numbering (the protein starts at the annotated start): the
    5' end is UTR, no difference; the domain keeps map's coordinates (before:
    a CDS insertion at mRNA 2-3, cds_t 0, numbering not verified)."""
    tx, diffs, dom = _run(binary, tmp_path, chance, True)
    assert tx == ("internal", "utr_only", "0", "30")
    assert diffs == []
    assert dom[0] == "unchanged" and dom[1] == dom[2]


def test_chance_anchor_without_proteins(binary, tmp_path):
    """No --proteins: nothing checks the numbering, so the coordinates come
    from the alignment alone. They stay map's (before: 30 mRNA-only bases
    inside codon 1 shifted every later residue by 10 codons); the 5' end may
    be coding, so the coverage is unknown (C3)."""
    tx, diffs, dom = _run(binary, tmp_path, "AT", False)
    assert tx == ("internal", "cds_unaligned", "NA", "30")
    assert diffs == []
    assert dom == ("unchanged", "26-43", "26-43")


@pytest.mark.parametrize("contig,source", [("chrA", "file"), ("chrZ", "internal:other_contig")])
def test_usable_record_and_internal_fallback(binary, tmp_path, contig, source):
    """A usable --alignments record (30S75=) is used as before; a record on
    another contig falls back to validate's alignment, which gives the same."""
    tx, diffs, dom = _run(binary, tmp_path, "AT", True, contig)
    assert tx == (source, "utr_only", "0", "30")
    assert diffs == [] and dom[0] == "unchanged"
