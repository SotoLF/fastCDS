"""PECAM1 (GRCh37, NM_000442): mRNA bases outside the aligned span (an
--alignments soft clip; validate's own alignment of an mRNA end the
annotation does not cover) are mrna_unaligned_terminal_nt, not an insertion, at
either end. Real CIGAR insertions are kept, and an insertion just before the
first coding base is 5'UTR unless its bases reach the annotated CDS (residue
1 then). The genome_vs_mrna categories are unchanged."""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))

import fastCDS.validate as fv  # noqa: E402
import test_validate as tv  # noqa: E402
from conftest import read_tsv, run_mapping  # noqa: E402

CDS = "ATG" + "".join(tv.CODONS) + "".join(tv.CODONS[:4])      # 75 nt, 25 codons
EXTRA5 = "GGGTTTGGGTTTGGGTTTGGGTTTGGGTTT"                     # 30 nt not in the genome
EXTRA3 = "CTCTCTCTCTCTCTCTCTCT"                               # 20 nt, no poly(A)


def run(binary, tmp_path, exons, cds, mrna_of, cigar=None, cds_seq=CDS, phase=0,
        protein=True):
    gtf, fa = tv.build(tmp_path, chrom="chrE", strand="+", exons=exons, cds=cds,
                       cds_seq=cds_seq, first_phase=phase)
    mrna = mrna_of(tv.genome_seq(fa))
    out = tmp_path / "out"
    run_mapping(binary, tv.index(binary, gtf, tmp_path), "ENSPT\t3\t6\tD\n", out)
    extra = []
    if protein:
        extra += ["--proteins", tv.protein_fasta(tmp_path, fv.translate(cds_seq))]
    if cigar:
        sam = tmp_path / "a.sam"
        sam.write_text(f"@HD\tVN:1.6\nENSTT.1\t0\tchrE\t{exons[0][0]}\t60\t{cigar}\t*\t0\t0\t{mrna}\t*\n")
        extra += ["--alignments", sam]
    tx, adj = tv.run_tx(out, fa, tv.transcript_fasta(tmp_path, mrna), *extra)
    diffs = [(d["region"], d["kind"], d["transcript_position"], d["residue"], len(d["transcript_allele"]))
             for d in read_tsv(out / "validation_differences.tsv")]
    return tx[0], adj["D"], diffs


def _tx(t):
    return (t["alignment_source"], t["genome_vs_mrna"], t["cds_indels"],
            t["cds_transcript_only_nt"], t["utr_events"], t["mrna_unaligned_terminal_nt"])


@pytest.mark.parametrize("cigar,source", [("30S75=20S", "file"), (None, "internal")])
def test_unaligned_ends_are_not_insertions(binary, tmp_path, cigar, source):
    """The annotation starts at the CDS (no 5' UTR: PECAM1's partial chr17
    model) and the mRNA has 30 extra bases before it and 20 after: no
    difference (before: a CDS insertion with a negative residue, 5' only).
    v14/06: the protein's frame shows the whole CDS compared, but not the
    whole mRNA: utr_only (identical needs mrna_unaligned_terminal_nt 0)."""
    tx, d, diffs = run(binary, tmp_path, [(20, 94)], [(20, 94)],
                       lambda g: EXTRA5 + g[19:94] + EXTRA3, cigar)
    assert diffs == []
    assert _tx(tx) == (source, "utr_only", "0", "0", "0", "50")
    assert (d["coordinate_status"], d["corrected_blocks"]) == ("unchanged", "26-37")


def test_real_cigar_insertion_is_kept(binary, tmp_path):
    """A 3-nt insertion inside the CDS (record 50= 3I 35=) with a 5' clip:
    the insertion stays, with its residue; the clip is no event."""
    tx, d, diffs = run(binary, tmp_path, [(10, 94)], [(20, 94)],
                       lambda g: EXTRA5 + g[9:59] + "GCA" + g[59:94], "30S50=3I35=",
                       protein=False)
    assert diffs == [("CDS", "transcript_insertion", "81", "14", 3)]
    assert _tx(tx) == ("file", "cds_indel", "1", "3", "0", "30")


def test_insertion_before_the_cds_is_utr(binary, tmp_path):
    """4 mRNA bases between the 5' UTR and the first coding base (record
    10= 4I 75=): 5'UTR, residue NA; the transcript is utr_only."""
    tx, d, diffs = run(binary, tmp_path, [(10, 94)], [(20, 94)],
                       lambda g: g[9:19] + "TTTT" + g[19:94], "10=4I75=")
    assert diffs == [("5'UTR", "transcript_insertion", "11", "NA", 4)]
    assert _tx(tx) == ("file", "utr_only", "0", "0", "1", "0")
    assert d["coordinate_status"] == "unchanged"


def test_insertion_reaching_a_partial_first_codon_is_cds(binary, tmp_path):
    """CDS with frame 2 (1 base of codon 1 missing): a 3-nt insertion right
    before the first coding base supplies that base, so it reaches the CDS.
    v14/05: one event, 5'UTR+CDS, residue 1, and only the supplied base is
    coding (cds_transcript_only_nt 1)."""
    cds = "GA" + "".join(tv.CODONS[:19])                         # 2 + 57 nt
    tx, d, diffs = run(binary, tmp_path, [(10, 78)], [(20, 78)],
                       lambda g: g[9:19] + "TTT" + g[19:78], "10=3I59=",
                       cds_seq=cds, phase=2, protein=False)
    assert diffs == [("5'UTR+CDS", "transcript_insertion", "11", "1", 3)]
    assert _tx(tx)[:4] == ("file", "cds_indel", "1", "1")


def test_event_in_cds_rule():
    ins = lambda g, t, n: fv.Event("ins", g, t, n)
    # insertion at the first coding base (g = cds_first = 10), CDS at mRNA 14
    assert fv._event_in_cds(ins(10, 10, 4), 10, 84, 14, 0) is False     # ends at cds_t
    assert fv._event_in_cds(ins(10, 10, 5), 10, 84, 15, 1) is True      # reaches the lead base
    assert fv._event_in_cds(ins(11, 15, 3), 10, 84, 14, 0) is True      # inside
    assert fv._event_in_cds(fv.Event("del", 10, 14, 2), 10, 84, 14, 0) is True
