"""v14/12: mrna_vs_protein says whether the mRNA encodes the protein. Where
the mRNA encodes the whole protein in one frame (check_numbering: the
annotated start, or the position it finds), its translation there is
compared, whatever the annotated CDS, the alignment or its coverage;
otherwise (a real difference, a programmed frameshift) the mRNA's annotated
CDS is compared, as before."""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))

import fastCDS.validate as fv  # noqa: E402
import test_validate as tv  # noqa: E402
import test_overlapping_cds as toc  # noqa: E402
import test_protein_frame as tpf  # noqa: E402
from conftest import read_tsv, run_mapping  # noqa: E402

FULL = "ATG" + "".join(tv.CODONS[:17])          # 54 nt, 18 codons
TAIL = "TAA" + "CTCTCTCTCT"


def _run(binary, tmp_path, gtf, fa, mrna, protein, cigar=None, chrom="chrF", pos=10):
    out = tmp_path / "out"
    run_mapping(binary, tv.index(binary, gtf, tmp_path), "ENSPT\t2\t5\tD\n", out)
    extra = ["--proteins", tv.protein_fasta(tmp_path, protein)]
    if cigar:
        sam = tmp_path / "a.sam"
        sam.write_text(f"@HD\tVN:1.6\nENSTT.1\t0\t{chrom}\t{pos}\t60\t{cigar}\t*\t0\t0\t{mrna}\t*\n")
        extra += ["--alignments", sam]
    tx, adj = tv.run_tx(out, fa, tv.transcript_fasta(tmp_path, mrna), *extra)
    prot = read_tsv(out / "validation_transcripts.tsv")[0]
    t = tx[0]
    return t["alignment_source"], t["mrna_vs_protein"], prot["genome_vs_protein"], adj["D"]["coordinate_status"]


@pytest.mark.parametrize("cigar,source", [("40=37S", "file"), (None, "internal")])
def test_truncated_annotation_mrna_encodes_the_protein(binary, tmp_path, cigar, source):
    """CRLF2 (GRCh37): the annotated CDS (10 codons) is shorter than the
    protein (18); the mRNA encodes it whole from the annotated start, its
    tail past the annotated exons. ok with the record and without it
    (before: the record gave indel, from the annotated CDS window); the
    truncation still shows in genome_vs_protein."""
    gtf, fa = tv.build(tmp_path, chrom="chrF", strand="+", exons=[(10, 52)], cds=[(20, 49)],
                       cds_seq=FULL[:30])
    g = tv.genome_seq(fa)
    mrna = g[9:49] + FULL[30:] + TAIL
    assert _run(binary, tmp_path, gtf, fa, mrna, fv.translate(FULL), cigar)[:3] == (source, "ok", "indel")


@pytest.mark.parametrize("cigar", ["24=3I87=", None])
def test_shifted_numbering_mrna_encodes_the_protein(binary, tmp_path, cigar):
    """The protein starts 12 nt before the annotated CDS (test_protein_frame):
    the mRNA encodes it whole at another position: ok, renumbered or not."""
    gtf, fa, mrna, protein = tpf.shifted_case(tmp_path)
    src, vs, gp, _ = _run(binary, tmp_path, gtf, fa, mrna, protein, cigar)
    assert vs == "ok" and gp != "ok"


@pytest.mark.parametrize("cigar", ["111=", None])
def test_real_difference_is_kept(binary, tmp_path, cigar):
    """The protein differs from the mRNA at residue 6: the mRNA does not encode
    it, so the annotated CDS is compared, as before: substitution."""
    cds = "ATG" + "".join(tv.CODONS[:16]) + "TAA"
    gtf, fa = tv.build(tmp_path, chrom="chrF", strand="+", exons=[(10, 120)], cds=[(20, 70)],
                       cds_seq=cds[:51])
    g = tv.genome_seq(fa)
    mrna = g[9:120]
    p = fv.translate(cds[:51])
    protein = p[:5] + ("W" if p[5] != "W" else "C") + p[6:]
    assert _run(binary, tmp_path, gtf, fa, mrna, protein, cigar)[1] == "substitution"


@pytest.mark.parametrize("cds", [toc.MINUS1, toc.PLUS1])
def test_programmed_frameshift_compares_the_annotated_cds(binary, tmp_path, cds):
    """PEG10 (-1) / OAZ (+1): the mRNA does not encode the protein in one
    frame; the annotated CDS models the frameshift and is compared: ok."""
    tx, _, _, _ = toc._run(binary, tmp_path, cds, "proteins")
    assert tx[0]["mrna_vs_protein"] == "ok"


def test_encoded_position_is_recorded_by_check_numbering():
    """check_numbering keeps where the mRNA encodes the protein, also when
    several positions fit (protein_start stays None then)."""
    q = type("Q", (), {"cds_start_phase": 0})()
    p = fv.translate(FULL)
    T = "CC" + FULL + "GG" + FULL + "TT"
    tx = fv.TxAlignment("aligned", "exons", [], 0, 53, 2)
    fv.check_numbering(q, tx, T, p, fv.STANDARD_TABLE)
    assert (tx.numbering_ok, tx.protein_encoded_at) == (True, 2)
    tx = fv.TxAlignment("aligned", "exons", [], 0, 53, 0)          # annotated start off by 2
    fv.check_numbering(q, tx, T, p, fv.STANDARD_TABLE)
    assert (tx.numbering_ok, tx.protein_start, tx.protein_encoded_at) == (False, None, 2)
