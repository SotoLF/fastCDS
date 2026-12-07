"""completeness / incomplete_reason of `fastCDS validate` (diagnostic columns).

They describe the coordinates validate already reports and never change them:
unit tests on synthetic alignments, where the expected values follow from the
construction.
"""

from __future__ import annotations

import sys

from conftest import REPO_ROOT

sys.path.insert(0, str(REPO_ROOT / "python"))
from fastCDS import validate as fv  # noqa: E402

CODONS = ["ATG", "GCT", "AAA", "GAT", "TGT", "TGG"]   # M A K D C W
PROT = "MAKDCW"


def query(a1, a2, phase=0):
    return fv.Query(input_id=f"q|{a1}-{a2}", protein_id="P1", transcript_id="T1",
                    gene_name="G", chrom="chr1", strand="+", aa_start=a1, aa_end=a2,
                    cds_start_phase=phase)


def tx_with(bases, source="file", numbering_ok=None):
    tx = fv.TxAlignment("aligned", "exons", [], 0, 10, 0, source=source)
    tx.cds_bases = bases
    tx.numbering_ok = numbering_ok
    return tx


def bases_from(seq, start=1000, absent=()):
    out, g = [], start
    for t, b in enumerate(seq):
        if t in absent:
            out.append((-1, t, "-"))
        else:
            out.append((g, t, b))
            g += 1
    return out


def test_rules():
    assert fv._completeness(30, 30, 0, 0, "file") == ("complete", "-")
    assert fv._completeness(30, 0, 30, 0, "file") == ("unmapped", "gtf_incomplete")
    assert fv._completeness(30, 24, 0, 6, "file") == ("partial", "bam_unaligned")
    assert fv._completeness(30, 24, 0, 6, "internal") == ("partial", "internal_unaligned")
    assert fv._completeness(30, 24, 0, 6, "internal:not_in_file") == ("partial", "internal_unaligned")
    assert fv._completeness(30, 21, 3, 6, "file") == ("partial", "gtf_incomplete+bam_unaligned")
    assert fv._completeness(30, 27, 0, 0, "file") == ("partial", "unknown")


def test_insertion_in_window_is_partial_and_coordinates_unchanged():
    T = "".join(CODONS)
    bases = bases_from(T, absent={6, 7, 8})            # codon 3 not in the genome
    r = fv.adjust_domain(query(2, 4), tx_with(bases), T, "chr1", PROT)
    assert r["corrected_blocks"] == [(1003, 1008)]     # as 2.4.0 computes them
    assert (r["completeness"], r["incomplete_reason"]) == ("partial", "bam_unaligned")
    r = fv.adjust_domain(query(2, 4), tx_with(bases, source="internal"), T, "chr1", PROT)
    assert r["incomplete_reason"] == "internal_unaligned"


def test_window_past_the_annotated_cds():
    T = "".join(CODONS)
    r = fv.adjust_domain(query(4, 6), tx_with(bases_from(T[:12])), T, "chr1", PROT)
    assert r["corrected_blocks"] == [(1009, 1011)]
    assert (r["completeness"], r["incomplete_reason"]) == ("partial", "gtf_incomplete")


def test_complete():
    T = "".join(CODONS)
    r = fv.adjust_domain(query(1, 6), tx_with(bases_from(T)), T, "chr1", PROT)
    assert (r["completeness"], r["incomplete_reason"]) == ("complete", "-")


def test_numbering_mismatch_discards_corrected_coordinates():
    # the protein starts 3 nt before the annotated CDS: the positions of these
    # residue numbers belong to other residues
    utr_cds = "GGG" + "".join(CODONS)
    tx = fv.TxAlignment("aligned", "exons", [], 0, 20, 6, source="file")
    fv.check_numbering(query(1, 1), tx, utr_cds, PROT, fv.STANDARD_TABLE)
    assert tx.numbering_ok is False
    tx.cds_bases = bases_from(utr_cds)
    r = fv.adjust_domain(query(2, 3), tx, utr_cds, "chr1", PROT)
    assert r["corrected_blocks"] == []                       # NA in the tables
    assert r["status"] == "unverified"
    assert (r["completeness"], r["incomplete_reason"]) == ("unmapped", "gtf_incomplete")
    assert fv._bed12(query(2, 3), r["corrected_blocks"], r["status"]) == ""
    tx.source = "internal"
    r = fv.adjust_domain(query(2, 3), tx, utr_cds, "chr1", PROT)
    assert (r["completeness"], r["incomplete_reason"]) == ("unmapped", "unknown")


def test_numbering_right_or_unverifiable_keeps_coordinates():
    utr_cds = "GGG" + "".join(CODONS)
    ok = fv.TxAlignment("aligned", "exons", [], 3, 20, 3, source="file")
    fv.check_numbering(query(1, 1), ok, utr_cds, PROT, fv.STANDARD_TABLE)
    assert ok.numbering_ok is True
    # the mRNA does not encode the protein anywhere: not checked, kept
    bad = fv.TxAlignment("aligned", "exons", [], 3, 20, 6, source="file")
    fv.check_numbering(query(1, 1), bad, utr_cds, "MAKDCY", fv.STANDARD_TABLE)
    assert bad.numbering_ok is None
    bad.cds_bases = bases_from(utr_cds[6:])
    r = fv.adjust_domain(query(2, 3), bad, utr_cds, "chr1", PROT)
    assert r["corrected_blocks"] != [] and r["completeness"] == "complete"


def test_no_protein_no_check():
    tx = fv.TxAlignment("aligned", "exons", [], 0, 20, 0, source="file")
    fv.check_numbering(query(1, 1), tx, "".join(CODONS), None, fv.STANDARD_TABLE)
    assert tx.numbering_ok is None


def test_correction_without_coordinates_is_not_corrected():
    # every base of codons 2-3 left unplaced by the alignment: 2.4.0 said
    # `corrected` with corrected_blocks NA; now unverified
    T = "".join(CODONS)
    bases = bases_from(T, absent=set(range(3, 9)))
    q = query(2, 3)
    q.rows = [fv.CdsRow(1000, 1017, 1, 18, True, 1003, 1008)]    # map's coordinates
    r = fv.adjust_domain(q, tx_with(bases), T, "chr1", PROT)
    assert r["original_blocks"] == [(1003, 1008)]
    assert r["corrected_blocks"] == []
    assert r["status"] == "unverified"
    assert (r["completeness"], r["incomplete_reason"]) == ("unmapped", "bam_unaligned")
    # a partial result with coordinates keeps its status
    q = query(2, 4)
    q.rows = [fv.CdsRow(1000, 1017, 1, 18, True, 1003, 1011)]
    r = fv.adjust_domain(q, tx_with(bases_from(T, absent={6, 7, 8})), T, "chr1", PROT)
    assert r["corrected_blocks"] == [(1003, 1008)] and r["status"] == "corrected"
