"""v14/05 (B2): validation_differences region / residue and the cds_* counts
use the protein's CDS in the mRNA when --proteins verifies the numbering or
the shifted numbering is renumbered (an --alignments record); the annotated
CDS otherwise. Mixed events are one row (5'UTR+CDS / CDS+3'UTR) counting only
their coding nt; the stop codon is outside the CDS."""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))

import fastCDS.validate as fv  # noqa: E402
import test_validate as tv  # noqa: E402
from conftest import read_tsv, run_mapping  # noqa: E402

FULL = "ATG" + "".join(tv.CODONS) + "".join(tv.CODONS[:4])     # 75 nt, 25 codons


def _run(binary, tmp_path, fa, gtf, mrna, protein, cigar=None):
    out = tmp_path / "out"
    run_mapping(binary, tv.index(binary, gtf, tmp_path), "ENSPT\t2\t5\tD\n", out)
    extra = ["--proteins", tv.protein_fasta(tmp_path, protein)]
    if cigar:
        sam = tmp_path / "a.sam"
        sam.write_text(f"@HD\tVN:1.6\nENSTT.1\t0\tchrF\t10\t60\t{cigar}\t*\t0\t0\t{mrna}\t*\n")
        extra += ["--alignments", sam]
    tx, adj = tv.run_tx(out, fa, tv.transcript_fasta(tmp_path, mrna), *extra)
    diffs = [(d["region"], d["kind"], d["transcript_position"], d["residue"])
             for d in read_tsv(out / "validation_differences.tsv")]
    t = tx[0]
    return (t["alignment_source"], t["genome_vs_mrna"], t["cds_indels"], t["cds_substituted_nt"],
            t["cds_transcript_only_nt"], t["utr_events"]), diffs, adj["D"]


def _genome(tmp_path, cds, cds_seq, write=None):
    gtf, fa = tv.build(tmp_path, chrom="chrF", strand="+", exons=[(10, 120)], cds=cds, cds_seq=cds_seq)
    g = tv.genome_seq(fa)
    if write:
        for pos, seq in write:
            g = g[:pos - 1] + seq + g[pos - 1 + len(seq):]
        fa.write_text(">chrF\n" + "\n".join(g[k:k + 60] for k in range(0, len(g), 60)) + "\n")
    return gtf, fa, g


def shifted_case(tmp_path):
    """The protein starts 12 nt before the annotated CDS (genome 28 vs 40),
    and the mRNA carries GCA after genome 33, inside the protein's CDS: the
    numbering is shifted (protein_start = mRNA 18)."""
    gtf, fa, g = _genome(tmp_path, [(40, 102)], FULL[12:], write=[(28, FULL[:12])])
    mrna = g[9:33] + "GCA" + g[33:120]
    protein = fv.translate(FULL[:6] + "GCA" + FULL[6:])
    return gtf, fa, mrna, protein


def test_shifted_numbering_with_a_record_uses_the_protein_frame(binary, tmp_path):
    gtf, fa, mrna, protein = shifted_case(tmp_path)
    tx, diffs, d = _run(binary, tmp_path, fa, gtf, mrna, protein, "24=3I87=")
    # mRNA 25-27 are the protein's residue 3 (mRNA 18 = residue 1)
    assert diffs == [("CDS", "transcript_insertion", "25", "3")]
    assert tx == ("file", "cds_indel", "1", "0", "3", "0")
    assert d["coordinate_status"] == "adjusted"            # renumbered, as before


def test_shifted_numbering_without_a_record_keeps_the_annotated_frame(binary, tmp_path):
    gtf, fa, mrna, protein = shifted_case(tmp_path)
    tx, diffs, _ = _run(binary, tmp_path, fa, gtf, mrna, protein)
    assert [(r, k, res) for r, k, _, res in diffs] == [("5'UTR", "transcript_insertion", "NA")]
    assert tx == ("internal", "utr_only", "0", "0", "0", "1")


def test_truncated_annotation_tail_is_cds(binary, tmp_path):
    """Annotated CDS 20-61 (14 codons); the mRNA encodes 18 (62-73 are coding
    too) and differs from the genome at 66: verified numbering, the
    substitution is in the protein's residue 16, not 3' UTR."""
    full = "ATG" + "".join(tv.CODONS[:17])
    gtf, fa, g = _genome(tmp_path, [(20, 61)], full[:42], write=[(62, full[42:])])
    mrna = g[9:65] + ("A" if g[65] != "A" else "G") + g[66:120]
    tx, diffs, _ = _run(binary, tmp_path, fa, gtf, mrna, fv.translate(mrna[10:64]))
    assert diffs == [("CDS", "substitution", "57", "16")]
    assert tx == ("internal", "cds_substitution", "0", "1", "0", "0")


def test_stop_codon_is_outside_the_cds(binary, tmp_path):
    gtf, fa, g = _genome(tmp_path, [(20, 94)], FULL, write=[(95, "TAA")])
    mrna = g[9:94] + "C" + g[95:120]                           # TAA -> CAA
    tx, diffs, _ = _run(binary, tmp_path, fa, gtf, mrna, fv.translate(FULL))
    assert diffs == [("3'UTR", "substitution", "86", "NA")]
    assert tx == ("internal", "utr_only", "0", "0", "0", "1")


def test_frame_split_rules():
    frame = (10, 40)                                           # coding mRNA 10..39
    split = fv._frame_split
    assert split("ins", 8, 5, frame) == (3, "5'UTR+CDS")      # 2 UTR + 3 coding nt
    assert split("ins", 38, 5, frame) == (2, "CDS+3'UTR")
    assert split("ins", 12, 3, frame) == (3, "CDS")
    assert split("ins", 5, 5, frame) == (0, "5'UTR")           # ends at the first coding base
    assert split("sub", 40, 1, frame) == (0, "3'UTR")          # first base after: stop codon
    assert split("del", 10, 2, frame) == (0, "5'UTR")          # before the first coding base
    assert split("del", 11, 2, frame) == (2, "CDS")
    assert split("del", 40, 2, frame) == (0, "3'UTR")          # after the last coding base


def test_reframed_row_residue_and_mixed_region():
    row = dict.fromkeys(fv.DIFFERENCE_HEADER, "x")
    row.update(kind="transcript_insertion", transcript_position="9", transcript_allele="GGGCA",
               genome_allele="-", region="5'UTR", residue="NA")
    r = dict(zip(fv.DIFFERENCE_HEADER, fv._reframe_row([row[k] for k in fv.DIFFERENCE_HEADER], (10, 40))))
    assert (r["region"], r["residue"]) == ("5'UTR+CDS", 1)


def test_annotated_fallback_counts_only_the_coding_bases():
    """No verified frame: an insertion before the first coding base that
    supplies the missing base of a partial first codon (lead 1) is mixed."""
    e = fv.Event("ins", 10, 10, 3)                            # mRNA 10-12, cds_t 13
    assert fv._annotated_split(e, 10, 80, 13, 1) == (1, "5'UTR+CDS")
    assert fv._annotated_split(e, 10, 80, 13, 0) == (0, "5'UTR")
    assert fv._annotated_split(fv.Event("ins", 20, 23, 3), 10, 80, 13, 0) == (3, "CDS")
    assert fv._annotated_split(fv.Event("sub", 81, 84, 1), 10, 80, 13, 0) == (0, "3'UTR")
