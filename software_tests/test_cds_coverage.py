"""v14/06 (C3): identical / utr_only say the reference CDS has no difference,
so they need it compared whole (identical, the whole evaluated mRNA too);
otherwise cds_unaligned. A difference found in the CDS keeps its status
whatever the coverage. cds_unaligned_nt counts in the protein's frame (mRNA
bases) or the annotated one (genome bases); NA when, without the protein's
frame, an mRNA end outside the exons may be coding. A 3' end past an
annotated stop that reads as a stop in the mRNA is 3' UTR."""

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


def _case(tmp_path, exons, cds, cds_seq, write=()):
    gtf, fa = tv.build(tmp_path, chrom="chrC", strand="+", exons=exons, cds=cds, cds_seq=cds_seq)
    g = tv.genome_seq(fa)
    for pos, seq in write:
        g = g[:pos - 1] + seq + g[pos - 1 + len(seq):]
    fa.write_text(">chrC\n" + "\n".join(g[k:k + 60] for k in range(0, len(g), 60)) + "\n")
    return gtf, fa, g


def _run(binary, tmp_path, gtf, fa, mrna, protein=None):
    out = tmp_path / "out"
    run_mapping(binary, tv.index(binary, gtf, tmp_path), "ENSPT\t3\t6\tD\n", out)
    extra = ["--proteins", tv.protein_fasta(tmp_path, protein)] if protein else []
    tx, adj = tv.run_tx(out, fa, tv.transcript_fasta(tmp_path, mrna), *extra)
    t = tx[0]
    return (t["genome_vs_mrna"], t["cds_unaligned_nt"], t["mrna_outside_exons_nt"]), adj["D"]


# Annotated CDS 20-94 (25 codons), exons 10-110; the stop codon at 95-97.
def _stop_case(tmp_path, stop="TAA"):
    return _case(tmp_path, [(10, 110)], [(20, 94)], CDS, write=[(95, stop)] if stop else ())


def test_3p_end_past_a_valid_stop_is_utr(binary, tmp_path):
    """No protein frame: the 3' end outside the exons follows the annotated
    stop, read as a stop in the mRNA: 3' UTR (before: identical)."""
    gtf, fa, g = _stop_case(tmp_path)
    tx, d = _run(binary, tmp_path, gtf, fa, g[9:110] + EXTRA3)
    assert tx == ("utr_only", "0", "20")
    assert d["coordinate_status"] == "unchanged"


@pytest.mark.parametrize("stop,mrna_stop", [(None, None), ("TAA", "TCA")])
def test_3p_end_without_a_valid_stop_is_unknown(binary, tmp_path, stop, mrna_stop):
    """No annotated stop in the genome (CCC), or one the mRNA does not read as
    a stop (TAA -> TCA): the 3' end may be coding, NA."""
    gtf, fa, g = _stop_case(tmp_path, stop)
    mrna = g[9:110]
    if mrna_stop:
        mrna = mrna[:85] + mrna_stop + mrna[88:]
    tx, _ = _run(binary, tmp_path, gtf, fa, mrna + EXTRA3)
    # (validate's own alignment may stop before a mismatch near the end)
    assert tx[:2] == ("cds_unaligned", "NA") and int(tx[2]) >= 20


def test_stop_out_of_the_mrna_frame_is_not_valid(binary, tmp_path):
    """A 1-nt deletion in the CDS: the stop is no longer in the frame of the
    annotated start. The indel keeps its status with an unknown coverage."""
    gtf, fa, g = _stop_case(tmp_path)
    mrna = g[9:49] + g[50:110] + EXTRA3
    tx, _ = _run(binary, tmp_path, gtf, fa, mrna)
    assert tx == ("cds_indel", "NA", "20")


def test_5p_end_without_a_frame_is_unknown(binary, tmp_path):
    """No protein frame: a 5' end outside the exons may hold the start of
    the protein, NA (before: identical); a substitution keeps its status."""
    gtf, fa, g = _stop_case(tmp_path)
    tx, _ = _run(binary, tmp_path, gtf, fa, EXTRA5 + g[9:110])
    assert tx == ("cds_unaligned", "NA", "30")
    mrna = EXTRA5 + g[9:40] + ("A" if g[40] != "A" else "G") + g[41:110]
    tx, _ = _run(binary, tmp_path, gtf, fa, mrna)
    assert tx == ("cds_substitution", "NA", "30")


def test_5p_end_with_the_protein_frame_is_utr(binary, tmp_path):
    """The protein's frame verifies the CDS: the 5' end is UTR (utr_only,
    0); identical needs the whole mRNA aligned."""
    gtf, fa, g = _stop_case(tmp_path)
    protein = fv.translate(CDS)
    assert _run(binary, tmp_path, gtf, fa, EXTRA5 + g[9:110], protein)[0] == ("utr_only", "0", "30")
    assert _run(binary, tmp_path, gtf, fa, g[9:110], protein)[0] == ("identical", "0", "0")


def test_coding_end_outside_the_exons_is_counted_in_the_protein_frame(binary, tmp_path):
    """Annotated CDS 20-49 (10 codons) inside exons 10-52; the mRNA encodes
    18 codons, the last 21 coding nt past the exons (no genomic counterpart).
    Protein frame: 21 coding nt unaligned, cds_unaligned (before: identical);
    without it, the annotated stop (CCC) is not a stop: NA."""
    full = "ATG" + "".join(tv.CODONS[:17])                           # 54 nt
    gtf, fa, g = _case(tmp_path, [(10, 52)], [(20, 49)], full[:30], write=[(50, full[30:33])])
    mrna = g[9:52] + full[33:] + "TAA" + EXTRA3
    assert _run(binary, tmp_path, gtf, fa, mrna, fv.translate(full))[0] == (
        "cds_unaligned", "21", "44")
    assert _run(binary, tmp_path, gtf, fa, mrna)[0] == ("cds_unaligned", "NA", "44")


def test_cds_unaligned_spans():
    """aligned_on = cds, identical: only the CDS (at cds_t) is aligned, so the
    protein's coding bases past it count; the mRNA outside it is not
    evaluated (no NA). aligned_on = exons, identical: the whole mRNA."""
    T = "C" * 100
    tx = fv.TxAlignment("identical", "cds", [], 0, 59, 10, outside_nt=-1, cds_unaligned_nt=0)
    assert fv._cds_unaligned(tx, T, (10, 82)) == 12
    assert fv._cds_unaligned(tx, T, None) == 0
    tx = fv.TxAlignment("identical", "exons", [], 10, 69, 10, cds_unaligned_nt=0)
    assert fv._cds_unaligned(tx, T, (10, 82)) == 0
    tx = fv.TxAlignment("aligned", "exons", [], 0, 59, 10, outside_nt=20, cds_unaligned_nt=0)
    tx.blocks = [(0, 0, 80)]
    assert fv._cds_unaligned(tx, T, None) is None             # 3' end, stop not checked
    tx.stop_ok = True
    assert fv._cds_unaligned(tx, T, None) == 0
    tx.blocks = [(0, 5, 75)]                                  # a 5' end too
    assert fv._cds_unaligned(tx, T, None) is None


def test_stop_in_mrna_rules():
    G = "ATGGCT" + "TAA" + "CC"
    g2t = list(range(len(G)))
    assert fv._stop_in_mrna(G, g2t, G, 0, 5, 0, 0, fv.STANDARD_TABLE)
    # the annotation includes the stop (last three coding bases)
    assert fv._stop_in_mrna(G, g2t, G, 0, 8, 0, 0, fv.STANDARD_TABLE)
    # out of the frame of the annotated start, or the stop's bases not consecutive
    assert not fv._stop_in_mrna(G, g2t, G, 0, 5, 1, 0, fv.STANDARD_TABLE)
    assert not fv._stop_in_mrna(G, g2t[:7] + [-1] + g2t[8:], G, 0, 5, 0, 0, fv.STANDARD_TABLE)


def _copy_case(binary, tmp_path, after_cds):
    """The copy's contig ends in the 3' UTR (an alt locus with part of the
    gene): 15 mRNA bases past it."""
    cds = "ATG" + "".join(tv.CODONS[:9])
    region = "C" * 10 + cds + after_cds + "AAAAA"
    seq = "C" * 10 + region[:-5] + "C" * 130
    cut = "C" * 10 + region[:45]
    fa = tmp_path / "genome.fa"
    fa.write_text(f">chrA\n{seq}\n>chrP\n{cut}\n")
    lines = []
    for chrom, tid, exon in (("chrA", "NM_000011.1", (11, 70)), ("chrP", "NM_000011.1_1", (11, 55))):
        attrs = (f'gene_id "TST"; transcript_id "{tid}"; gene_name "TST"; '
                 'protein_id "NP_000011.1";')
        lines += [f"{chrom}\tt\texon\t{exon[0]}\t{exon[1]}\t.\t+\t.\t{attrs}",
                  f"{chrom}\tt\tCDS\t21\t50\t.\t+\t0\t{attrs}"]
    gtf = tmp_path / "t.gtf"
    gtf.write_text("\n".join(lines) + "\n")
    out = tmp_path / "out"
    run_mapping(binary, tv.index(binary, gtf, tmp_path), "NP_000011.1\t2\t5\tD\n", out)
    rna = tv.transcript_fasta(tmp_path, region, tid="NM_000011")
    fv.main(["--results", str(out), "--genome", str(fa), "--transcripts", str(rna)])
    tx = read_tsv(out / "validation_transcripts.tsv")[0]
    c = read_tsv(out / "transcript_copies.tsv")[0]
    return (tx["genome_vs_mrna"], tx["n_copies_matching_cds"],
            c["copy_genome_vs_mrna"], c["copy_mrna_outside_exons_nt"])


@pytest.mark.parametrize("after_cds,copy_status,matching", [
    ("TAA" + "C" * 17, "utr_only", "1"),        # cut past a valid stop: 3' UTR
    ("C" * 20, "cds_unaligned", "0"),           # no stop: the end may be coding
])
def test_copy_cut_in_the_3p_end(binary, tmp_path, after_cds, copy_status, matching):
    assert _copy_case(binary, tmp_path, after_cds) == ("identical", matching, copy_status, "15")


def test_copy_counts_follow_the_status():
    """Without cds_aligned: identical / utr_only count, cds_unaligned does not,
    nor a CDS difference."""
    res = fv.CopyChecks({"T1": [(c, "chrP", "+") for c in ("A", "B", "C", "D", "E")]})
    res.transcript = {c: {"genome_vs_mrna": s, "mrna_outside_exons_nt": 9}
                      for c, s in zip("ABCDE", ("identical", "utr_only", "cds_unaligned",
                                                 "cds_substitution", "unalignable"))}
    assert fv.copy_counts(res, "transcript") == {"T1": (5, 2, 1)}
    assert not hasattr(res, "cds_aligned")
