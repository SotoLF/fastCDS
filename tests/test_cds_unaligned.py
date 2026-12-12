"""Coding bases the alignment leaves without an mRNA base and no event
explains (a BAM record that ends inside the CDS; validate's own alignment
that cannot re-anchor): unplaced, like the bases an --alignments record does
not place."""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))

import fastCDS.validate as fv  # noqa: E402
import test_validate as tv  # noqa: E402
from conftest import read_tsv, run_mapping  # noqa: E402


def tail_case(binary, tmp_path, mode, protein_tail_differs=False):
    """One exon 10-120, CDS 40-114 (25 codons, mRNA 30-104). bam: the record
    aligns the first 95 mRNA bases and soft-clips the rest (CDS 105-114 not
    aligned). internal: the mRNA's last 16 bases differ from the genome, so
    validate's alignment stops there."""
    cds = "ATG" + "".join(tv.CODONS + tv.CODONS[:4])
    gtf, fa = tv.build(tmp_path, chrom="chrU", strand="+", exons=[(10, 120)],
                       cds=[(40, 114)], cds_seq=cds)
    ex = tv.genome_seq(fa)[9:120]
    extra = []
    if mode == "bam":
        mrna = ex
        sam = tmp_path / "a.sam"
        sam.write_text(f"@HD\tVN:1.6\nENSTT.1\t0\tchrU\t10\t60\t95M16S\t*\t0\t0\t{mrna}\t*\n")
        extra = ["--alignments", sam]
    else:
        mrna = ex[:95] + "TTGTTGTTGTTGTTGT"
    prot = fv.translate(mrna[30:105])
    if protein_tail_differs:
        prot = prot[:-1] + ("W" if prot[-1] != "W" else "A")
    out = tmp_path / "out"
    run_mapping(binary, tv.index(binary, gtf, tmp_path), "ENSPT\t2\t10\tFRONT\nENSPT\t20\t25\tEND\n", out)
    tx, adj = tv.run_tx(out, fa, tv.transcript_fasta(tmp_path, mrna), "--proteins",
                        tv.protein_fasta(tmp_path, prot), *extra)
    return tx[0], adj


@pytest.mark.parametrize("mode,reason,blocks,absent,unresolved", [
    ("bam", "bam_unaligned", "97-104", "10", "22-25"),
    ("internal", "internal_unaligned", "97-105", "9", "23-25"),
])
def test_unaligned_cds_end_is_unplaced(binary, tmp_path, mode, reason, blocks, absent, unresolved):
    # (absent: the END domain's unplaced bases; cds_unaligned_nt: the transcript's)
    tx, adj = tail_case(binary, tmp_path, mode)
    front, end = adj["FRONT"], adj["END"]
    assert (front["coordinate_status"], front["validate_completeness"],
            front["unresolved_aa_positions"]) == ("unchanged", "complete", "NA")
    # before: unchanged / complete / no unresolved residue, with map's 97-114
    assert (end["coordinate_status"], end["validate_completeness"],
            end["validate_incomplete_reason"]) == ("adjusted", "partial", reason)
    assert (end["original_blocks"], end["corrected_blocks"]) == ("97-114", blocks)
    assert (end["absent_in_genome_nt"], end["unresolved_aa_positions"]) == (absent, unresolved)
    # the unaligned mRNA tail is translated, not read as X and skipped
    assert tx["mrna_vs_protein"] == "ok"
    # no difference in the CDS, but not all of it aligned: not identical
    assert tx["genome_vs_mrna"] == "cds_unaligned"
    assert tx["cds_unaligned_nt"] == absent        # all unplaced bases are in END


def test_mrna_vs_protein_compares_the_unaligned_tail(binary, tmp_path):
    tx, _ = tail_case(binary, tmp_path, "internal", protein_tail_differs=True)
    assert tx["mrna_vs_protein"] == "substitution"


def test_genome_only_bases_are_not_unplaced(binary, tmp_path):
    """A deletion in the mRNA (genome-only bases) is an event: accounted for,
    not unplaced (the insertion case of test_validate has none either)."""
    idx, fa, rna = tv.insertion_case(binary, tmp_path)
    q_out = tmp_path / "out"
    run_mapping(binary, idx, "ENSPT\t9\t14\tD\n", q_out)
    queries, has_utr = fv.read_run(str(q_out))
    q = queries[0]
    genome = fv.Genome(str(fa))
    T = fv.read_fasta(str(rna))[0]["ENSTT"]
    tx = fv.align_transcript(q, genome, "chrI", T)
    assert tx.cds_unaligned_nt == 0
    assert all(p >= 0 or t >= 0 for p, t, _ in tx.cds_bases)   # no (-1, -1) base


def test_cds_unaligned_placement_does_not_match():
    """A placement whose CDS is not wholly aligned (cds_unaligned) is neither
    counted as matching nor reported as matching by report_placements. v14/06:
    the status carries the coverage (identical / utr_only need the whole
    reference CDS compared), so an identical placement counts."""
    res = fv.PlacementChecks({"T1": [("T1_1", "chrP", "+"), ("T1_2", "chrQ", "+")]})
    row = lambda st: {"genome_vs_mrna": st, "mrna_unaligned_terminal_nt": 0}
    res.transcript = {"T1_1": row("cds_unaligned"), "T1_2": row("identical")}
    assert fv.placement_counts(res, "transcript") == {"T1": (2, 1, 0)}


def test_cds_unaligned_nt_zero_and_na(binary, tmp_path):
    """0 when the whole CDS is aligned or explained (an mRNA insertion), NA
    when the transcript could not be checked (missing from --transcripts)."""
    idx, fa, rna = tv.insertion_case(binary, tmp_path)
    out = tmp_path / "out"
    run_mapping(binary, idx, "ENSPT\t9\t14\tD\n", out)
    tx, _ = tv.run_tx(out, fa, rna)
    assert (tx[0]["genome_vs_mrna"], tx[0]["cds_unaligned_nt"]) == ("cds_indel", "0")
    queries, has_utr = fv.read_run(str(out))
    rows, _, _ = fv.check_transcripts(queries, fv.Genome(str(fa)), {}, None, None, None, 20)
    tx = dict(zip(fv.TRANSCRIPT_HEADER, map(str, rows[0])))
    assert (tx["genome_vs_mrna"], tx["cds_unaligned_nt"]) == ("no_transcript", "NA")
