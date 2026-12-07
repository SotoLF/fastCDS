"""A short space between exons (< SHORT_GAP_NT) is aligned with the exons,
except when the --alignments record skips exactly that space with N: then it
is an intron, not a deletion (XBP1's 26-nt intron). D (POLR2A), aligned bases
and insertions are kept; without a usable record the 30-nt rule applies."""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))

import fastCDS.validate as fv  # noqa: E402
import test_validate as tv  # noqa: E402
from conftest import read_tsv, run_mapping  # noqa: E402

CDS = "ATG" + "".join(tv.CODONS) + "".join(tv.CODONS[:4])   # 75 nt: 41 in exon 1, 34 in exon 2


def case(binary, tmp_path, cigar=None, insert=""):
    """Exons 10-60 and 87-150 (26-nt space 61-86), CDS 20-60 + 87-120. The
    mRNA lacks the space (it is spliced out) and, with `insert`, carries those
    bases at the junction. `cigar`: the record (pos 10), or no --alignments."""
    gtf, fa = tv.build(tmp_path, chrom="chrX", strand="+", exons=[(10, 60), (87, 150)],
                       cds=[(20, 60), (87, 120)], cds_seq=CDS)
    g = tv.genome_seq(fa)
    mrna = g[9:60] + insert + g[86:150]
    out = tmp_path / "out"
    # residues 10-20 cross the junction (residue 14 is split by it)
    run_mapping(binary, tv.index(binary, gtf, tmp_path), "ENSPT\t10\t20\tD\n", out)
    extra = []
    if cigar is not None:
        sam = tmp_path / "a.sam"
        seq = mrna if not cigar.startswith("BADSEQ:") else mrna[:-1] + ("A" if mrna[-1] != "A" else "C")
        cigar = cigar.replace("BADSEQ:", "")
        sam.write_text(f"@HD\tVN:1.6\nENSTT.1\t0\tchrX\t10\t60\t{cigar}\t*\t0\t0\t{seq}\t*\n")
        extra = ["--alignments", sam]
    tx, adj = tv.run_tx(out, fa, tv.transcript_fasta(tmp_path, mrna), "--proteins",
                        tv.protein_fasta(tmp_path, fv.translate(CDS)), *extra)
    diffs = [(d["kind"], d["genomic_start"], d["genomic_end"])
             for d in read_tsv(out / "transcript_differences.tsv")]
    return tx[0], adj["D"], diffs, out, fa, mrna


def _status(tx):
    return (tx["alignment_source"], tx["genome_vs_mrna"], tx["cds_indels"],
            tx["cds_genome_only_nt"], tx["cds_transcript_only_nt"])


def test_n_is_an_intron(binary, tmp_path):
    tx, d, diffs, *_ = case(binary, tmp_path, "51=26N64=")
    assert _status(tx) == ("file", "identical", "0", "0", "0")
    assert diffs == []


def test_d_is_kept(binary, tmp_path):
    tx, d, diffs, *_ = case(binary, tmp_path, "51=26D64=")
    assert _status(tx) == ("file", "cds_indel", "1", "26", "0")
    assert diffs == [("transcript_deletion", "61", "86")]


def test_without_alignments_the_30nt_rule(binary, tmp_path):
    tx, d, diffs, *_ = case(binary, tmp_path)
    assert _status(tx) == ("internal", "cds_indel", "1", "26", "0")
    assert diffs == [("transcript_deletion", "61", "86")]


def test_rejected_record_falls_back(binary, tmp_path):
    """An N record whose SEQ is not the --transcripts sequence is not used:
    validate aligns the transcript itself, as without the record."""
    tx, d, diffs, *_ = case(binary, tmp_path, "BADSEQ:51=26N64=")
    assert _status(tx) == ("internal:sequence_differs", "cds_indel", "1", "26", "0")
    assert diffs == [("transcript_deletion", "61", "86")]


def test_only_an_exact_n_counts():
    """An N that does not span exactly the space leaves it as it is."""
    q = fv.Query("D", "P", "T", "G", "chrX", "+", 1, 2, 0,
                 exons=[(10, 60, "CDS"), (61, 86, "gap"), (87, 150, "CDS")])
    rec = lambda cig: fv.Alignment("chrX", 10, 150, False, cig, 115)
    assert fv._record_introns(rec([("=", 51), ("N", 26), ("=", 64)]), q) == frozenset({(61, 86)})
    assert fv._record_introns(rec([("=", 51), ("N", 25), ("=", 65)]), q) == frozenset()
    assert fv._record_introns(rec([("=", 50), ("N", 27), ("=", 64)]), q) == frozenset()
    assert fv._record_introns(rec([("=", 51), ("D", 26), ("=", 64)]), q) == frozenset()


def test_domain_across_the_intron_keeps_its_coordinates(binary, tmp_path):
    (tmp_path / "n").mkdir()
    (tmp_path / "i").mkdir()
    _, dn, *_ = case(binary, tmp_path / "n", "51=26N64=")
    _, di, *_ = case(binary, tmp_path / "i")
    keys = ("coordinate_status", "validate_completeness", "original_blocks",
            "corrected_blocks", "corrected_vs_protein", "unresolved_aa_positions")
    assert {k: dn[k] for k in keys} == {k: di[k] for k in keys}
    assert (dn["coordinate_status"], dn["corrected_blocks"], dn["corrected_vs_protein"]) == (
        "unchanged", "47-60,87-105", "ok")


def test_n_plus_insertion_drops_only_the_false_deletion(binary, tmp_path):
    """The mRNA carries 3 bases at the junction (an in-frame insertion). A
    record that skips the space with N keeps the insertion and drops only the
    26-nt deletion; the same record with D instead reports both."""
    (tmp_path / "n").mkdir()
    (tmp_path / "d").mkdir()
    tx, d, diffs, *_ = case(binary, tmp_path / "n", "51=26N3I64=", insert="GCA")
    assert _status(tx) == ("file", "cds_indel", "1", "0", "3")
    assert [k for k, _, _ in diffs] == ["transcript_insertion"]
    tx_d, d_d, diffs_d, *_ = case(binary, tmp_path / "d", "51=26D3I64=", insert="GCA")
    assert _status(tx_d) == ("file", "cds_indel", "2", "26", "3")
    assert sorted(k for k, _, _ in diffs_d) == ["transcript_deletion", "transcript_insertion"]
    ins = lambda p: [r for r in read_tsv(p / "out" / "transcript_differences.tsv")
                     if r["kind"] == "transcript_insertion"][0]
    keep = ("transcript_allele", "transcript_position", "residue")
    assert {k: ins(tmp_path / "n")[k] for k in keep} == {k: ins(tmp_path / "d")[k] for k in keep}
    # the domain row is the same with N and D (the genome-only bases were
    # never placed): only the false deletion differs
    assert {k: v for k, v in d.items() if k != "ambiguous_repeat"} == \
        {k: v for k, v in d_d.items() if k != "ambiguous_repeat"}


def test_renumbering_placement_follows_the_record(binary, tmp_path):
    """_mrna_to_genome (renumbering, residues past the CDS) uses the same
    sequence as the alignment: the first base of exon 2 is genome 87."""
    tx_row, d, diffs, out, fa, mrna = case(binary, tmp_path, "51=26N64=")
    queries, has_utr = fv.read_run(str(out), True)
    q = queries[0]
    rec = fv.Alignment("chrX", 10, 150, False, [("=", 51), ("N", 26), ("=", 64)], 115)
    genome = fv.Genome(str(fa))
    tx = fv.align_transcript(q, genome, "chrX", mrna, has_utr, rec)
    assert tx.source == "file" and tx.record_introns == frozenset({(61, 86)})
    t2g = fv._mrna_to_genome(q, genome, "chrX", tx, mrna)
    assert [t2g[i][0] for i in (49, 50, 51, 52)] == [59, 60, 87, 88]
