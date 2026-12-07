"""map_displacement / map_offset_pattern in adjusted_domains: where the codons
map reads sit relative to the codons the protein uses in the mRNA."""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))

import fastCDS.validate as fv  # noqa: E402
import test_validate as tv  # noqa: E402
from conftest import read_tsv, run_mapping  # noqa: E402

QUERIES = ("ENSPT\t2\t6\tBEFORE\nENSPT\t8\t12\tSPAN\nENSPT\t10\t10\tSPLIT\n"
           "ENSPT\t14\t18\tAFTER\n")


def indel_case(binary, tmp_path, strand, change):
    """One exon, CDS of 21 codons; the mRNA differs from the genome inside
    codon 10: `change` = bases the mRNA adds (G, GCA) or '-N' bases it lacks."""
    genome_cds = "ATG" + "".join(tv.CODONS[:20])
    at = 3 * 9 + 1
    if change.startswith("-"):
        n = int(change[1:])
        mrna_cds = genome_cds[:at] + genome_cds[at + n:]
    else:
        mrna_cds = genome_cds[:at] + change + genome_cds[at:]
    exons, cds = [(10, 120)], [(20, 20 + len(genome_cds) - 1)]
    gtf, fa = tv.build(tmp_path, chrom="chrD", strand=strand, exons=exons, cds=cds,
                       cds_seq=genome_cds)
    ex = tv.genome_seq(fa)[9:120]
    if strand == "-":
        ex = fv.revcomp(ex)
    utr5 = 10 if strand == "+" else 120 - (20 + len(genome_cds) - 1)
    mrna = (ex[:utr5 + at] + mrna_cds[at:at + (len(change) if not change.startswith("-") else 0)]
            + ex[utr5 + at + (int(change[1:]) if change.startswith("-") else 0):])
    out = tmp_path / "out"
    run_mapping(binary, tv.index(binary, gtf, tmp_path), QUERIES, out)
    pep = tv.protein_fasta(tmp_path, fv.translate(mrna_cds)[:21])
    _, adj = tv.run_tx(out, fa, tv.transcript_fasta(tmp_path, mrna), "--proteins", pep)
    return {k: (r["map_displacement"], r["map_offset_pattern"]) for k, r in adj.items()}


@pytest.mark.parametrize("strand", ["+", "-"])
@pytest.mark.parametrize("change,after,span", [
    ("G", ("frame", "-1"), ("frame", "0>split>-1")),                 # 1 nt only in the mRNA
    ("GCA", ("codon_register", "-3"), ("codon_register", "0>split>-3")),   # in-frame
    ("-1", ("frame", "1"), None),                                     # 1 nt only in the genome
])
def test_offsets_both_strands(binary, tmp_path, strand, change, after, span):
    got = indel_case(binary, tmp_path, strand, change)
    assert got["BEFORE"] == ("none", "0")
    assert got["AFTER"] == after
    if span:
        assert got["SPAN"] == span
        assert got["SPLIT"] == ("split_codon", "split")      # only the codon with the indel


def test_class_rules():
    """Residue marks and classes on a hand-made model (no alignment)."""
    q = fv.Query("D", "P", "T", "G", "chr1", "+", 1, 4, 0)
    t_map = list(range(12))

    def model(prot):         # prot: protein base i -> mRNA index (or None)
        return {"t_map": t_map, "lead": 0, "prot": [prot(i) for i in range(12)]}

    assert fv.map_displacement(q, model(lambda i: i)) == ("none", "0")
    # a base without counterpart: no evidence there -> unresolved, never none
    assert fv.map_displacement(q, model(lambda i: None if i == 4 else i)) == (
        "unresolved", "0>?>0")
    assert fv.map_displacement(q, model(lambda i: None)) == ("unresolved", "?")
    # evidence elsewhere still counts
    assert fv.map_displacement(q, model(lambda i: None if i < 3 else i + 3)) == (
        "codon_register", "?>3")
    assert fv.map_displacement(q, model(lambda i: i + (1 if i == 7 else 0))) == (
        "split_codon", "0>split>0")
    assert fv.map_displacement(q, None) == ("NA", "NA")
    # partial first codon (lead 1): residue 1 is not projected by map (x)
    q2 = fv.Query("D", "P", "T", "G", "chr1", "+", 1, 3, 2)
    m = {"t_map": list(range(8)), "lead": 1, "prot": [None] + list(range(8))}
    assert fv.map_displacement(q2, m) == ("none", "x>0")
    # past the annotated CDS: x, and nothing projected -> unresolved
    q3 = fv.Query("D", "P", "T", "G", "chr1", "+", 5, 6, 0)
    assert fv.map_displacement(q3, model(lambda i: i)) == ("unresolved", "x")


def test_programmed_frameshifts_give_no_displacement(tmp_path):
    """-1 (PEG10-like, the slippery base read twice) and +1 (a base skipped)
    follow the annotated path on both sides: offset 0."""
    S = "CCCCC" + "ATGGCTGGGAAACTCCCCGGCTAAGG" + "CCCCC"
    fa = tmp_path / "genome.fa"
    fa.write_text(f">chrF\n{S}\n")
    q = fv.Query("D", "NP_1", "NM_1", "TST", "chrF", "+", 2, 6, 0,
                 rows=[fv.CdsRow(6, 15, 1, 10, True, 9, 15),
                       fv.CdsRow(15, 31, 11, 27, True, 15, 23)],
                 exons=[(1, 5, "five_prime_UTR"), (6, 15, "CDS"), (15, 31, "CDS"),
                        (32, 36, "three_prime_UTR")])
    T = S + "A" * 10
    tx = fv.align_transcript(q, fv.Genome(str(fa)), "chrF", T, True)
    assert fv.map_displacement(q, fv.offset_model(q, tx, T)) == ("none", "0")


def test_plus1_programmed_frameshift_end_to_end(binary, tmp_path):
    cds_seq = "ATG" + "".join(tv.CODONS[:16])
    exons = [(10, 80)]
    gtf, fa = tv.build(tmp_path, chrom="chrF", strand="+", exons=exons,
                       cds=[(20, 40), (42, 71)], cds_seq=cds_seq)
    rna = tv.transcript_fasta(tmp_path, tv.exon_seq(tv.genome_seq(fa), exons) + "A" * 15)
    out = tmp_path / "out"
    run_mapping(binary, tv.index(binary, gtf, tmp_path), "ENSPT\t5\t12\tD\n", out)
    _, adj = tv.run_tx(out, fa, rna, "--proteins", tv.protein_fasta(tmp_path, fv.translate(cds_seq)))
    assert (adj["D"]["map_displacement"], adj["D"]["map_offset_pattern"]) == ("none", "0")


def test_copies_carry_the_columns(binary, tmp_path):
    out, fa, rna, pep, _ = tv.copies_case(binary, tmp_path)
    fv.main(["--results", str(out), "--genome", str(fa), "--transcripts", str(rna),
             "--proteins", str(pep)])
    run = {r["input_id"]: r for r in read_tsv(out / "adjusted_domains.tsv")}
    copy = read_tsv(out / "adjusted_domains_copies.tsv")[0]
    assert (run["D"]["map_displacement"], run["D"]["map_offset_pattern"]) == ("none", "0")
    assert (copy["chrom"], copy["map_displacement"], copy["map_offset_pattern"]) == (
        "chrP", "none", "0")
