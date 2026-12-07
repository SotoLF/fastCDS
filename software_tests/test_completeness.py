"""completeness / incomplete_reason of `fastCDS validate` (diagnostic columns).

They describe the coordinates validate already reports and never change them:
unit tests on synthetic alignments, where the expected values follow from the
construction.
"""

from __future__ import annotations

import sys

import pytest

from conftest import REPO_ROOT, read_tsv, run_mapping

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
    assert r["coordinate_status"] == "no_coordinates"
    assert (r["completeness"], r["incomplete_reason"]) == ("unmapped", "gtf_incomplete")
    assert fv._bed12(query(2, 3), r["corrected_blocks"], "120,120,120") == ""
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
    assert r["coordinate_status"] == "no_coordinates"
    assert (r["completeness"], r["incomplete_reason"]) == ("unmapped", "bam_unaligned")
    # a partial result with coordinates keeps its status
    q = query(2, 4)
    q.rows = [fv.CdsRow(1000, 1017, 1, 18, True, 1003, 1011)]
    r = fv.adjust_domain(q, tx_with(bases_from(T, absent={6, 7, 8})), T, "chr1", PROT)
    assert r["corrected_blocks"] == [(1003, 1008)] and r["coordinate_status"] == "adjusted"


# --------------------------------------------------------------------------- #
# Renumbering a shifted CDS (check_numbering + an --alignments record)

def test_protein_positions_unique_or_ambiguous():
    utr_cds = "GGG" + "".join(CODONS)
    tx = fv.TxAlignment("aligned", "exons", [], 0, 20, 6, source="file")
    fv.check_numbering(query(1, 1), tx, utr_cds, PROT, fv.STANDARD_TABLE)
    assert (tx.numbering_ok, tx.protein_start) == (False, 3)
    # the whole protein encoded twice (3 frames searched): shifted, but no
    # single position to renumber from
    twice = "GGG" + "".join(CODONS) + "GC" + "".join(CODONS)
    assert fv._protein_starts(twice, PROT, fv.STANDARD_TABLE) == [3, 23]
    tx = fv.TxAlignment("aligned", "exons", [], 0, 20, 6, source="file")
    fv.check_numbering(query(1, 1), tx, twice, PROT, fv.STANDARD_TABLE)
    assert (tx.numbering_ok, tx.protein_start) == (False, None)
    tx.cds_bases = bases_from(twice)
    r = fv.adjust_domain(query(2, 3), tx, twice, "chr1", PROT)    # no t2g: v3 discard
    assert r["corrected_blocks"] == [] and r["coordinate_status"] == "no_coordinates"
    assert (r["completeness"], r["incomplete_reason"]) == ("unmapped", "gtf_incomplete")


def test_renumbered_window_uses_the_alignment_and_counts_unplaced_bases():
    utr_cds = "GGG" + "".join(CODONS)                  # protein starts at mRNA 3
    tx = fv.TxAlignment("aligned", "exons", [], 0, 20, 9, source="file")
    tx.numbering_ok, tx.protein_start = False, 3
    # mRNA 0-5 unplaced (soft clip), the rest at 2000.. (one intron after mRNA 11)
    tx.t2g = [(-1, "-")] * 6 + [(2000 + t - 6, utr_cds[t]) for t in range(6, 12)] \
        + [(3000 + t - 12, utr_cds[t]) for t in range(12, len(utr_cds))]
    q = query(1, 2)
    q.rows = [fv.CdsRow(2000, 2011, 1, 12, True, 2003, 2008)]     # map's, shifted
    r = fv.adjust_domain(q, tx, utr_cds, "chr1", PROT)
    assert r["original_blocks"] == [(2003, 2008)]
    assert r["corrected_blocks"] == [(2000, 2002)]                # residue 1 unplaced
    assert (r["completeness"], r["incomplete_reason"]) == ("partial", "bam_unaligned")
    assert r["absent_in_genome_nt"] == 3 and r["coordinate_status"] == "adjusted"
    r = fv.adjust_domain(query(3, 4), tx, utr_cds, "chr1", PROT)
    assert r["corrected_blocks"] == [(2003, 2005), (3000, 3002)]
    assert (r["completeness"], r["vs_protein"]) == ("complete", "ok")


@pytest.mark.parametrize("strand", ["+", "-"])
def test_shifted_cds_is_renumbered_through_the_alignment(binary, tmp_path, strand):
    """MOB2-like: the first 7 coding nt (and the 5'UTR) are not in the genome,
    so the annotated CDS starts mid-codon (frame 2) at real residue 3 and
    numbers every residue 2 too low. With an --alignments record (5' soft
    clip) and the protein, each residue is read at its place in the mRNA."""
    from test_validate import (CODONS as VCODONS, build, index, protein_fasta,
                               run_tx, transcript_fasta)
    real_cds = "ATG" + "".join(VCODONS[:19])            # 20 residues
    prot = fv.translate(real_cds)
    utr5, clip = "GGCCGGCCG", 7
    if strand == "+":
        cds = [(51, 70), (121, 153)]
        cigar, flag = "16S20M50N33M", 0
    else:
        cds = [(121, 140), (51, 83)]
        cigar, flag = "33M37N20M16S", 16
    gtf, fa = build(tmp_path, chrom="chrR", strand=strand, exons=cds, cds=cds,
                    cds_seq=real_cds[clip:], first_phase=2)
    mrna = utr5 + real_cds
    pos = [p for s, e in sorted(cds, reverse=(strand == "-"))
           for p in (range(s, e + 1) if strand == "+" else range(e, s - 1, -1))]

    def expected(a, b):          # genomic coordinates of real residues a..b
        return {pos[c - clip] for c in range(3 * (a - 1), 3 * b) if c >= clip}

    out = tmp_path / "out"
    run_mapping(binary, index(binary, gtf, tmp_path),
                "ENSPT\t1\t2\tR1\nENSPT\t3\t5\tR3\nENSPT\t6\t10\tR6\nENSPT\t14\t18\tR14\n", out)
    original = {r["input_id"]: r for r in read_tsv(out / "domain_mapping_summary.tsv")}
    rna = transcript_fasta(tmp_path, mrna)
    pep = protein_fasta(tmp_path, prot)
    sam = tmp_path / "alns.sam"
    seq = mrna if strand == "+" else fv.revcomp(mrna)
    sam.write_text(f"@HD\tVN:1.6\nENSTT.1\t{flag}\tchrR\t51\t60\t{cigar}\t*\t0\t0\t{seq}\t*\n")
    tx, adj = run_tx(out, fa, rna, "--proteins", pep, "--alignments", sam)
    assert tx[0]["alignment_source"] == "file"

    def coords(r):
        return set() if r["corrected_blocks"] == "NA" else {
            p for b in r["corrected_blocks"].split(",")
            for p in range(int(b.split("-")[0]), int(b.split("-")[1]) + 1)}

    for qid, (a, b) in {"R1": (1, 2), "R3": (3, 5), "R6": (6, 10), "R14": (14, 18)}.items():
        r = adj[qid]
        assert coords(r) == expected(a, b), qid
        assert r["original_blocks"] != r["corrected_blocks"], qid   # map's, kept
        assert original[qid]["map_completeness"] in ("complete", "partial")
    assert (adj["R1"]["coordinate_status"], adj["R1"]["validate_completeness"], adj["R1"]["validate_incomplete_reason"]) \
        == ("no_coordinates", "unmapped", "bam_unaligned")
    assert (adj["R3"]["coordinate_status"], adj["R3"]["validate_completeness"], adj["R3"]["validate_incomplete_reason"]) \
        == ("adjusted", "partial", "bam_unaligned")
    for qid in ("R6", "R14"):
        assert (adj[qid]["coordinate_status"], adj[qid]["validate_completeness"],
                adj[qid]["corrected_vs_protein"]) == ("adjusted", "complete", "ok")
        # map reads each residue 2 codons off the protein's: renumbered (BAM)
        assert (adj[qid]["map_displacement"], adj[qid]["map_offset_pattern"]) == (
            "codon_register", "-6")

    # validate's own alignment, without --alignments or as the fallback when
    # the file has no record of the transcript: not renumbered (v3 discard)
    nofile = tmp_path / "other.sam"
    nofile.write_text(f"@HD\tVN:1.6\nENSTX.1\t{flag}\tchrR\t51\t60\t{cigar}\t*\t0\t0\t{seq}\t*\n")
    for extra, source in (((), "internal"), (("--alignments", nofile), "internal:not_in_file")):
        tx, adj = run_tx(out, fa, rna, "--proteins", pep, *extra)
        assert tx[0]["alignment_source"] == source
        for qid in ("R3", "R6", "R14"):
            assert (adj[qid]["corrected_blocks"], adj[qid]["coordinate_status"],
                    adj[qid]["validate_completeness"], adj[qid]["validate_incomplete_reason"],
                    adj[qid]["corrected_vs_protein"]) \
                == ("NA", "no_coordinates", "unmapped", "unknown", "not_compared"), qid
            # no reliable renumbering without the record: not assessed
            assert (adj[qid]["map_displacement"], adj[qid]["map_offset_pattern"]) == ("NA", "NA")


# --------------------------------------------------------------------------- #
# corrected_vs_protein: not_compared when no residue can be compared

def rows_q(q, s, e):
    q.rows = [fv.CdsRow(1000, 1017, 1, 18, True, s, e)]        # map's coordinates
    return q


def test_vs_protein_complete_and_partial_with_comparable_residues():
    T = "".join(CODONS)
    q = rows_q(query(1, 6), 1000, 1017)
    r = fv.adjust_domain(q, tx_with(bases_from(T)), T, "chr1", PROT)
    assert (r["vs_protein"], r["completeness"], r["coordinate_status"]) == ("ok", "complete", "unchanged")
    # codon 3 not in the genome: residues 2 and 4 are compared and match
    q = rows_q(query(2, 4), 1003, 1011)
    r = fv.adjust_domain(q, tx_with(bases_from(T, absent={6, 7, 8})), T, "chr1", PROT)
    assert (r["vs_protein"], r["completeness"], r["coordinate_status"]) == ("ok", "partial", "adjusted")


def test_vs_protein_partial_without_comparable_residues_is_not_compared():
    # one base of every codon of residues 2-3 unplaced: coordinates move (4 of
    # 6 nt placed) but no residue can be compared
    T = "".join(CODONS)
    q = rows_q(query(2, 3), 1003, 1008)
    r = fv.adjust_domain(q, tx_with(bases_from(T, absent={4, 7})), T, "chr1", PROT)
    assert r["corrected_blocks"] and r["corrected_blocks"] != r["original_blocks"]
    assert (r["vs_protein"], r["completeness"], r["coordinate_status"]) == \
        ("not_compared", "partial", "adjusted")
    assert fv._bed_rgb(r["coordinate_status"], r["vs_protein"]) == "230,145,56"     # orange
    # without a reference protein: NA, and the correction keeps its status
    r = fv.adjust_domain(q, tx_with(bases_from(T, absent={4, 7})), T, "chr1", None)
    assert (r["vs_protein"], r["coordinate_status"]) == ("NA", "adjusted")


def test_vs_protein_unmoved_but_not_comparable_is_unverified():
    # coordinates unchanged, but the genome has N in every codon of the window
    T = "".join(CODONS)
    bases = [(1000 + t, t, "N" if t in (3, 6) else b) for t, b in enumerate(T)]
    q = rows_q(query(2, 3), 1003, 1008)
    r = fv.adjust_domain(q, tx_with(bases), T, "chr1", PROT)
    assert r["corrected_blocks"] == r["original_blocks"] == [(1003, 1008)]
    assert (r["vs_protein"], r["coordinate_status"]) == ("not_compared", "unchanged")
    r = fv.adjust_domain(q, tx_with(bases), T, "chr1", None)
    assert (r["vs_protein"], r["coordinate_status"], r["genome_nt_diffs"] > 0) == ("NA", "unchanged", True)


def test_vs_protein_without_coordinates():
    T = "".join(CODONS)
    q = rows_q(query(2, 3), 1003, 1008)
    r = fv.adjust_domain(q, tx_with(bases_from(T, absent=set(range(3, 9)))), T, "chr1", PROT)
    assert (r["corrected_blocks"], r["vs_protein"], r["coordinate_status"], r["completeness"]) == \
        ([], "not_compared", "no_coordinates", "unmapped")
    r = fv.adjust_domain(q, tx_with(bases_from(T, absent=set(range(3, 9)))), T, "chr1", None)
    assert (r["vs_protein"], r["coordinate_status"]) == ("NA", "no_coordinates")
    # shifted numbering that is not renumbered: no coordinate, not compared
    tx = tx_with(bases_from(T), numbering_ok=False)
    r = fv.adjust_domain(q, tx, T, "chr1", PROT)
    assert (r["corrected_blocks"], r["vs_protein"], r["coordinate_status"]) == ([], "not_compared", "no_coordinates")


def test_vs_protein_end_to_end_unmoved_domains_and_missing_transcript(binary, tmp_path):
    """No genome/mRNA difference in the CDS: map's coordinates stand and are
    checked too (formerly NA). Residue 1 of a frame-2 CDS is its partial
    codon (X): nothing to compare -> not_compared, unverified. A transcript
    missing from --transcripts: not_compared with a protein, NA without."""
    from test_validate import (CODONS as VCODONS, build, exon_seq, genome_seq, index,
                               protein_fasta, run_tx, transcript_fasta)
    cds_seq = "GA" + "".join(VCODONS[:19])
    exons, cds = [(51, 80), (121, 170)], [(52, 80), (121, 150)]
    gtf, fa = build(tmp_path, chrom="chrP", strand="+", exons=exons, cds=cds,
                    cds_seq=cds_seq, first_phase=2, tags=' tag "cds_start_NF";')
    out = tmp_path / "out"
    run_mapping(binary, index(binary, gtf, tmp_path), "ENSPT\t1\t1\tR1\nENSPT\t2\t4\tR2\n", out)
    rna = transcript_fasta(tmp_path, exon_seq(genome_seq(fa), exons))
    pep = protein_fasta(tmp_path, "X" + fv.translate("".join(VCODONS[:19])))
    tx, adj = run_tx(out, fa, rna, "--proteins", pep)
    assert tx[0]["genome_vs_mrna"] in ("identical", "utr_only")
    assert (adj["R2"]["corrected_vs_protein"], adj["R2"]["coordinate_status"]) == ("ok", "unchanged")
    assert (adj["R1"]["corrected_vs_protein"], adj["R1"]["coordinate_status"]) == ("not_compared", "unchanged")
    assert adj["R1"]["corrected_blocks"] == adj["R1"]["original_blocks"]
    tx, adj = run_tx(out, fa, rna)
    assert {r["corrected_vs_protein"] for r in adj.values()} == {"NA"}
    assert (adj["R1"]["coordinate_status"], adj["R2"]["coordinate_status"]) == ("unchanged", "unchanged")
    # the transcript is missing from the transcripts given
    queries, has_utr = fv.read_run(str(out))
    genome = fv.Genome(str(fa))
    prot = {"ENSPT": "X" + fv.translate("".join(VCODONS[:19]))}
    for proteins, want in ((prot, "not_compared"), (None, "NA")):
        _, dom, bed = fv.check_transcripts(queries, genome, {}, has_utr, None, proteins, None, 20)
        h = fv.ADJUSTED_HEADER
        rows = {d[0]: dict(zip(h, map(str, d))) for d in dom}
        assert (rows["R2"]["coordinate_status"], rows["R2"]["corrected_vs_protein"],
                rows["R2"]["corrected_blocks"], rows["R2"]["validate_incomplete_reason"]) == (
                    "no_coordinates", want, "NA", "no_transcript")
    # the run's contig is missing from the genome FASTA
    other = tmp_path / "other.fa"
    other.write_text(">chrZ\nACGT\n")
    _, dom, _ = fv.check_transcripts(queries, fv.Genome(str(other)), {"ENSTT": "ACGT"}, has_utr,
                                     None, prot, None, 20)
    r = dict(zip(fv.ADJUSTED_HEADER, map(str, dom[0])))
    assert (r["coordinate_status"], r["validate_completeness"], r["validate_incomplete_reason"]) == (
        "no_coordinates", "unmapped", "contig_not_in_genome")


def test_validate_reads_refused_rows_in_both_summary_formats():
    # current map: map_completeness / map_incomplete_reason
    assert fv.map_refused({"map_completeness": "unmapped",
                           "map_incomplete_reason": "domain_beyond_protein_length"})
    for c in ("complete", "partial", "structure_only"):
        assert not fv.map_refused({"map_completeness": c, "map_incomplete_reason": "-"})
    # runs written by fastCDS <= 2.4.0: status carries the refusal reason
    for st in ("protein_not_in_index", "no_CDS_for_protein",
               "domain_beyond_protein_length", "no_overlap"):
        assert fv.map_refused({"status": st})
    for st in ("ok", "partial", "ok_cds_mismatch", "partial_cds_mismatch", "structure_only"):
        assert not fv.map_refused({"status": st})


def test_unresolved_positions_and_aa_changes():
    """unresolved_aa_positions: residues with a base without genomic
    coordinate, or past the CDS; they are not listed as aa changes. An N in
    a sequence (coordinates known) stays a change, with X."""
    T = "".join(CODONS)                                         # M A K D C W
    q = rows_q(query(2, 6), 1003, 1017)
    r = fv.adjust_domain(q, tx_with(bases_from(T, absent={7, 13})), T, "chr1", PROT)
    assert (r["unresolved"], r["aa_changes"]) == ([3, 5], [])       # bases 7 (K) and 13 (C)
    assert fv._ranges(r["unresolved"]) == "3,5" and fv._ranges([]) == "NA"
    assert fv._ranges(range(1961, 1971)) == "1961-1970"
    # genome N at a placed base: sequence ambiguity, not a missing coordinate
    amb = [(p, t, "N" if t == 9 else b) for p, t, b in bases_from(T)]   # D: GAT -> NAT
    r = fv.adjust_domain(q, tx_with(amb), T, "chr1", PROT)
    assert (r["unresolved"], r["aa_changes"]) == ([], [(4, "D", "X")])
    # past the annotated CDS: the codons there are unresolved
    r = fv.adjust_domain(rows_q(query(5, 8), 1012, 1017), tx_with(bases_from(T)), T, "chr1", PROT[:6] + "GG")
    assert (r["unresolved"], r["completeness"]) == ([7, 8], "partial")
    # no genome/mRNA difference (map's coordinates): residue 1 of a frame-2 CDS
    q1 = query(1, 2, phase=2)
    q1.rows = [fv.CdsRow(1000, 1004, 1, 5, True, 1000, 1004)]     # 2 + 3 nt
    tx = fv.TxAlignment("identical", "exons", [], 0, 10, 0)
    r = fv.adjust_domain(q1, tx, T, "chr1", None)
    assert (r["unresolved"], r["completeness"]) == ([1], "partial")
