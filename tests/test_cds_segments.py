"""is_single_cds_segment / fraction_domain_in_largest_cds_segment describe CDS
segments (CDS lines of the GTF), not exons: an annotation that splits an exon
around a transcript/genome indel gives two segments. The fraction is over
requested_length_nt, so a partial range stays below 1. Every space between
exon lines is an intron, whatever its length (v14: no gap rows, no
--short-intron-nt, no n_transcript_gaps)."""

from __future__ import annotations

import subprocess

from conftest import run_mapping, summary_by_id


# + strand, 60-nt CDS segments: seg1 1001-1060 | 2-nt intron (an indel the GTF
# models by splitting the exon) | seg2
# 1063-1122 | 100-nt intron | seg3 1223-1282. 180 nt = 60 aa.
def gtf_text():
    a = 'gene_id "GS"; transcript_id "NM_000010.1"; gene "GS";'
    rows = []
    for n, (s, e) in enumerate([(1001, 1060), (1063, 1122), (1223, 1282)], 1):
        rows.append(f'chr1\tRefSeq\texon\t{s}\t{e}\t.\t+\t.\t{a} exon_number "{n}";')
        rows.append(f'chr1\tRefSeq\tCDS\t{s}\t{e}\t.\t+\t0\t{a} protein_id "NP_000010.1"; exon_number "{n}";')
    return "\n".join(rows) + "\n"


QUERIES = ("NP_000010.1\t1\t10\tONE\n"          # seg1 only
           "NP_000010.1\t11\t30\tGAP_EVEN\n"    # 30 nt seg1 + 30 nt seg2, across the 2 nt
           "NP_000010.1\t16\t30\tGAP_ASYM\n"    # 15 nt seg1 + 30 nt seg2
           "NP_000010.1\t31\t50\tINTRON\n"      # 30 nt seg2 + 30 nt seg3, across the intron
           "NP_000010.1\t55\t64\tPARTIAL\n")    # 18 of 30 nt, past the CDS end


def _index(binary, tmp_path):
    gtf = tmp_path / "seg.gtf"
    gtf.write_text(gtf_text())
    idx = tmp_path / "seg.idx"
    subprocess.run([str(binary), "index", "--gtf", str(gtf), "--out", str(idx)],
                   check=True, capture_output=True, text=True)
    return idx


def _arch(r):
    return (r["n_coding_segments"], r["is_single_cds_segment"],
            round(float(r["fraction_domain_in_largest_cds_segment"]), 4),
            r["n_introns_spanned"], r["spanned_intron_nt"])


def test_segment_metrics_and_requested_denominator(binary, tmp_path):
    run_mapping(binary, _index(binary, tmp_path), QUERIES, tmp_path)
    s = summary_by_id(tmp_path)
    assert "is_single_exon_domain" not in s["ONE"]
    assert "fraction_domain_in_largest_exon" not in s["ONE"]
    assert _arch(s["ONE"]) == ("1", "true", 1.0, "0", "0")
    assert _arch(s["GAP_EVEN"]) == ("2", "false", 0.5, "1", "2")      # the 2 nt are an intron
    assert _arch(s["GAP_ASYM"]) == ("2", "false", round(30 / 45, 4), "1", "2")
    assert _arch(s["INTRON"]) == ("2", "false", 0.5, "1", "100")
    p = s["PARTIAL"]
    assert (p["map_completeness"], p["requested_length_nt"], p["mapped_length_nt"]) == ("partial", "30", "18")
    assert _arch(p) == ("1", "true", 0.6, "0", "0")                    # 18 / requested 30
    assert "n_transcript_gaps" not in s["ONE"]


def test_no_threshold_option(binary, tmp_path):
    """--short-intron-nt is gone; the 2-nt space is an intron row, in
    domain_introns.tsv / .bed, numbered with the other introns."""
    idx = _index(binary, tmp_path)
    bed = tmp_path / "q.bed"
    bed.write_text(QUERIES)
    proc = subprocess.run([str(binary), "map", "--index", str(idx), "--bed", str(bed),
                           "--out-dir", str(tmp_path / "x"), "--short-intron-nt", "0"],
                          capture_output=True, text=True)
    assert proc.returncode != 0 and "short-intron-nt" in proc.stderr
    run_mapping(binary, idx, QUERIES, tmp_path)
    from conftest import read_tsv
    iso = [r for r in read_tsv(tmp_path / "isoform_structure.tsv") if r["input_id"] == "GAP_EVEN"]
    assert [(r["feature_type"], r["feature_id"], r["feature_length_nt"], r["plot_group"])
            for r in iso if r["feature_type"] not in ("CDS",)] == [
        ("intron", "intron_1", "2", "intron_domain_span"), ("intron", "intron_2", "100", "intron")]
    assert [r["feature_length_nt"] for r in read_tsv(tmp_path / "domain_introns.tsv")
            if r["input_id"] == "GAP_EVEN"] == ["2", "100"]
    assert [l.split("\t")[1:3] for l in (tmp_path / "domain_introns.bed").read_text().splitlines()
            if "GAP_EVEN" in l] == [["1060", "1062"]]
