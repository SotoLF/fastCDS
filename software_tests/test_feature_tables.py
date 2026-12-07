"""The three feature TSVs (v9 layout): 25 columns, whole transcript, and the
readers (plot, interactive HTML, Python API) work on both this layout and the
35-column one written before v9."""

from __future__ import annotations

import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))

import fastCDS  # noqa: E402
import importlib
fcplot = importlib.import_module("fastCDS.plot")
from fastCDS._interactive_html import _segments_to_payload, render_interactive_html

from conftest import read_tsv, run_mapping, summary_by_id

HEADER = ["input_id", "protein_id", "transcript_id", "gene_id", "gene_name", "chrom", "strand",
          "is_mane_select", "is_ensembl_canonical",
          "feature_type", "feature_id", "feature_part", "gtf_exon_number",
          "feature_genomic_start", "feature_genomic_end", "feature_length_nt",
          "feature_order_genomic", "feature_order_transcript",
          "cds_nt_start", "cds_nt_end", "aa_start_encoded", "aa_end_encoded",
          "overlaps_domain", "fraction_of_domain_in_cds_segment", "fraction_of_cds_segment_in_domain",
          "plot_group"]
FILES = ("isoform_structure.tsv", "domain_cds_segments.tsv", "domain_introns.tsv")
# ENSP1: CDS 120-149 | 200-250 | 300-350 (+), 44 aa, 3 exons.
QUERIES = ("ENSP1\t1\t20\tLAB\n"          # across the first intron, complete
           "ENSP1\t5\t15\n"               # no BED column 4 -> input_id ENSP1:5-15
           "ENSP1\t40\t50\tPART\n"        # runs past the 44-aa CDS -> partial
           "ENSP1\t0\t0\tSO_LAB\n"        # structure only, labelled
           "ENSP1\n")                     # structure only, no label -> input_id ENSP1


def _run(binary, idx, tmp_path):
    out = tmp_path / "out"
    run_mapping(binary, idx, QUERIES, out)
    return out


def test_header_and_whole_transcript(binary, with_tags_index, tmp_path):
    out = _run(binary, with_tags_index, tmp_path)
    for f in FILES:
        assert open(out / f).readline().rstrip("\n").split("\t") == HEADER, f
    iso, cds, intr = (read_tsv(out / f) for f in FILES)
    assert cds == [r for r in iso if r["feature_type"] == "CDS"]
    assert intr == [r for r in iso if r["feature_type"] == "intron"]
    ids = {r["input_id"] for r in iso}
    assert ids == {"LAB", "ENSP1:5-15", "PART", "SO_LAB", "ENSP1"}
    for q in ids:   # every CDS segment and intron of the transcript, not only the domain's
        assert {r["feature_id"] for r in cds if r["input_id"] == q} == {"CDS_1", "CDS_2", "CDS_3"}
        assert len([r for r in intr if r["input_id"] == q]) == 2
    assert {r["overlaps_domain"] for r in cds if r["input_id"] == "LAB"} == {"coding_overlap", "no"}


def test_fraction_partial_and_structure_only(binary, with_tags_index, tmp_path):
    out = _run(binary, with_tags_index, tmp_path)
    s = summary_by_id(out)
    iso = read_tsv(out / "isoform_structure.tsv")
    for q in ("LAB", "ENSP1:5-15", "PART"):
        rows = [r for r in iso if r["input_id"] == q]
        cod = [r for r in rows if r["overlaps_domain"] == "coding_overlap"]
        assert all(r["fraction_of_domain_in_cds_segment"] == "NA" for r in rows if r not in cod)
        total = sum(float(r["fraction_of_domain_in_cds_segment"]) for r in cod)
        want = int(s[q]["mapped_length_nt"]) / int(s[q]["requested_length_nt"])
        assert abs(total - want) < 1e-3, q
        seg_nt = {}
        for r in rows:
            if r["feature_type"] == "CDS":
                seg_nt[r["feature_id"]] = seg_nt.get(r["feature_id"], 0) + int(r["feature_length_nt"])
        for r in rows:
            if r not in cod:
                assert r["fraction_of_cds_segment_in_domain"] == "NA"
        for r in cod:   # the row lies wholly in the domain
            n = int(r["feature_length_nt"])
            assert abs(float(r["fraction_of_domain_in_cds_segment"]) - n / int(s[q]["requested_length_nt"])) < 1e-4
            assert abs(float(r["fraction_of_cds_segment_in_domain"]) - n / seg_nt[r["feature_id"]]) < 1e-4
    assert s["PART"]["map_completeness"] == "partial" and s["LAB"]["map_completeness"] == "complete"
    # LAB (aa 1-20, 60 nt): all of CDS_1 (30 nt) and 30 of the 51 nt of CDS_2, which is split
    lab = {(r["feature_id"], r["feature_part"]): (r["overlaps_domain"], r["fraction_of_domain_in_cds_segment"],
                                                  r["fraction_of_cds_segment_in_domain"])
           for r in iso if r["input_id"] == "LAB" and r["feature_type"] == "CDS"}
    assert lab == {("CDS_1", "1"): ("coding_overlap", "0.5000", "1.0000"),
                   ("CDS_2", "1"): ("coding_overlap", "0.5000", "0.5882"),
                   ("CDS_2", "2"): ("no", "NA", "NA"),
                   ("CDS_3", "1"): ("no", "NA", "NA")}
    assert {r["fraction_of_cds_segment_in_domain"] for r in iso
            if r["feature_type"] in ("intron", "gap", "five_prime_UTR", "three_prime_UTR")} == {"NA"}
    for q in ("SO_LAB", "ENSP1"):
        rows = [r for r in iso if r["input_id"] == q]
        assert {r["overlaps_domain"] for r in rows} == {"NA"}
        assert {r["fraction_of_domain_in_cds_segment"] for r in rows} == {"NA"}
        assert {r["fraction_of_cds_segment_in_domain"] for r in rows} == {"NA"}
    # cds flags stay in the summary only
    assert s["LAB"]["cds_length_mismatch"] in ("true", "false") and "cds_nt_remainder" in s["LAB"]


def _to_old_layout(rows):
    """The pre-v9 35-column rows of the same run (domain_id = label or NA)."""
    old = []
    for r in rows:
        label = {"LAB": "LAB", "PART": "PART", "SO_LAB": "SO_LAB"}.get(r["input_id"], "NA")
        cod = r["overlaps_domain"] == "coding_overlap"
        o = {k: r[k] for k in ("input_id", "gene_id", "gene_name", "transcript_id", "protein_id")}
        o["domain_id"] = label
        o.update(is_mane_select=r["is_mane_select"], is_ensembl_canonical=r["is_ensembl_canonical"],
                 cds_length_mismatch="false", cds_nt_remainder="0", chrom=r["chrom"], strand=r["strand"])
        for k in ("feature_type", "feature_id", "feature_part"):
            o[k] = r[k]
        o["exon_number"] = r["gtf_exon_number"]
        for k in HEADER[13:23]:   # coordinates .. overlaps_domain
            o[k] = r[k]
        for a, b in (("genomic_start", "feature_genomic_start"), ("genomic_end", "feature_genomic_end"),
                     ("cds_nt_start", "cds_nt_start"), ("cds_nt_end", "cds_nt_end"),
                     ("aa_start", "aa_start_encoded"), ("aa_end", "aa_end_encoded")):
            o[f"domain_overlap_{a}"] = r[b] if cod else "NA"
        o["domain_overlap_fraction_of_feature"] = "1.0000" if cod else "NA"
        o["domain_overlap_fraction_of_domain"] = r["fraction_of_domain_in_cds_segment"]   # no segment fraction
        o["plot_group"] = r["plot_group"]
        old.append(o)
    return old


def test_plot_and_html_read_both_layouts(binary, with_tags_index, tmp_path):
    out = _run(binary, with_tags_index, tmp_path)
    new_path = out / "isoform_structure.tsv"
    old_path = tmp_path / "old_isoform_structure.tsv"
    old = _to_old_layout(read_tsv(new_path))
    with open(old_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(old[0]), delimiter="\t", lineterminator="\n")
        w.writeheader(); w.writerows(old)
    assert len(old[0]) == 35
    new, prev = fcplot.load_isoform_tsv(str(new_path)), fcplot.load_isoform_tsv(str(old_path))
    labels = {q: segs[0].domain_id for q, segs in new.items()}
    # the label shown as domain=...: BED column 4, else input_id unless it is the bare id
    assert labels == {"LAB": "LAB", "ENSP1:5-15": "ENSP1:5-15", "PART": "PART",
                      "SO_LAB": "SO_LAB", "ENSP1": ""}
    for q in new:
        a, b = _segments_to_payload(new[q]), _segments_to_payload(prev[q])
        if q == "ENSP1:5-15":   # old layout: no label (domain_id NA); new: input_id
            assert b["domainId"] == "" and a["domainId"] == "ENSP1:5-15"
            a["domainId"] = b["domainId"] = ""
            for d in a["domains"] + b["domains"]:
                d["source"] = None
        assert a == b, q
    import pandas as pd   # DataFrame path: same labels
    df_labels = {q: s[0].domain_id for q, s in fcplot._segments_from_dataframe(
        pd.read_csv(new_path, sep="\t", keep_default_na=True)).items()}
    assert df_labels == labels
    html = tmp_path / "lab.html"
    render_interactive_html(str(new_path), str(html), input_id="LAB")
    assert html.stat().st_size > 0 and "LAB" in html.read_text()


def test_python_api_reads_both_layouts(binary, with_tags_index, tmp_path):
    out = _run(binary, with_tags_index, tmp_path)
    res = fastCDS.read_results_dir(str(out))
    iso = res.isoform
    assert list(iso.columns) == HEADER
    assert str(iso["fraction_of_domain_in_cds_segment"].dtype).startswith("float")
    assert str(iso["fraction_of_cds_segment_in_domain"].dtype).startswith("float")
    assert "int" in str(iso["gtf_exon_number"].dtype).lower()
    old = _to_old_layout(read_tsv(out / "isoform_structure.tsv"))
    with open(out / "isoform_structure.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(old[0]), delimiter="\t", lineterminator="\n")
        w.writeheader(); w.writerows(old)
    prev = fastCDS.read_results_dir(str(out)).isoform
    assert "domain_id" in prev.columns and len(prev) == len(iso)
    assert str(prev["domain_overlap_fraction_of_domain"].dtype).startswith("float")
