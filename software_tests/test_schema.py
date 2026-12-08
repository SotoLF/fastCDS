"""Schema / coordinate-convention sanity checks. No golden files — these
verify documented invariants directly."""

from __future__ import annotations

import csv
import json

from conftest import run_mapping

EXPECTED_FILES_OUTPUT_ALL = [
    # TSVs (4)
    "domain_mapping_summary.tsv",
    "isoform_structure.tsv",
    "domain_cds_segments.tsv",
    "domain_introns.tsv",
    "domain_span_with_introns.tsv",
    # BEDs (4 companion, 2 of them BED12, + domain_blocks.bed)
    "domain_cds_segments.bed",
    "domain_introns.bed",
    "domain_span_with_introns.bed",
    "isoform_structure.bed",
    "domain_blocks.bed",
    # Metadata
    "run_metadata.json",
]


def test_output_files_exist(binary, with_tags_index, tmp_path):
    """`--output all` writes every documented file (5 TSV + 5 BED + 1 JSON)."""
    run_mapping(binary, with_tags_index,
                "ENSP1\t1\t10\tSCHEMA\n",
                tmp_path)
    missing = [name for name in EXPECTED_FILES_OUTPUT_ALL
               if not (tmp_path / name).exists()]
    assert not missing, f"missing files under --output all: {missing}"

    meta = json.loads((tmp_path / "run_metadata.json").read_text())
    assert meta["tool"] == "fastCDS"
    assert meta["output_kind"] == "all"
    assert meta["query_counts"]["total"] == 1
    assert meta["query_counts"]["mapped"] == 1


def test_run_metadata_every_output(binary, with_tags_index, synthetic_gtfs, tmp_path):
    """run_metadata.json is written by every --output (and --batch-size): what
    was loaded (absolute path, kind, size, the index's format; null for a GTF)
    and whether domain_blocks.bed was written."""
    import os
    import shutil
    import subprocess
    bed = tmp_path / "q.bed"
    bed.write_text("ENSP1\t1\t10\tM\n")
    # a relative path with a quote and a backslash: escaped, made absolute
    odd = tmp_path / 'we"ird\\x.idx'
    shutil.copy(with_tags_index, odd)
    cases = [("coding", [], "index"), ("introns", ["--batch-size", "1"], "index"),
             ("span", ["--bed12"], "index"), ("isoform", [], "gtf"), ("all", [], "index")]
    for kind, extra, src in cases:
        out = tmp_path / f"o_{kind}"
        ann = ["--index", odd.name] if src == "index" else ["--gtf", str(synthetic_gtfs["with_tags"])]
        subprocess.run([str(binary), "map", *ann, "--bed", str(bed), "--out-dir", str(out),
                        "--output", kind, *extra], cwd=tmp_path, check=True, capture_output=True)
        meta = json.loads((out / "run_metadata.json").read_text())
        assert (meta["command"], meta["output_kind"]) == ("map", kind)
        assert meta["bed12"] == (kind == "all" or "--bed12" in extra)
        assert meta["bed12"] == (out / "domain_blocks.bed").exists()
        path = odd if src == "index" else synthetic_gtfs["with_tags"]
        assert meta["annotation_source"] == os.path.abspath(path)
        assert meta["annotation_kind"] == src
        assert meta["annotation_size_bytes"] == os.path.getsize(path)
        assert meta["index_format_version"] == (5 if src == "index" else None)
        assert meta["query_counts"]["mapped"] == 1


def test_coordinate_conventions(binary, with_tags_index, tmp_path):
    """BED is 0-based half-open; TSV is 1-based inclusive. For the same CDS slice
    both representations must agree: bed.start == tsv.start - 1, bed.end == tsv.end,
    and length is the same in both."""
    # ENSP1 aa 1..10 is exactly CDS_1 on chrA: genomic 120..149 (TSV), length 30.
    run_mapping(binary, with_tags_index,
                "ENSP1\t1\t10\tCOORDS\n",
                tmp_path)

    # TSV side — read the single coding_overlap row.
    with open(tmp_path / "domain_cds_segments.tsv") as f:
        cds_rows = [r for r in csv.DictReader(f, delimiter="\t")
                    if r["overlaps_domain"] == "coding_overlap"]
    assert len(cds_rows) == 1
    tsv_start = int(cds_rows[0]["feature_genomic_start"])
    tsv_end = int(cds_rows[0]["feature_genomic_end"])
    tsv_length = tsv_end - tsv_start + 1

    # BED side — the companion bed should have exactly one row for this query.
    bed_rows = [line.rstrip("\n").split("\t")
                for line in (tmp_path / "domain_cds_segments.bed").read_text().splitlines()
                if line and not line.startswith("#")]
    assert len(bed_rows) == 1
    bed_start = int(bed_rows[0][1])  # 0-based inclusive
    bed_end = int(bed_rows[0][2])    # 0-based exclusive
    bed_length = bed_end - bed_start

    assert bed_start == tsv_start - 1, "BED start should be TSV start − 1"
    assert bed_end == tsv_end, "BED end (exclusive) should equal TSV end (inclusive)"
    assert bed_length == tsv_length, "length must be identical in both conventions"


FILES_BY_OUTPUT = {
    "coding": {"domain_cds_segments.tsv", "domain_cds_segments.bed"},
    "introns": {"domain_introns.tsv", "domain_introns.bed"},
    "span": {"domain_span_with_introns.tsv", "domain_span_with_introns.bed"},
    "isoform": {"isoform_structure.tsv", "isoform_structure.bed"},
}


def test_every_output_has_a_tsv_and_a_bed(binary, with_tags_index, tmp_path):
    """Each --output writes its TSV and its BED, the summary and the metadata,
    and nothing else (unmapped_domains.tsv only on a refusal); all = the union
    + domain_blocks.bed."""
    from conftest import BED1
    base = {"domain_mapping_summary.tsv", "run_metadata.json", "queries.bed"}
    for kind, files in FILES_BY_OUTPUT.items():
        out = tmp_path / kind
        run_mapping(binary, with_tags_index, "ENSP1\t1\t10\tA\n", out, output_kind=kind)
        assert {p.name for p in out.iterdir()} == base | files, kind
    out = tmp_path / "all"
    run_mapping(binary, with_tags_index, BED1, out)
    names = {p.name for p in out.iterdir()}
    assert set().union(*FILES_BY_OUTPUT.values()) | {"domain_blocks.bed"} <= names


def _rows(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def test_span_tsv_matches_its_bed_and_the_summary(binary, with_tags_index, tmp_path):
    """domain_span_with_introns.tsv: the BED rows, 1-based, with the query's
    identity and requested range; the span is the summary's mapped range."""
    from conftest import BED1
    run_mapping(binary, with_tags_index, BED1 + "ENSP2\n", tmp_path, output_kind="span")
    tsv = _rows(tmp_path / "domain_span_with_introns.tsv")
    assert list(tsv[0]) == ["input_id", "protein_id", "transcript_id", "gene_id", "gene_name",
                            "chrom", "strand", "aa_start", "aa_end",
                            "span_genomic_start", "span_genomic_end"]
    bed = [l.split("\t") for l in (tmp_path / "domain_span_with_introns.bed").read_text().splitlines()]
    assert len(tsv) == len(bed) > 0
    for t, b in zip(tsv, bed):
        assert (t["chrom"], int(t["span_genomic_start"]) - 1, int(t["span_genomic_end"]), t["strand"]) \
            == (b[0], int(b[1]), int(b[2]), b[5])
    summ = {(r["input_id"], r["aa_start"]): r for r in _rows(tmp_path / "domain_mapping_summary.tsv")}
    for t in tsv:
        s = summ[(t["input_id"], t["aa_start"])]
        assert (t["span_genomic_start"], t["span_genomic_end"]) == (s["mapped_genomic_start"],
                                                                  s["mapped_genomic_end"])
        assert (t["protein_id"], t["transcript_id"], t["aa_end"]) == (s["protein_id"],
                                                                     s["transcript_id"], s["aa_end"])


def test_isoform_bed_is_the_transcript(binary, with_tags_index, tmp_path):
    """isoform_structure.bed: one BED12 row per mapped query (structure-only
    included) whose blocks are the exonic rows of isoform_structure.tsv,
    joined, and whose thick part is the CDS."""
    from conftest import BED1
    run_mapping(binary, with_tags_index, BED1 + "ENSP2\n", tmp_path, output_kind="isoform")
    summ = _rows(tmp_path / "domain_mapping_summary.tsv")
    mapped = [r for r in summ if r["map_completeness"] != "unmapped"]
    bed = [l.split("\t") for l in (tmp_path / "isoform_structure.bed").read_text().splitlines()]
    assert len(bed) == len(mapped)
    assert any(b[3].endswith("_no_domain") for b in bed)
    iso = _rows(tmp_path / "isoform_structure.tsv")
    for b, q in zip(bed, mapped):
        rows = [r for r in iso if r["input_id"] == q["input_id"]
                and r["protein_id"] == q["protein_id"]]
        exonic = sorted((int(r["feature_genomic_start"]), int(r["feature_genomic_end"]))
                        for r in rows if r["feature_type"] != "intron")
        joined = []
        for s_, e in exonic:
            if joined and s_ <= joined[-1][1] + 1:
                joined[-1][1] = max(joined[-1][1], e)
            else:
                joined.append([s_, e])
        start = int(b[1])
        assert (b[0], start, int(b[2]), b[5]) == (q["chrom"], joined[0][0] - 1, joined[-1][1], q["strand"])
        assert int(b[9]) == len(joined)
        sizes = [int(x) for x in b[10].rstrip(",").split(",")]
        starts = [int(x) for x in b[11].rstrip(",").split(",")]
        assert [[start + o + 1, start + o + n] for o, n in zip(starts, sizes)] == joined
        cds = [(int(r["feature_genomic_start"]), int(r["feature_genomic_end"]))
               for r in rows if r["feature_type"] == "CDS"]
        assert (int(b[6]), int(b[7])) == (min(c[0] for c in cds) - 1, max(c[1] for c in cds))
