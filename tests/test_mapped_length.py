"""mapped_length_nt: nt of the requested range projected onto the annotated
CDS, taken from map's own clamped bounds. Equal to requested_length_nt exactly
when map_completeness is complete; 0 for refused queries, NA without a range;
equal to the summed coding_overlap lengths; with a programmed -1 frameshift
(two CDS pieces sharing a base) counted in CDS nt, so the shared base counts
twice. Complete / partial windows over both strands, all phases and split
codons are covered by test_fully_mapped.py."""

from __future__ import annotations

import subprocess

from conftest import read_tsv, summary_by_id


def run_gtf(binary, tmp_path, gtf_text, bed):
    gtf = tmp_path / "t.gtf"
    gtf.write_text(gtf_text)
    out = tmp_path / "out"
    out.mkdir()
    (out / "q.bed").write_text(bed)
    subprocess.run([str(binary), "map", "--gtf", str(gtf), "--bed", str(out / "q.bed"),
                    "--out-dir", str(out)], check=True, capture_output=True, text=True)
    return out


def seg_nt(out, qid):
    return sum(int(r["feature_genomic_end"]) - int(r["feature_genomic_start"]) + 1
               for r in read_tsv(out / "domain_cds_segments.tsv")
               if r["input_id"] == qid and r["overlaps_domain"] == "coding_overlap")


def test_mapped_length_by_outcome(binary, tmp_path):
    a = 'gene_id "G"; transcript_id "T1"; gene_name "G";'
    gtf = (f"chrM\tt\texon\t100\t189\t.\t+\t.\t{a}\n"
           f"chrM\tt\texon\t300\t389\t.\t+\t.\t{a}\n"
           f'chrM\tt\tCDS\t100\t189\t.\t+\t0\t{a} protein_id "P1";\n'
           f'chrM\tt\tCDS\t300\t389\t.\t+\t0\t{a} protein_id "P1";\n')     # 60 aa
    out = run_gtf(binary, tmp_path, gtf,
                  "P1\t1\t10\tFULL\nP1\t25\t35\tTWO_EXONS\nP1\t55\t64\tPAST_END\n"
                  "P1\t61\t70\tBEYOND\nPX\t1\t10\tNOT_FOUND\nP1\n")   # protein id only: structure_only
    s = summary_by_id(out)
    want = {"FULL": ("complete", "30", "30"), "TWO_EXONS": ("complete", "33", "33"),
            "PAST_END": ("partial", "30", "18"), "BEYOND": ("unmapped", "30", "0"),
            "NOT_FOUND": ("unmapped", "30", "0"), "P1": ("structure_only", "NA", "NA")}
    for q, (c, req, mapped) in want.items():
        r = s[q]
        assert (r["map_completeness"], r["requested_length_nt"], r["mapped_length_nt"]) == (c, req, mapped), q
        if c in ("complete", "partial"):
            assert seg_nt(out, q) == int(mapped), q
            assert (r["mapped_length_nt"] == r["requested_length_nt"]) == (c == "complete"), q


def test_mapped_length_with_programmed_frameshift(binary, tmp_path):
    """-1 frameshift (PEG10-like): CDS pieces 100-120 and 120-158 share base
    120, read twice by the ribosome. A window over it counts that base twice in
    CDS nt; its genomic positions have one base fewer."""
    a = 'gene_id "G"; transcript_id "T1"; gene_name "G";'
    gtf = (f"chrF\tt\texon\t100\t170\t.\t+\t.\t{a}\n"
           f'chrF\tt\tCDS\t100\t120\t.\t+\t0\t{a} protein_id "P1";\n'
           f'chrF\tt\tCDS\t120\t158\t.\t+\t0\t{a} protein_id "P1";\n')     # 21 + 39 nt
    out = run_gtf(binary, tmp_path, gtf, "P1\t6\t9\tOVER_SHIFT\n")
    r = summary_by_id(out)["OVER_SHIFT"]
    assert (r["map_completeness"], r["requested_length_nt"], r["mapped_length_nt"]) == \
        ("complete", "12", "12")
    assert seg_nt(out, "OVER_SHIFT") == 12                 # 6 + 6 nt in the two pieces
    assert (int(r["mapped_genomic_end"]) - int(r["mapped_genomic_start"]) + 1) == 11
