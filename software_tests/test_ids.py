"""protein_id / transcript_id are written version-stripped in every row and
file (as the index stores them), and a refused query carries the ids map had
resolved before refusing it. The lookup itself is unchanged: versioned and
unversioned queries resolve alike, and RefSeq placement suffixes (_1) are kept."""

from __future__ import annotations

import subprocess

from conftest import read_tsv, run_mapping, summary_by_id


def gtf_text():
    rows = []
    def tx(chrom, gene, t, p, start, cds=True):
        a = f'gene_id "{gene}"; transcript_id "{t}"; gene "{gene}";'
        rows.append(f"{chrom}\tRefSeq\texon\t{start}\t{start + 99}\t.\t+\t.\t{a}")
        if cds:
            rows.append(f'{chrom}\tRefSeq\tCDS\t{start}\t{start + 89}\t.\t+\t0\t{a} protein_id "{p}";')
    tx("chr1", "GA", "NM_000001.3", "NP_000001.2", 100)            # 30 aa
    tx("chr1", "GB", "NR_000002.1", None, 1000, cds=False)         # non-coding
    tx("chrX", "GC", "NM_000003.2", "NP_000003.1", 2000)           # PAR placement pair
    tx("chrY", "GC", "NM_000003.2_1", "NP_000003.1", 6000)
    return "\n".join(rows) + "\n"


def test_ids_are_version_stripped_everywhere(binary, tmp_path):
    gtf = tmp_path / "ids.gtf"
    gtf.write_text(gtf_text())
    idx = tmp_path / "ids.idx"
    subprocess.run([str(binary), "index", "--gtf", str(gtf), "--out", str(idx)],
                   check=True, capture_output=True, text=True)
    run_mapping(binary, idx,
                "NP_000001.2\t1\t10\tVERSIONED\n"
                "NP_000001\t1\t10\tUNVERSIONED\n"
                "NP_000001.9\t1\t10\tOTHER_VERSION\n"
                "NP_000001.2\t40\t50\tBEYOND\n"
                "NP_999999.4\t1\t10\tNOT_FOUND\n"
                "NR_000002.1\t1\t10\tNON_CODING\n"
                "NM_000003.2_1\t1\t10\tY_PLACEMENT\n", tmp_path)
    s = summary_by_id(tmp_path)
    # lookup unchanged: any version of the protein resolves to the same CDS
    for q in ("VERSIONED", "UNVERSIONED", "OTHER_VERSION"):
        assert (s[q]["protein_id"], s[q]["transcript_id"], s[q]["map_completeness"]) == \
            ("NP_000001", "NM_000001", "complete"), q
        assert s[q]["mapped_genomic_start"] == s["VERSIONED"]["mapped_genomic_start"]
    # refused after resolving: the resolved ids, version stripped
    assert (s["BEYOND"]["protein_id"], s["BEYOND"]["transcript_id"],
            s["BEYOND"]["map_incomplete_reason"]) == ("NP_000001", "NM_000001",
                                                      "domain_beyond_protein_length")
    # not in the index: the query, version stripped; nothing resolved
    assert (s["NOT_FOUND"]["protein_id"], s["NOT_FOUND"]["transcript_id"],
            s["NOT_FOUND"]["map_incomplete_reason"]) == ("NP_999999", "NA", "protein_not_in_index")
    # non-coding transcript: no protein, the transcript it resolved to
    assert (s["NON_CODING"]["protein_id"], s["NON_CODING"]["transcript_id"],
            s["NON_CODING"]["map_incomplete_reason"]) == ("NA", "NR_000002", "no_CDS_for_protein")
    # RefSeq placement suffix kept apart from the primary placement
    assert (s["Y_PLACEMENT"]["transcript_id"], s["Y_PLACEMENT"]["chrom"]) == ("NM_000003_1", "chrY")
    # unmapped_domains.tsv carries the same protein ids as the summary
    u = {r["input_id"]: r for r in read_tsv(tmp_path / "unmapped_domains.tsv")}
    assert set(u) == {"BEYOND", "NOT_FOUND", "NON_CODING"}
    for q, r in u.items():
        assert r["protein_id"] == s[q]["protein_id"], q
    # no written id keeps a version suffix
    for f in ("domain_mapping_summary.tsv", "unmapped_domains.tsv", "domain_cds_segments.tsv"):
        for r in read_tsv(tmp_path / f):
            for col in ("protein_id", "transcript_id"):
                if col in r and r[col] != "NA":
                    assert "." not in r[col], (f, col, r[col])


def test_refused_rows_keep_what_map_resolved(binary, tmp_path):
    """domain_beyond_protein_length keeps gene, contig, strand and the annotated
    CDS (gtf_protein_length_aa shows why); no_CDS_for_protein keeps the
    transcript and input_id_type; protein_not_in_index keeps only the query."""
    gtf = tmp_path / "ids.gtf"
    gtf.write_text(gtf_text())
    idx = tmp_path / "ids.idx"
    subprocess.run([str(binary), "index", "--gtf", str(gtf), "--out", str(idx)],
                   check=True, capture_output=True, text=True)
    run_mapping(binary, idx, "NP_000001.2\t1\t10\tOK\nNP_000001.2\t40\t50\tBEYOND\n"
                "NR_000002.1\t1\t10\tNON_CODING\nNP_999999.4\t1\t10\tNOT_FOUND\n", tmp_path)
    s = summary_by_id(tmp_path)
    ok, b = s["OK"], s["BEYOND"]
    same = ("input_id_type", "transcript_id", "gene_id", "gene_name", "chrom", "strand",
            "gtf_protein_length_aa", "cds_start_phase", "cds_incomplete", "cds_length_mismatch",
            "cds_nt_remainder", "is_mane_select", "is_ensembl_canonical")
    assert {k: b[k] for k in same} == {k: ok[k] for k in same}
    assert b["gtf_protein_length_aa"] == "30" and int(b["aa_start"]) > 30
    assert (b["map_completeness"], b["mapped_length_nt"], b["n_coding_segments"],
            b["mapped_genomic_start"], b["n_introns_spanned"]) == ("unmapped", "0", "0", "NA", "NA")
    n = s["NON_CODING"]
    assert (n["input_id_type"], n["transcript_id"], n["gene_name"], n["gtf_protein_length_aa"]) == \
        ("transcript", "NR_000002", "NA", "NA")
    f = s["NOT_FOUND"]
    assert (f["input_id_type"], f["transcript_id"], f["gene_name"], f["chrom"]) == ("NA", "NA", "NA", "NA")
