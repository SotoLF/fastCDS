"""Programmed ribosomal frameshifts with their annotated structures (exon and
CDS lines as in RefSeq GRCh38 and GENCODE v49):

  RefSeq   OAZ1 NM_004152.3   two CDS lines in exon 2, 1 nt skipped (+1)
           PEG10 NM_015068.3  two CDS lines in exon 2, overlapping 1 nt (-1)
  GENCODE  OAZ1 ENST00000602676.6, PEG10 ENST00000612748.1: the exon is split
           (1 nt / 2 nt between exon lines), so the space is an intron

n_coding_segments counts CDS lines; the exon lines touched are
n_introns_spanned + 1, fewer than the segments only in the RefSeq models;
fraction_domain_in_largest_cds_segment is per segment (0.5 across the
frameshift, where the single exon holds the whole range)."""

from __future__ import annotations

import subprocess

from conftest import read_tsv, run_mapping, summary_by_id

REFSEQ = [  # transcript, chrom, feature, start, end, frame, protein
    ("NM_004152.3", "NC_000019.10", "exon", 2269486, 2269744, ".", "NP_004143.1"),
    ("NM_004152.3", "NC_000019.10", "exon", 2271385, 2271530, ".", "NP_004143.1"),
    ("NM_004152.3", "NC_000019.10", "exon", 2271782, 2271954, ".", "NP_004143.1"),
    ("NM_004152.3", "NC_000019.10", "exon", 2272735, 2272820, ".", "NP_004143.1"),
    ("NM_004152.3", "NC_000019.10", "exon", 2272972, 2273488, ".", "NP_004143.1"),
    ("NM_004152.3", "NC_000019.10", "CDS", 2269599, 2269744, "0", "NP_004143.1"),
    ("NM_004152.3", "NC_000019.10", "CDS", 2271385, 2271442, "1", "NP_004143.1"),
    ("NM_004152.3", "NC_000019.10", "CDS", 2271444, 2271530, "0", "NP_004143.1"),
    ("NM_004152.3", "NC_000019.10", "CDS", 2271782, 2271954, "0", "NP_004143.1"),
    ("NM_004152.3", "NC_000019.10", "CDS", 2272735, 2272820, "1", "NP_004143.1"),
    ("NM_004152.3", "NC_000019.10", "CDS", 2272972, 2273105, "2", "NP_004143.1"),
    ("NM_015068.3", "NC_000007.14", "exon", 94656325, 94656580, ".", "NP_055883.2"),
    ("NM_015068.3", "NC_000007.14", "exon", 94663334, 94669695, ".", "NP_055883.2"),
    ("NM_015068.3", "NC_000007.14", "CDS", 94663557, 94664513, "0", "NP_055883.2"),
    ("NM_015068.3", "NC_000007.14", "CDS", 94664513, 94665679, "0", "NP_055883.2"),
]
GENCODE = [
    ("ENST00000602676.6", "chr19", "exon", 2269520, 2269744, ".", "ENSP00000473381.1"),
    ("ENST00000602676.6", "chr19", "CDS", 2269599, 2269744, "0", "ENSP00000473381.1"),
    ("ENST00000602676.6", "chr19", "exon", 2271385, 2271442, ".", "ENSP00000473381.1"),
    ("ENST00000602676.6", "chr19", "CDS", 2271385, 2271442, "1", "ENSP00000473381.1"),
    ("ENST00000602676.6", "chr19", "exon", 2271444, 2271530, ".", "ENSP00000473381.1"),
    ("ENST00000602676.6", "chr19", "CDS", 2271444, 2271530, "0", "ENSP00000473381.1"),
    ("ENST00000602676.6", "chr19", "exon", 2271782, 2271954, ".", "ENSP00000473381.1"),
    ("ENST00000602676.6", "chr19", "CDS", 2271782, 2271954, "0", "ENSP00000473381.1"),
    ("ENST00000602676.6", "chr19", "exon", 2272735, 2272820, ".", "ENSP00000473381.1"),
    ("ENST00000602676.6", "chr19", "CDS", 2272735, 2272820, "1", "ENSP00000473381.1"),
    ("ENST00000602676.6", "chr19", "exon", 2272972, 2273490, ".", "ENSP00000473381.1"),
    ("ENST00000602676.6", "chr19", "CDS", 2272972, 2273105, "2", "ENSP00000473381.1"),
    ("ENST00000612748.1", "chr7", "exon", 94656370, 94656591, ".", "ENSP00000480676.1"),
    ("ENST00000612748.1", "chr7", "CDS", 94656587, 94656591, "0", "ENSP00000480676.1"),
    ("ENST00000612748.1", "chr7", "exon", 94663334, 94664507, ".", "ENSP00000480676.1"),
    ("ENST00000612748.1", "chr7", "CDS", 94663334, 94664507, "1", "ENSP00000480676.1"),
    ("ENST00000612748.1", "chr7", "exon", 94664510, 94665698, ".", "ENSP00000480676.1"),
    ("ENST00000612748.1", "chr7", "CDS", 94664510, 94665679, "0", "ENSP00000480676.1"),
]
GENES = {"NM_004152.3": "OAZ1", "NM_015068.3": "PEG10",
         "ENST00000602676.6": "OAZ1", "ENST00000612748.1": "PEG10"}


def gtf_text(lines):
    out, n = [], {}
    for t, chrom, feat, s, e, frame, p in lines:
        if feat == "exon":
            n[t] = n.get(t, 0) + 1
        g = GENES[t]
        attrs = (f'gene_id "{g}"; transcript_id "{t}"; gene_name "{g}"; '
                 + (f'protein_id "{p}"; ' if feat == "CDS" else "")
                 + f'exon_number "{n.get(t, 1)}";')
        out.append(f"{chrom}\tsrc\t{feat}\t{s}\t{e}\t.\t+\t{frame}\t{attrs}")
    return "\n".join(out) + "\n"


def _map(binary, tmp_path, lines, queries):
    gtf = tmp_path / "prf.gtf"
    gtf.write_text(gtf_text(lines))
    idx = tmp_path / "prf.idx"
    subprocess.run([str(binary), "index", "--gtf", str(gtf), "--out", str(idx)],
                   check=True, capture_output=True, text=True)
    out = tmp_path / "out"
    run_mapping(binary, idx, queries, out)
    return summary_by_id(out), read_tsv(out / "isoform_structure.tsv")


def _arch(r):
    return (r["n_coding_segments"], r["is_single_cds_segment"],
            round(float(r["fraction_domain_in_largest_cds_segment"]), 4),
            r["n_introns_spanned"], r["spanned_intron_nt"])


def _exons_touched(lines, iso, qid):
    tid = next(r["transcript_id"] for r in iso if r["input_id"] == qid)
    exons = [(s, e) for t, _, f, s, e, _, _ in lines if f == "exon" and t.split(".")[0] == tid.split(".")[0]]
    rows = [(int(r["feature_genomic_start"]), int(r["feature_genomic_end"])) for r in iso
            if r["input_id"] == qid and r["overlaps_domain"] == "coding_overlap"]
    return len({x for s, e in rows for x in exons if x[0] <= s and e <= x[1]})


def test_refseq_frameshifts_two_segments_in_one_exon(binary, tmp_path):
    queries = ("NP_004143.1\t1\t228\tOAZ1_full\nNP_004143.1\t64\t73\tOAZ1_prf\n"
               "NP_055883.2\t1\t708\tPEG10_full\nNP_055883.2\t315\t324\tPEG10_prf\n")
    s, iso = _map(binary, tmp_path, REFSEQ, queries)
    assert _arch(s["OAZ1_prf"]) == ("2", "false", 0.5, "0", "0")      # +1: 1 nt skipped
    assert _arch(s["PEG10_prf"]) == ("2", "false", 0.5, "0", "0")     # -1: 1 nt read twice
    assert _arch(s["OAZ1_full"])[:1] == ("6",) and s["OAZ1_full"]["n_introns_spanned"] == "4"
    assert _arch(s["PEG10_full"])[:1] == ("2",) and s["PEG10_full"]["n_introns_spanned"] == "0"
    for q in s:
        touched = _exons_touched(REFSEQ, iso, q)
        assert touched == int(s[q]["n_introns_spanned"]) + 1
        assert touched < int(s[q]["n_coding_segments"])
    # the skipped / repeated base is no intron: introns are only between exon lines
    assert sum(1 for r in iso if r["input_id"] == "OAZ1_full" and r["feature_type"] == "intron") == 4
    assert sum(1 for r in iso if r["input_id"] == "PEG10_full" and r["feature_type"] == "intron") == 1
    assert "gap" not in {r["feature_type"] for r in iso}


def test_gencode_frameshifts_are_short_introns(binary, tmp_path):
    # GENCODE PEG10 ENSP00000480676: 5 + 1174 nt before the split = 393 codons
    queries = "ENSP00000473381.1\t64\t73\tOAZ1_prf\nENSP00000480676.1\t389\t398\tPEG10_prf\n"
    s, iso = _map(binary, tmp_path, GENCODE, queries)
    assert _arch(s["OAZ1_prf"]) == ("2", "false", 0.5, "1", "1")
    assert _arch(s["PEG10_prf"]) == ("2", "false", 0.5, "1", "2")
    for q in s:
        assert _exons_touched(GENCODE, iso, q) == int(s[q]["n_coding_segments"]) \
            == int(s[q]["n_introns_spanned"]) + 1
    spans = sorted((r["input_id"], r["feature_length_nt"], r["plot_group"]) for r in iso
                   if r["feature_type"] == "intron" and r["overlaps_domain"] == "inside_domain_genomic_span")
    assert spans == [("OAZ1_prf", "1", "intron_domain_span"), ("PEG10_prf", "2", "intron_domain_span")]
