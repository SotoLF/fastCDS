"""v14/10: CDS lines that share a genome base (a -1 programmed ribosomal
frameshift, RefSeq PEG10: two CDS lines in one exon overlapping by 1 nt) vs
the +1 kind (OAZ1-3: one base skipped). Coding positions are counted with
multiplicity (the shared base is read twice), genomic positions once:
- map: a domain is projected on a CDS line only through the residues that
  line encodes (no coding_overlap row on the other line for the shared base),
  so the fractions of a domain sum to 1; domain_blocks.bed merges overlapping
  blocks only;
- validate: completeness and unresolved_aa_positions count coding positions,
  so a domain across the frameshift is complete; corrected_blocks stay the
  unique genomic bases."""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))

import fastCDS.validate as fv  # noqa: E402
import test_validate as tv  # noqa: E402
from conftest import read_tsv, run_mapping  # noqa: E402

SEQ1 = "ATG" + "".join(tv.CODONS[:6])                # 21 nt, codons 1-7
SEQ2 = SEQ1[-1] + "".join(tv.CODONS[6:15]) + "GC"   # 30 nt, codons 8-17: the shared base first
EXONS = [(10, 80)]
# -1: CDS 20-40 and 40-69 share genome base 40 (codon 7 = 38-40, codon 8 = 40-42)
MINUS1 = [(20, 40), (40, 69)]
# +1: CDS 20-40 and 42-71, base 41 skipped (codon 8 = 42-44)
PLUS1 = [(20, 40), (42, 71)]
QUERIES = "ENSPT\t6\t9\tD_X\nENSPT\t7\t7\tD_L\nENSPT\t8\t8\tD_R\nENSPT\t2\t4\tD_N\n"


def _run(binary, tmp_path, cds, *extra):
    gtf, fa = tv.build(tmp_path, chrom="chrP", strand="+", exons=EXONS, cds=cds,
                       cds_seq=SEQ1 + SEQ2)
    out = tmp_path / "out"
    run_mapping(binary, tv.index(binary, gtf, tmp_path), QUERIES, out)
    rna = tv.transcript_fasta(tmp_path, tv.exon_seq(tv.genome_seq(fa), EXONS))
    args = []
    if "proteins" in extra:
        args += ["--proteins", tv.protein_fasta(tmp_path, fv.translate(SEQ1 + SEQ2))]
    tx, adj = tv.run_tx(out, fa, rna, *args)
    seg = [r for r in read_tsv(out / "domain_cds_segments.tsv") if r["overlaps_domain"] == "coding_overlap"]
    bed = {}
    for line in (out / "domain_blocks.bed").read_text().splitlines():
        f = line.split("\t")
        if len(f) < 12:
            continue
        start = int(f[1])
        sizes = [int(x) for x in f[10].strip(",").split(",")]
        starts = [int(x) for x in f[11].strip(",").split(",")]
        name = next(q for q in ("D_X", "D_L", "D_R", "D_N") if q in f[3])
        bed[name] = [(start + s + 1, start + s + n) for s, n in zip(starts, sizes)]
    return tx, adj, seg, bed


def _segments(seg, q):
    return [(r["feature_id"], r["feature_genomic_start"], r["feature_genomic_end"],
             r["aa_start_encoded"], r["aa_end_encoded"], r["fraction_of_domain_in_cds_segment"])
            for r in seg if r["input_id"] == q]


def test_minus1_map_projects_each_residue_on_its_own_cds_line(binary, tmp_path):
    _, _, seg, bed = _run(binary, tmp_path, MINUS1)
    # residue 7 (38-40) is encoded by CDS_1 only, residue 8 (40-42) by CDS_2 only
    assert _segments(seg, "D_L") == [("CDS_1", "38", "40", "7", "7", "1.0000")]
    assert _segments(seg, "D_R") == [("CDS_2", "40", "42", "8", "8", "1.0000")]
    assert _segments(seg, "D_X") == [("CDS_1", "35", "40", "6", "7", "0.5000"),
                                     ("CDS_2", "40", "45", "8", "9", "0.5000")]
    # BED12: the two overlapping blocks are merged (unique genomic bases)
    assert bed["D_X"] == [(35, 45)]
    assert bed["D_L"] == [(38, 40)] and bed["D_R"] == [(40, 42)]


@pytest.mark.parametrize("extra", [(), ("proteins",)])
def test_minus1_validate_counts_coding_positions(binary, tmp_path, extra):
    tx, adj, _, _ = _run(binary, tmp_path, MINUS1, *extra)
    d = adj["D_X"]
    # 12 coding positions requested and placed (the shared base twice); the
    # coordinates are the 11 unique genomic bases
    assert (d["coordinate_status"], d["validate_completeness"], d["validate_incomplete_reason"],
            d["unresolved_aa_positions"], d["corrected_blocks"]) == (
        "unchanged", "complete", "-", "NA", "35-45")
    assert d["corrected_vs_protein"] == ("ok" if extra else "NA")
    for q in ("D_L", "D_R", "D_N"):
        assert adj[q]["validate_completeness"] == "complete"
    assert tx[0]["genome_vs_mrna"] == "identical"


def test_plus1_is_unchanged(binary, tmp_path):
    """+1: the skipped base is coding in no line; blocks stay apart."""
    tx, adj, seg, bed = _run(binary, tmp_path, PLUS1, "proteins")
    assert _segments(seg, "D_X") == [("CDS_1", "35", "40", "6", "7", "0.5000"),
                                     ("CDS_2", "42", "47", "8", "9", "0.5000")]
    assert bed["D_X"] == [(35, 40), (42, 47)]
    d = adj["D_X"]
    assert (d["validate_completeness"], d["unresolved_aa_positions"], d["corrected_blocks"],
            d["corrected_vs_protein"]) == ("complete", "NA", "35-40,42-47", "ok")


@pytest.mark.parametrize("cds", [MINUS1, PLUS1])
def test_isoform_bed_is_one_exon(binary, tmp_path, cds):
    """isoform_structure.bed: the shared base (-1) and the skipped base (+1,
    a 1-nt UTR row) stay inside the one exon; thick = first to last CDS base."""
    _run(binary, tmp_path, cds)
    for line in (tmp_path / "out" / "isoform_structure.bed").read_text().splitlines():
        f = line.split("\t")
        assert (f[1], f[2], f[6], f[7], f[9], f[10], f[11]) == (
            "9", "80", "19", str(cds[-1][1]), "1", "71,", "0,")
