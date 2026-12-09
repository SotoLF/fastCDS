"""Regression and feature tests for bug fixes, biological improvements (2-5),
and computational speedups."""

from __future__ import annotations

import gzip
import subprocess
import sys
from pathlib import Path

import pytest

from conftest import read_tsv, run_mapping, summary_by_id

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))
import fastCDS.validate as fv  # noqa: E402
import test_validate as tv  # noqa: E402


def _index(binary, gtf: Path, idx: Path):
    subprocess.run([str(binary), "index", "--gtf", str(gtf), "--out", str(idx)],
                   check=True, capture_output=True, text=True)


# --------------------------------------------------------------------------- #
# Bug 1: +1 PRF intra-exon skipped base is frameshift_gap, not UTR
# --------------------------------------------------------------------------- #

@pytest.mark.parametrize("strand", ["+", "-"])
def test_prf_plus1_gap_is_frameshift_gap_not_utr(binary, tmp_path, strand):
    gtf = tmp_path / "prf.gtf"
    a = 'gene_id "OAZ1"; transcript_id "NM_004152.3"; gene_name "OAZ1";'
    p = a + ' protein_id "NP_004143.1";'
    gtf.write_text(
        f"chr19\tRefSeq\texon\t100\t250\t.\t{strand}\t.\t{a} exon_number \"1\";\n"
        f"chr19\tRefSeq\tCDS\t120\t179\t.\t{strand}\t0\t{p} exon_number \"1\";\n"
        f"chr19\tRefSeq\tCDS\t181\t240\t.\t{strand}\t0\t{p} exon_number \"1\";\n"
    )
    idx = tmp_path / "prf.idx"
    _index(binary, gtf, idx)
    out = tmp_path / "out"
    run_mapping(binary, idx, "NP_004143.1\t1\t40\tOAZ1_FULL\n", out)
    iso = read_tsv(out / "isoform_structure.tsv")
    types_by_pos = {(int(r["feature_genomic_start"]), int(r["feature_genomic_end"])): r["feature_type"]
                    for r in iso}
    assert types_by_pos[(180, 180)] == "frameshift_gap"
    if strand == "+":
        assert types_by_pos[(100, 119)] == "five_prime_UTR"
        assert types_by_pos[(241, 250)] == "three_prime_UTR"
    else:
        assert types_by_pos[(100, 119)] == "three_prime_UTR"
        assert types_by_pos[(241, 250)] == "five_prime_UTR"


# --------------------------------------------------------------------------- #
# Bug 2: extract_attribute enforces attribute key boundaries
# --------------------------------------------------------------------------- #

def test_extract_attribute_no_suffix_collision(binary, tmp_path):
    gtf = tmp_path / "attr.gtf"
    gtf.write_text(
        'chr1\tRefSeq\texon\t100\t199\t.\t+\t.\t'
        'gene_id "G1"; transcript_id "NM_1.1"; orig_gene "WRONG"; gene "REAL"; exon_number "1";\n'
        'chr1\tRefSeq\tCDS\t100\t189\t.\t+\t0\t'
        'gene_id "G1"; transcript_id "NM_1.1"; orig_gene "WRONG"; gene "REAL"; '
        'old_protein_id "BAD_P"; protein_id "NP_1.1"; exon_number "1";\n'
    )
    idx = tmp_path / "attr.idx"
    _index(binary, gtf, idx)
    out = tmp_path / "out"
    run_mapping(binary, idx, "NP_1.1\t1\t10\tQ1\n", out)
    s = summary_by_id(out)["Q1"]
    assert s["gene_name"] == "REAL"
    assert s["protein_id"] == "NP_1"


# --------------------------------------------------------------------------- #
# Bug 3 & Bio 3: Mito alias in mrna_vs_protein + custom NCBI genetic codes
# --------------------------------------------------------------------------- #

def test_mito_chrom_alias_used_for_mrna_vs_protein(binary, tmp_path):
    # TGA encodes Trp (W) in Vertebrate Mito (Table 2), stop (*) in Standard (Table 1).
    cds_seq = "ATG" + "TGA" + "".join(tv.CODONS[:8])
    gtf, fa = tv.build(tmp_path, chrom="MT_ALIAS_1", strand="+",
                       exons=[(10, 80)], cds=[(20, 49)], cds_seq=cds_seq)
    # Rename contig in genome FASTA to chrM, and supply --chrom-alias
    fa.write_text(fa.read_text().replace(">MT_ALIAS_1", ">chrM"))
    alias = tmp_path / "alias.tsv"
    alias.write_text("MT_ALIAS_1\tchrM\n")

    ex = tv.genome_seq(fa)[9:80]
    rna = tv.transcript_fasta(tmp_path, ex)
    prot = tv.protein_fasta(tmp_path, fv.translate(cds_seq, fv.MITO_TABLE))
    idx = tv.index(binary, gtf, tmp_path)
    out = tmp_path / "map"
    run_mapping(binary, idx, "ENSPT\t1\t10\tM1\n", out)
    vout = tmp_path / "val"
    assert fv.main(["--results", str(out), "--genome", str(fa),
                    "--proteins", str(prot), "--transcripts", str(rna),
                    "--chrom-alias", str(alias), "--out-dir", str(vout),
                    "--no-placements"]) == 0
    tx = read_tsv(vout / "validation_transcripts.tsv")[0]
    assert tx["genome_vs_protein"] == "ok"
    assert tx["mrna_vs_protein"] == "ok"


def test_custom_genetic_codes_and_mito_contig(binary, tmp_path):
    # In Invertebrate Mito (Table 5), AGA/AGG encode Ser (S) instead of Arg (R) or Stop (*).
    cds_seq = "ATG" + "AGA" + "TGA" + "".join(tv.CODONS[:7])
    inv_table = fv.get_codon_table(5)
    assert inv_table["AGA"] == "S" and inv_table["TGA"] == "W"
    gtf, fa = tv.build(tmp_path, chrom="DMEL_MT", strand="+",
                       exons=[(10, 80)], cds=[(20, 49)], cds_seq=cds_seq)
    prot = tv.protein_fasta(tmp_path, fv.translate(cds_seq, inv_table))
    idx = tv.index(binary, gtf, tmp_path)
    out = tmp_path / "map"
    run_mapping(binary, idx, "ENSPT\t1\t10\tINV\n", out)
    vout = tmp_path / "val"
    assert fv.main(["--results", str(out), "--genome", str(fa),
                    "--proteins", str(prot), "--mito-genetic-code", "5",
                    "--mito-contig", "DMEL_MT", "--out-dir", str(vout),
                    "--no-placements"]) == 0
    tx = read_tsv(vout / "validation_transcripts.tsv")[0]
    assert tx["genome_vs_protein"] == "ok"


# --------------------------------------------------------------------------- #
# Bug 4: StreamingWriter output identical to write_all
# --------------------------------------------------------------------------- #

def test_streaming_matches_oneshot_byte_for_byte(binary, with_tags_index, tmp_path):
    bed = "ENSP1\t1\t15\tA\nENSP2\t5\t25\tB\nENSP1\t100\t120\tUNMAP\nENSP1\n"
    out1 = tmp_path / "oneshot"
    out2 = tmp_path / "stream"
    run_mapping(binary, with_tags_index, bed, out1)
    out2.mkdir()
    bf = out2 / "queries.bed"
    bf.write_text(bed)
    subprocess.run([str(binary), "map", "--index", str(with_tags_index), "--bed", str(bf),
                    "--out-dir", str(out2), "--output", "all", "--batch-size", "2"],
                   check=True, capture_output=True, text=True)
    for p in out1.iterdir():
        if p.name in ("run_metadata.json", "queries.bed"):
            continue
        assert (out2 / p.name).read_bytes() == p.read_bytes(), p.name


# --------------------------------------------------------------------------- #
# Bug 5 & Bio 5: Non-human ENSMUST, non-coding structure-only, placement order
# --------------------------------------------------------------------------- #

def test_non_coding_structure_only_and_ensmust(binary, tmp_path):
    gtf = tmp_path / "nc.gtf"
    gtf.write_text(
        'chr1\tENSEMBL\texon\t100\t199\t.\t+\t.\tgene_id "ENSMUSG1"; transcript_id "ENSMUST000001.1"; gene_name "Lnc1"; exon_number "1";\n'
        'chr1\tENSEMBL\texon\t300\t399\t.\t+\t.\tgene_id "ENSMUSG1"; transcript_id "ENSMUST000001.1"; gene_name "Lnc1"; exon_number "2";\n'
    )
    idx = tmp_path / "nc.idx"
    _index(binary, gtf, idx)
    out = tmp_path / "out"
    run_mapping(binary, idx, "ENSMUST000001.1\nENSMUST000001.1\t1\t5\tWITH_RANGE\n", out)
    s = summary_by_id(out)
    assert s["ENSMUST000001.1"]["map_completeness"] == "structure_only"
    assert s["ENSMUST000001.1"]["protein_id"] == "NA"
    assert s["ENSMUST000001.1"]["transcript_id"] == "ENSMUST000001"
    # Requesting an AA range on a non-coding transcript still refuses as no_CDS_for_protein.
    assert s["WITH_RANGE"]["map_completeness"] == "unmapped"
    assert s["WITH_RANGE"]["map_incomplete_reason"] == "no_CDS_for_protein"
    iso = read_tsv(out / "isoform_structure.tsv")
    assert [r["feature_type"] for r in iso] == ["exon", "intron", "exon"]
    bed_lines = (out / "isoform_structure.bed").read_text().splitlines()
    assert len(bed_lines) == 1
    fields = bed_lines[0].split("\t")
    assert fields[6] == fields[7] == fields[1]  # thickStart == thickEnd == chromStart


def test_primary_placement_wins_regardless_of_gtf_order(binary, tmp_path):
    def rows(chrom, tx, offset):
        attrs = f'gene_id "PARG"; transcript_id "{tx}"; gene "PARG";'
        cds = attrs + ' protein_id "NP_000009.1";'
        return (
            f'{chrom}\tRefSeq\texon\t{100 + offset}\t{199 + offset}\t.\t+\t.\t{attrs}\n'
            f'{chrom}\tRefSeq\tCDS\t{100 + offset}\t{189 + offset}\t.\t+\t0\t{cds}\n'
        )
    gtf = tmp_path / "par_reversed.gtf"
    # Secondary placement listed FIRST!
    gtf.write_text(rows("NC_000024.10", "NM_000009.2_1", 5000)
                   + rows("NC_000023.11", "NM_000009.2", 0))
    idx = tmp_path / "par_rev.idx"
    _index(binary, gtf, idx)
    out = tmp_path / "out"
    run_mapping(binary, idx, "NP_000009.1\t1\t10\tPRIMARY\nNM_000009.2_1\t1\t10\tSECONDARY\n", out)
    s = summary_by_id(out)
    assert (s["PRIMARY"]["transcript_id"], s["PRIMARY"]["chrom"]) == ("NM_000009", "NC_000023.11")
    assert (s["SECONDARY"]["transcript_id"], s["SECONDARY"]["chrom"]) == ("NM_000009_1", "NC_000024.10")


# --------------------------------------------------------------------------- #
# Bio 2: Sec/Pyl codon specificity, poly(A) stop codon, GFF3, and .gtf.gz
# --------------------------------------------------------------------------- #

def test_sec_and_pyl_codon_specificity():
    # TGA -> U passes; TAA -> U is a real stop/substitution when nt is given.
    c_ok = fv.compare("M*A", "MUA", nt="ATGTGAGCT")
    assert c_ok.status == "ok" and "selenocysteine" in c_ok.notes
    c_bad = fv.compare("M*A", "MUA", nt="ATGTAAGCT")
    assert c_bad.status == "substitution" and "premature_stop" in c_bad.notes

    p_ok = fv.compare("M*A", "MOA", nt="ATGTAGGCT")
    assert p_ok.status == "ok" and "pyrrolysine" in p_ok.notes
    p_bad = fv.compare("M*A", "MOA", nt="ATGTGAGCT")
    assert p_bad.status == "substitution" and "premature_stop" in p_bad.notes


def test_polya_completed_stop_codon_note(binary, tmp_path):
    # 10 full codons + trailing "TA" (completed by poly(A) to TAA stop codon).
    cds_seq = "ATG" + "".join(tv.CODONS[:9]) + "TA"
    gtf, fa = tv.build(tmp_path, chrom="chrM", strand="+",
                       exons=[(10, 80)], cds=[(20, 51)], cds_seq=cds_seq)
    prot = tv.protein_fasta(tmp_path, fv.translate(cds_seq[:30], fv.MITO_TABLE))
    idx = tv.index(binary, gtf, tmp_path)
    out = tmp_path / "map"
    run_mapping(binary, idx, "ENSPT\t1\t10\tPOLYA\n", out)
    vout = tmp_path / "val"
    assert fv.main(["--results", str(out), "--genome", str(fa),
                    "--proteins", str(prot), "--out-dir", str(vout),
                    "--no-placements"]) == 0
    tx = read_tsv(vout / "validation_transcripts.tsv")[0]
    assert tx["genome_vs_protein"] == "ok"
    assert "polyA_stop_codon" in tx["notes"]


def test_gtf_gz_and_gff3_indexing(binary, with_tags_index, synthetic_gtfs, tmp_path):
    # 1. Direct .gtf.gz matches uncompressed .gtf
    gz = tmp_path / "with_tags.gtf.gz"
    with open(synthetic_gtfs["with_tags"], "rb") as fin, gzip.open(gz, "wb") as fout:
        fout.write(fin.read())
    idx_gz = tmp_path / "gz.idx"
    _index(binary, gz, idx_gz)
    out1, out2 = tmp_path / "o1", tmp_path / "o2"
    bed = "ENSP1\t1\t20\tQ1\nENSP2\t5\t15\tQ2\n"
    run_mapping(binary, with_tags_index, bed, out1)
    run_mapping(binary, idx_gz, bed, out2)
    assert (out1 / "isoform_structure.tsv").read_bytes() == (out2 / "isoform_structure.tsv").read_bytes()

    # 2. GFF3 (including gzipped GFF3)
    gff3 = tmp_path / "test.gff3.gz"
    gff3_text = (
        "##gff-version 3\n"
        "chr1\tRefSeq\tgene\t100\t400\t.\t+\t.\tID=gene-TP53;Name=TP53;gene=TP53\n"
        "chr1\tRefSeq\tmRNA\t100\t400\t.\t+\t.\tID=rna-NM_000546.6;Parent=gene-TP53;transcript_id=NM_000546.6;tag=MANE Select\n"
        "chr1\tRefSeq\texon\t100\t199\t.\t+\t.\tID=ex1;Parent=rna-NM_000546.6;exon_number=1\n"
        "chr1\tRefSeq\texon\t300\t400\t.\t+\t.\tID=ex2;Parent=rna-NM_000546.6;exon_number=2\n"
        "chr1\tRefSeq\tCDS\t120\t199\t.\t+\t0\tID=cds1;Parent=rna-NM_000546.6;protein_id=NP_000537.3;exon_number=1\n"
        "chr1\tRefSeq\tCDS\t300\t369\t.\t+\t1\tID=cds2;Parent=rna-NM_000546.6;protein_id=NP_000537.3;exon_number=2\n"
    )
    with gzip.open(gff3, "wt") as fh:
        fh.write(gff3_text)
    idx_gff = tmp_path / "gff.idx"
    _index(binary, gff3, idx_gff)
    out_gff = tmp_path / "out_gff"
    run_mapping(binary, idx_gff, "NP_000537.3\t1\t30\tGFFQ\n", out_gff)
    s = summary_by_id(out_gff)["GFFQ"]
    assert (s["protein_id"], s["transcript_id"], s["gene_name"], s["is_mane_select"]) == (
        "NP_000537", "NM_000546", "TP53", "true")
    assert s["map_completeness"] == "complete"
    assert s["n_coding_segments"] == "2"


# --------------------------------------------------------------------------- #
# Bio 4: Opt-in --allow-internal-recovery recovers beyond-length without BAM
# --------------------------------------------------------------------------- #

def test_allow_internal_recovery_without_bam(binary, tmp_path):
    from test_recover_beyond import longer_protein
    c = longer_protein(binary, tmp_path)
    out = tmp_path / "val_int_rec"
    pep = tv.protein_fasta(tmp_path, c["prot"])
    assert fv.main(["--results", str(c["out"]), "--genome", str(c["fa"]),
                    "--transcripts", str(c["rna"]), "--proteins", str(pep),
                    "--allow-internal-recovery", "--out-dir", str(out),
                    "--no-placements"]) == 0
    adj = {r["input_id"]: r for r in read_tsv(out / "validation_summary.tsv")}
    assert adj["TAIL"]["coordinate_status"] == "recovered"
    assert adj["TAIL"]["corrected_blocks"] == "50-61"
    assert adj["TAIL"]["corrected_vs_protein"] == "ok"


# --------------------------------------------------------------------------- #
# Comp 4: validate --threads 2 matches --threads 1
# --------------------------------------------------------------------------- #

def test_validate_threads_flag_matches_single_thread(binary, tmp_path):
    full = "ATG" + "".join(tv.CODONS[:14])
    gtf, fa = tv.build(tmp_path, chrom="chr1", strand="+",
                       exons=[(10, 80)], cds=[(20, 64)], cds_seq=full)
    ex = tv.genome_seq(fa)[9:80]
    rna = tv.transcript_fasta(tmp_path, ex)
    pep = tv.protein_fasta(tmp_path, fv.translate(full))
    idx = tv.index(binary, gtf, tmp_path)
    mout = tmp_path / "map"
    run_mapping(binary, idx, "ENSPT\t1\t10\tD1\n", mout)
    v1, v2 = tmp_path / "v1", tmp_path / "v2"
    base = ["--results", str(mout), "--genome", str(fa),
            "--proteins", str(pep), "--transcripts", str(rna), "--no-placements"]
    assert fv.main(base + ["--out-dir", str(v1), "--threads", "1"]) == 0
    assert fv.main(base + ["--out-dir", str(v2), "--threads", "2"]) == 0
    for f in ("validation_summary.tsv", "validation_transcripts.tsv", "validation_summary.bed"):
        assert (v1 / f).read_bytes() == (v2 / f).read_bytes(), f
