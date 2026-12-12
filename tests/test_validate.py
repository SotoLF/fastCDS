"""First-CDS frame handling, short-intron flag, and `fastCDS validate`.

Each test writes a tiny genome + GTF + protein FASTA whose CDS sequence is
known, so the expected genomic coordinates and translations can be stated
directly.
"""

from __future__ import annotations

import csv
import gzip
import re
import struct
import subprocess
import sys

import pytest

from conftest import REPO_ROOT, read_tsv, run_mapping, summary_by_id

sys.path.insert(0, str(REPO_ROOT / "python"))
from fastCDS import validate as fv  # noqa: E402

CODONS = ["GCT", "CGT", "AAA", "GAT", "TGT", "TGG", "AAA", "CAG", "GAA",
          "GGT", "CAT", "ATT", "CTG", "AAG", "ATG", "TTT", "CCT", "TCT",
          "ACT", "TAT"]
COMPLEMENT = str.maketrans("ACGT", "TGCA")


def build(tmp_path, *, chrom, strand, exons, cds, cds_seq, first_phase=0,
          tags="", genome_len=400):
    """Write genome.fa and a one-transcript GTF; return (gtf, genome) paths.

    `cds` pieces are genomic (start, end), any order; `cds_seq` is the coding
    sequence in transcript orientation and must fill them exactly.
    """
    assert sum(e - s + 1 for s, e in cds) == len(cds_seq)
    genome = ["C"] * genome_len
    order = sorted(cds, reverse=(strand == "-"))
    i = 0
    for s, e in order:
        span = range(s, e + 1) if strand == "+" else range(e, s - 1, -1)
        for pos in span:
            base = cds_seq[i]
            genome[pos - 1] = base if strand == "+" else base.translate(COMPLEMENT)
            i += 1
    fa = tmp_path / "genome.fa"
    seq = "".join(genome)
    fa.write_text(f">{chrom}\n" + "\n".join(seq[k:k + 60]
                                           for k in range(0, len(seq), 60)) + "\n")

    attrs = ('gene_id "ENSGT"; transcript_id "ENSTT"; gene_name "TST"; '
             'protein_id "ENSPT";' + tags)
    lines = []
    tx_s = min(s for s, _ in exons)
    tx_e = max(e for _, e in exons)
    lines.append(f"{chrom}\tt\ttranscript\t{tx_s}\t{tx_e}\t.\t{strand}\t.\t{attrs}")
    for n, (s, e) in enumerate(sorted(exons, reverse=(strand == "-")), 1):
        lines.append(f"{chrom}\tt\texon\t{s}\t{e}\t.\t{strand}\t.\t"
                     f'{attrs} exon_number "{n}";')
    cum = 0
    for s, e in order:
        phase = (first_phase - cum) % 3
        lines.append(f"{chrom}\tt\tCDS\t{s}\t{e}\t.\t{strand}\t{phase}\t{attrs}")
        cum += e - s + 1
    gtf = tmp_path / "t.gtf"
    gtf.write_text("\n".join(lines) + "\n")
    return gtf, fa


def index(binary, gtf, tmp_path):
    idx = tmp_path / "t.idx"
    subprocess.run([str(binary), "index", "--gtf", str(gtf), "--out", str(idx)],
                   check=True, capture_output=True, text=True)
    return idx


def protein_fasta(tmp_path, seq, pid="ENSPT"):
    path = tmp_path / "pep.fa"
    path.write_text(f">{pid}.1 pep\n{seq}\n")
    return path


def write_tsv(path, rows):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t",
                           lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def run_validate(out, genome, pep):
    fv.main(["--results", str(out), "--genome", str(genome),
             "--proteins", str(pep)])
    proteins = read_tsv(out / "validation_transcripts.tsv")
    domains = {r["input_id"]: r for r in read_tsv(out / "validation_summary.tsv")}
    return proteins, domains


# --------------------------------------------------------------------------- #

@pytest.mark.parametrize("strand", ["+", "-"])
def test_incomplete_5prime_cds_uses_first_frame(binary, tmp_path, strand):
    """cds_start_NF model whose first CDS has frame 2: its first two bases close
    an upstream codon, which Ensembl translates as residue 1 (X). Residue k
    then starts at CDS nt 3(k-1) - 1, not 3(k-1)."""
    cds_seq = "GA" + "".join(CODONS[:19])            # 2 + 57 = 59 nt
    if strand == "+":
        exons, cds = [(51, 80), (121, 170)], [(52, 80), (121, 150)]
    else:
        exons, cds = [(121, 170), (51, 80)], [(141, 169), (51, 80)]
    gtf, fa = build(tmp_path, chrom="chrP", strand=strand, exons=exons,
                    cds=cds, cds_seq=cds_seq, first_phase=2,
                    tags=' tag "cds_start_NF";')
    idx = index(binary, gtf, tmp_path)
    out = tmp_path / "out"
    run_mapping(binary, idx, "ENSPT\t2\t4\tD_EARLY\nENSPT\t9\t12\tD_SPLIT\n", out)

    s = summary_by_id(out)
    assert s["D_EARLY"]["cds_start_phase"] == "2"
    assert s["D_EARLY"]["cds_incomplete"] == "start"
    assert s["D_EARLY"]["gtf_protein_length_aa"] == "20"
    assert s["D_EARLY"]["cds_length_mismatch"] == "false"
    # Residues 2..4 = the first three full codons, right after the 2 lead bases.
    if strand == "+":
        assert (s["D_EARLY"]["mapped_genomic_start"],
                s["D_EARLY"]["mapped_genomic_end"]) == ("54", "62")
    else:
        assert (s["D_EARLY"]["mapped_genomic_start"],
                s["D_EARLY"]["mapped_genomic_end"]) == ("159", "167")

    pep = protein_fasta(tmp_path, "X" + fv.translate("".join(CODONS[:19])))
    proteins, domains = run_validate(out, fa, pep)
    assert proteins[0]["genome_vs_protein"] == "ok"
    assert domains["D_EARLY"]["map_vs_protein"] == "ok"
    assert domains["D_SPLIT"]["map_vs_protein"] == "ok"


def test_validate_reports_substitution(binary, tmp_path):
    """Reference protein carries a residue the genome doesn't encode."""
    cds_seq = "ATG" + "".join(CODONS[:14])
    gtf, fa = build(tmp_path, chrom="chrS", strand="-",
                    exons=[(200, 260), (100, 140)], cds=[(211, 250), (100, 104)],
                    cds_seq=cds_seq)
    idx = index(binary, gtf, tmp_path)
    out = tmp_path / "out"
    run_mapping(binary, idx, "ENSPT\t2\t6\tD_SUB\nENSPT\t8\t12\tD_CLEAN\n", out)

    ref = list(fv.translate(cds_seq))
    assert ref[3] == "K"
    ref[3] = "N"                                      # residue 4: K -> N
    proteins, domains = run_validate(out, fa, protein_fasta(tmp_path, "".join(ref)))
    assert proteins[0]["genome_vs_protein"] == "substitution"
    assert proteins[0]["diff_positions"] == "N4K"
    assert domains["D_SUB"]["map_vs_protein"] == "substitution"
    assert domains["D_CLEAN"]["map_vs_protein"] == "ok"


def test_validate_reports_transcript_insertion(binary, tmp_path):
    """The mRNA has a base the genome lacks: the genome annotation is 1 nt
    short, so everything downstream is out of frame."""
    mrna = "ATG" + "".join(CODONS[:14])
    genome_cds = mrna[:3 * 6 + 1] + mrna[3 * 6 + 2:]   # drop 2nd base of codon 7
    gtf, fa = build(tmp_path, chrom="chrI", strand="+",
                    exons=[(10, 60), (100, 160)], cds=[(20, 50), (100, 112)],
                    cds_seq=genome_cds)
    idx = index(binary, gtf, tmp_path)
    out = tmp_path / "out"
    run_mapping(binary, idx, "ENSPT\t2\t5\tD_UP\nENSPT\t9\t14\tD_DOWN\n", out)

    s = summary_by_id(out)
    assert s["D_UP"]["cds_length_mismatch"] == "true"
    proteins, domains = run_validate(out, fa, protein_fasta(tmp_path, fv.translate(mrna)))
    assert proteins[0]["genome_vs_protein"] == "indel"
    assert proteins[0]["diff_window_start"] == "7"
    assert domains["D_UP"]["map_vs_protein"] == "ok"
    assert domains["D_DOWN"]["map_vs_protein"] == "substitution"


def test_validate_flags_old_runs_that_ignored_frame(binary, tmp_path):
    """Pre-2.4 runs placed residues as if the first CDS had frame 0. Simulate
    one by dropping cds_start_phase and shifting the domain by one base."""
    cds_seq = "GA" + "".join(CODONS[:19])
    gtf, fa = build(tmp_path, chrom="chrP", strand="+",
                    exons=[(51, 80), (121, 170)], cds=[(52, 80), (121, 150)],
                    cds_seq=cds_seq, first_phase=2)
    idx = index(binary, gtf, tmp_path)
    out = tmp_path / "out"
    run_mapping(binary, idx, "ENSPT\t2\t4\tD\n", out)

    summary = read_tsv(out / "domain_mapping_summary.tsv")
    for r in summary:
        del r["cds_start_phase"]
    write_tsv(out / "domain_mapping_summary.tsv", summary)
    # Old runs (before v9) also carry the domain interval of a coding row as
    # domain_overlap_genomic_start/_end; validate reads it when present.
    segments = read_tsv(out / "domain_cds_segments.tsv")
    assert "domain_overlap_genomic_start" not in segments[0]
    for r in segments:
        dom = r["overlaps_domain"] == "coding_overlap"
        if dom:
            assert (r["feature_genomic_start"], r["feature_genomic_end"]) == ("54", "62")
        r["domain_overlap_genomic_start"] = "55" if dom else "NA"
        r["domain_overlap_genomic_end"] = "63" if dom else "NA"
    write_tsv(out / "domain_cds_segments.tsv", segments)

    pep = protein_fasta(tmp_path, "X" + fv.translate("".join(CODONS[:19])))
    proteins, domains = run_validate(out, fa, pep)
    assert "fits_with_codon_lead_1" in proteins[0]["notes"]
    assert domains["D"]["map_vs_protein"] != "ok"


def test_short_space_is_an_intron(binary, tmp_path):
    """v14: a 1-nt space between exon lines is an intron in map's tables (no
    gap rows, no n_transcript_gaps, no --short-intron-nt); validate still
    aligns it with the exons (SHORT_GAP_NT, test_gap_bases_are_aligned)."""
    cds_seq = "ATG" + "".join(CODONS[:9])
    gtf, fa = build(tmp_path, chrom="chrG", strand="+",
                    exons=[(10, 30), (32, 60)], cds=[(10, 30), (32, 40)],
                    cds_seq=cds_seq)
    idx = index(binary, gtf, tmp_path)
    out = tmp_path / "out"
    run_mapping(binary, idx, "ENSPT\t1\t5\tD\n", out)
    assert "n_transcript_gaps" not in summary_by_id(out)["D"]
    iso = read_tsv(out / "isoform_structure.tsv")
    assert [(r["feature_type"], r["feature_genomic_start"], r["feature_length_nt"])
            for r in iso if r["feature_type"] in ("gap", "intron")] == [("intron", "31", "1")]
    assert [r["feature_genomic_start"] for r in read_tsv(out / "domain_introns.tsv")] == ["31"]
    # validate reads it as a piece to align with the exons
    queries, has_utr = fv.read_run(str(out), True)
    assert (31, 31, "gap") in queries[0].exons


def test_compare_tolerates_known_translation_quirks():
    assert fv.compare("LAKUW", "MAKUW").status == "ok"            # non-ATG start
    assert fv.compare("MAK*W", "MAKUW").notes == {"selenocysteine"}
    assert fv.compare("XAKRW", "MAKRW").status == "ok"            # partial codon
    assert fv.compare("MAKRW", "MAKWW").status == "substitution"
    nonsense = fv.compare("MAK*W", "MAKRW")                       # one stop codon
    assert (nonsense.status, nonsense.notes) == ("substitution", {"premature_stop"})
    garbled = fv.compare("MAFLE*W", "MAKRWTW")                    # every residue differs
    assert (garbled.status, garbled.notes) == ("substitution", {"premature_stop"})


# --------------------------------------------------------------------------- #
# --transcripts: correction through the transcript/genome alignment
# --------------------------------------------------------------------------- #

def genome_seq(fa):
    return "".join(l.strip() for l in fa.read_text().splitlines()[1:])


def exon_seq(genome, exons):
    return "".join(genome[s - 1:e] for s, e in sorted(exons))


def transcript_fasta(tmp_path, seq, tid="ENSTT"):
    path = tmp_path / "rna.fa"
    path.write_text(f">{tid}.1 mRNA\n{seq}\n")
    return path


def run_tx(out, genome, rna, *extra):
    fv.main(["--results", str(out), "--genome", str(genome),
             "--transcripts", str(rna), *map(str, extra)])
    tx = read_tsv(out / "validation_transcripts.tsv")
    adj = {r["input_id"]: r for r in read_tsv(out / "validation_summary.tsv")}
    return tx, adj


def insertion_case(binary, tmp_path):
    """mRNA carries one base the genome lacks, inside codon 7."""
    mrna = "ATG" + "".join(CODONS[:14])
    genome_cds = mrna[:19] + mrna[20:]
    exons = [(10, 50), (100, 160)]
    gtf, fa = build(tmp_path, chrom="chrI", strand="+", exons=exons,
                    cds=[(20, 50), (100, 112)], cds_seq=genome_cds)
    ex = exon_seq(genome_seq(fa), exons)
    rna = transcript_fasta(tmp_path, ex[:10 + 19] + mrna[19] + ex[10 + 19:])
    return index(binary, gtf, tmp_path), fa, rna


def test_transcripts_correct_an_mrna_insertion(binary, tmp_path):
    idx, fa, rna = insertion_case(binary, tmp_path)
    out = tmp_path / "out"
    run_mapping(binary, idx, "ENSPT\t2\t5\tD_UP\nENSPT\t9\t14\tD_DOWN\n", out)
    pep = protein_fasta(tmp_path, fv.translate("ATG" + "".join(CODONS[:14])))
    tx, adj = run_tx(out, fa, rna, "--proteins", pep)

    assert tx[0]["genome_vs_mrna"] == "cds_indel"
    assert adj["D_DOWN"]["corrected_vs_protein"] == "ok"
    assert tx[0]["cds_transcript_only_nt"] == "1"
    assert tx[0]["first_coordinate_shift_aa"] == "7"
    assert tx[0]["cds_ambiguous_repeat"] == "true"     # the extra G sits in a GG run
    assert adj["D_UP"]["coordinate_status"] == "unchanged"
    # fastCDS put residues 9-14 one base too far downstream.
    assert adj["D_DOWN"]["original_blocks"] == "44-50,100-110"
    assert adj["D_DOWN"]["corrected_blocks"] == "43-50,100-109"
    assert adj["D_DOWN"]["coordinate_status"] == "adjusted"
    assert adj["D_DOWN"]["mrna_vs_genome_aa_changes"] == "NA"
    bed = (out / "validation_summary.bed").read_text().splitlines()
    assert any(l.startswith("chrI\t42\t109\tD_DOWN") for l in bed)
    # The extra mRNA base, placed between its two flanking genome bases.
    diff = read_tsv(out / "validation_differences.tsv")
    assert len(diff) == 1
    assert {k: diff[0][k] for k in ("region", "kind", "genomic_start", "genomic_end",
                                    "genome_allele", "transcript_allele", "residue",
                                    "ambiguous_repeat")} == {
        "region": "CDS", "kind": "transcript_insertion", "genomic_start": "39",
        "genomic_end": "40", "genome_allele": "-", "transcript_allele": "G",
        "residue": "7", "ambiguous_repeat": "true"}


def test_transcripts_report_substitution_without_moving(binary, tmp_path):
    cds_seq = "ATG" + "".join(CODONS[:14])
    exons = [(10, 50), (100, 160)]
    gtf, fa = build(tmp_path, chrom="chrS", strand="+", exons=exons,
                    cds=[(20, 50), (100, 113)], cds_seq=cds_seq)
    ex = list(exon_seq(genome_seq(fa), exons))
    ex[10 + 10] = "G"                    # codon 4: AAA (K) -> AGA (R) in the mRNA
    rna = transcript_fasta(tmp_path, "".join(ex))
    out = tmp_path / "out"
    run_mapping(binary, index(binary, gtf, tmp_path), "ENSPT\t2\t6\tD\n", out)
    tx, adj = run_tx(out, fa, rna)
    assert tx[0]["genome_vs_mrna"] == "cds_substitution"
    assert (adj["D"]["coordinate_status"], adj["D"]["substituted_nt"]) == ("unchanged", "1")
    assert adj["D"]["corrected_blocks"] == adj["D"]["original_blocks"]
    assert adj["D"]["mrna_vs_genome_aa_changes"] == "R4K"           # transcript R, genome K
    diff = read_tsv(out / "validation_differences.tsv")
    assert [(d["kind"], d["genomic_start"], d["genome_allele"], d["transcript_allele"],
             d["residue"]) for d in diff] == [("substitution", "30", "A", "G", "4")]


def test_programmed_frameshift_is_not_corrected(binary, tmp_path):
    """+1 ribosomal frameshift (OAZ1-like): the annotated CDS skips a base that
    is in both the genome and the mRNA. That is not a discrepancy; the mRNA
    here also carries a poly(A) tail, so it is aligned rather than identical."""
    cds_seq = "ATG" + "".join(CODONS[:16])           # 21 + 30 nt around the skip
    exons = [(10, 80)]
    gtf, fa = build(tmp_path, chrom="chrF", strand="+", exons=exons,
                    cds=[(20, 40), (42, 71)], cds_seq=cds_seq)
    rna = transcript_fasta(tmp_path, exon_seq(genome_seq(fa), exons) + "A" * 15)
    pep = protein_fasta(tmp_path, fv.translate(cds_seq))
    out = tmp_path / "out"
    run_mapping(binary, index(binary, gtf, tmp_path), "ENSPT\t9\t12\tD\n", out)
    tx, adj = run_tx(out, fa, rna, "--proteins", pep)
    assert adj["D"]["original_blocks"] == "45-56"
    assert adj["D"]["coordinate_status"] == "unchanged"
    assert adj["D"]["corrected_blocks"] == "45-56"
    assert tx[0]["mrna_vs_protein"] == "ok"


def test_gap_bases_are_aligned(binary, tmp_path):
    """A 1-nt gap between two CDS pieces (genomic 31). If the mRNA lacks that
    base, coordinates stay. If the mRNA has it (plus two more bases, as NCBI
    annotates some GRCh37 models), it is coding and gets its genomic
    coordinate."""
    cds_seq = "ATG" + "".join(CODONS[:9])
    exons = [(10, 30), (32, 60)]
    gtf, fa = build(tmp_path, chrom="chrG", strand="+", exons=exons,
                    cds=[(10, 30), (32, 40)], cds_seq=cds_seq)
    g = genome_seq(fa)
    out = tmp_path / "out"
    run_mapping(binary, index(binary, gtf, tmp_path), "ENSPT\t1\t5\tA\nENSPT\t8\t10\tB\n", out)

    tx, adj = run_tx(out, fa, transcript_fasta(tmp_path, g[9:30] + g[31:60]))
    diff = read_tsv(out / "validation_differences.tsv")
    assert [(d["kind"], d["genomic_start"], d["genomic_end"]) for d in diff] == [
        ("transcript_deletion", "31", "31")]
    assert adj["B"]["coordinate_status"] == "unchanged"

    tx, adj = run_tx(out, fa, transcript_fasta(tmp_path, g[9:31] + "GA" + g[31:60]))
    diff = read_tsv(out / "validation_differences.tsv")
    assert [(d["kind"], d["genomic_start"], d["genomic_end"], d["transcript_allele"])
            for d in diff] == [("transcript_insertion", "31", "32", "GA")]
    assert adj["A"]["coordinate_status"] == "unchanged"
    assert adj["B"]["original_blocks"] == "32-40"
    assert adj["B"]["corrected_blocks"] == "31-37"


def test_transcripts_with_cds_only_run(binary, tmp_path):
    """--output coding has no UTR rows: the structure is regenerated from the
    run's annotation (run_metadata.json) and the whole mRNA aligned; without
    the metadata (a run from before 2.5.0) validate asks for --index."""
    idx, fa, rna = insertion_case(binary, tmp_path)
    out = tmp_path / "out"
    run_mapping(binary, idx, "ENSPT\t9\t14\tD_DOWN\n", out, output_kind="coding")
    tx, adj = run_tx(out, fa, rna)
    assert "aligned_on" not in tx[0]
    assert (tx[0]["genome_vs_mrna"], tx[0]["mrna_unaligned_terminal_nt"]) == ("cds_indel", "0")
    assert adj["D_DOWN"]["corrected_blocks"] == "43-50,100-109"
    assert (out / "validate_work" / "structure" / "isoform_structure.tsv").exists()
    (out / "run_metadata.json").unlink()
    with pytest.raises(SystemExit, match="isoform_structure.tsv.*--index"):
        run_tx(out, fa, rna)
    tx, adj = run_tx(out, fa, rna, "--index", idx)
    assert adj["D_DOWN"]["corrected_blocks"] == "43-50,100-109"


def test_any_map_output_with_index(binary, tmp_path):
    """--output span has no feature table; validate re-derives it from the
    run's annotation (run_metadata.json) or from --index."""
    idx, fa, rna = insertion_case(binary, tmp_path)
    out = tmp_path / "out"
    run_mapping(binary, idx, "ENSPT\t9\t14\tD_DOWN\n", out, output_kind="span")
    tx, adj = run_tx(out, fa, rna)
    assert adj["D_DOWN"]["corrected_blocks"] == "43-50,100-109"
    (out / "run_metadata.json").unlink()
    with pytest.raises(SystemExit):
        run_tx(out, fa, rna)
    tx, adj = run_tx(out, fa, rna, "--index", idx)
    assert adj["D_DOWN"]["corrected_blocks"] == "43-50,100-109"


def test_chrom_alias_and_clear_errors(binary, tmp_path):
    cds_seq = "ATG" + "".join(CODONS[:9])
    gtf, fa = build(tmp_path, chrom="NC_TEST.1", strand="+", exons=[(10, 60)],
                    cds=[(20, 49)], cds_seq=cds_seq)
    fa.write_text(fa.read_text().replace(">NC_TEST.1", ">chrT"))
    out = tmp_path / "out"
    run_mapping(binary, index(binary, gtf, tmp_path), "ENSPT\t1\t5\tD\n", out)
    pep = protein_fasta(tmp_path, fv.translate(cds_seq))

    with pytest.raises(SystemExit, match="chromosomes"):
        run_validate(out, fa, pep)
    alias = tmp_path / "alias.txt"
    alias.write_text("NC_TEST.1\tchrT\n")
    fv.main(["--results", str(out), "--genome", str(fa), "--proteins", str(pep),
             "--chrom-alias", str(alias)])
    assert read_tsv(out / "validation_transcripts.tsv")[0]["genome_vs_protein"] == "ok"

    wrong = tmp_path / "wrong.fa"
    wrong.write_text(">NP_000001.1\nMAKR\n")
    with pytest.raises(SystemExit, match="protein ids"):
        fv.main(["--results", str(out), "--genome", str(fa), "--proteins", str(wrong),
                 "--chrom-alias", str(alias)])


def test_map_explains_foreign_ids(binary, with_tags_index, tmp_path):
    """UniProt accessions against an Ensembl-style index: nothing can map."""
    bed = tmp_path / "q.bed"
    bed.write_text("P04637\t1\t10\nQ9Y6K9\t5\t20\n")
    proc = subprocess.run([str(binary), "map", "--index", str(with_tags_index),
                           "--bed", str(bed), "--out-dir", str(tmp_path / "o")],
                          capture_output=True, text=True)
    assert proc.returncode == 3
    assert "UniProt accession" in proc.stderr
    assert "prepare_from_uniprot_features" in proc.stderr


# --------------------------------------------------------------------------- #
# Discordant stretches, equivalent placements, --alignments
# --------------------------------------------------------------------------- #

def test_discordant_stretch_is_aligned_not_paired_off():
    """SHANK3 exon 12 on GRCh38 (NM_001372044.2): 39 mRNA-only bases, then
    CCCGG where the genome has CTCGGTT. NCBI aligns 39I 1= 1X 3= 2D. Pairing
    the first 7 bases off would report 6 false substitutions and count the
    genome-only TT as coding."""
    left = "ATGAAACCCGGGTTTAAACCCGGGTTT"
    right = "GATTACAGATTACAGATTACAGATTACA"
    n = len(left)
    _, events = fv.align(left + "CTCGGTT" + right, left + "A" * 39 + "CCCGG" + right)
    assert [(e.kind, e.g, e.t, e.n) for e in events] == [
        ("ins", n, n, 39), ("sub", n + 1, n + 40, 1), ("del", n + 5, n + 44, 2)]
    assert not any(e.ambiguous for e in events)


def test_nearby_substitutions_stay_separate():
    """Two SNVs 4 bases apart are two 1-nt substitutions, not one 5-nt block."""
    G = "ATGGCTCGTAAAGATTGTTGGAAACAGGAAGGTCATATTCTGAAG"
    T = list(G)
    T[10], T[14] = "C", "A"
    _, events = fv.align(G, "".join(T))
    assert [(e.kind, e.g, e.n) for e in events] == [("sub", 10, 1), ("sub", 14, 1)]


def test_tied_alignments_put_the_gap_3prime():
    """RXRB on an MHC alt haplotype (NM_001270401.2): genome CC where the
    mRNA has T. "Mismatch then deletion" and "deletion then mismatch" score
    the same; NCBI (and HGVS) put the gap 3'."""
    G = "CGCCGCCCCCCCCC" + "ATCTCTTCCTGTGACGGATTACAGG"
    T = "CGCCGCCCCCCCT" + "ATCTCTTCCTGTGACGGATTACAGG"
    _, events = fv.align(G, T)
    assert [(e.kind, e.g, e.t, e.n) for e in events] == [("sub", 12, 12, 1), ("del", 13, 13, 1)]


def test_indel_in_repeat_reports_every_equivalent_placement():
    left, right = "ATGCTCAAAGATTGT", "CTCGTAAAGATTGTTGGAAACAG"
    n = len(left)
    _, events = fv.align(left + "GGA" * 4 + right, left + "GGA" * 3 + right)
    (e,) = events
    assert (e.kind, e.g, e.n) == ("del", n + 9, 3)          # 3'-most (HGVS)
    assert (e.lo, e.hi, e.ambiguous) == (n, n + 9, True)    # any of the 4 copies


def write_bam(path, contigs, records):
    """Minimal BAM: a header naming `contigs` [(name, length)], then records
    (name, flag, contig index, 1-based pos, CIGAR, SEQ). Plain gzip is
    enough: the reader decompresses the stream, it needs no BGZF index."""
    out = bytearray(b"BAM\x01" + struct.pack("<ii", 0, len(contigs)))
    for name, length in contigs:
        raw = name.encode() + b"\0"
        out += struct.pack("<i", len(raw)) + raw + struct.pack("<i", length)
    codes = "=ACMGRSVTWYHKDBN"
    for name, flag, ref, pos, cigar, seq in records:
        ops = [(int(n), "MIDNSHP=X".index(op)) for n, op in re.findall(r"(\d+)(\D)", cigar)]
        raw = name.encode() + b"\0"
        packed = bytes((codes.index(seq[k]) << 4)
                       | (codes.index(seq[k + 1]) if k + 1 < len(seq) else 0)
                       for k in range(0, len(seq), 2))
        body = (struct.pack("<iiBBHHHiiii", ref, pos - 1, len(raw), 255, 0, len(ops),
                            flag, len(seq), -1, -1, 0)
                + raw + b"".join(struct.pack("<I", n << 4 | op) for n, op in ops)
                + packed + b"\xff" * len(seq))
        out += struct.pack("<i", len(body)) + body
    path.write_bytes(gzip.compress(bytes(out)))


def diff_rows(out, *keys):
    return [tuple(d[k] for k in keys) for d in read_tsv(out / "validation_differences.tsv")]


def test_alignments_file_placement_is_kept(binary, tmp_path):
    """The genome has four GGA codons where the mRNA has three, so any copy
    can be the deleted one (ALMS1-like). validate's own alignment deletes
    the last copy (HGVS); NCBI's BAM deletes the first. With --alignments the
    record's placement is used, and both report the same equivalent span."""
    cds_seq = "ATG" + "GGA" * 4 + "".join(CODONS[:10])
    exons = [(11, 90)]
    gtf, fa = build(tmp_path, chrom="chrR", strand="+", exons=exons,
                    cds=[(21, 65)], cds_seq=cds_seq)
    ex = exon_seq(genome_seq(fa), exons)
    mrna = ex[:13] + ex[16:]                       # drop genome 24-26
    out = tmp_path / "out"
    run_mapping(binary, index(binary, gtf, tmp_path),
                "ENSPT\t2\t4\tD_REP\nENSPT\t6\t10\tD_DOWN\n", out)
    rna = transcript_fasta(tmp_path, mrna)
    bam = tmp_path / "alns.bam"
    write_bam(bam, [("chrR", 400)], [("ENSTT.1", 0, 0, 11, "13=3D64=", mrna)])
    keys = ("kind", "genomic_start", "genomic_end", "genome_allele",
            "equivalent_start", "equivalent_end", "ambiguous_repeat")

    tx, adj = run_tx(out, fa, rna)
    assert tx[0]["alignment_source"] == "internal"
    assert diff_rows(out, *keys) == [
        ("transcript_deletion", "34", "36", "GAG", "24", "36", "true")]
    assert adj["D_REP"]["corrected_blocks"] == "24-32"
    assert adj["D_DOWN"]["corrected_blocks"] == "39-53"

    tx, adj = run_tx(out, fa, rna, "--alignments", bam)
    assert tx[0]["alignment_source"] == "file"
    assert diff_rows(out, *keys) == [
        ("transcript_deletion", "24", "26", "GGA", "24", "36", "true")]
    assert adj["D_REP"]["corrected_blocks"] == "27-35"
    assert adj["D_REP"]["coordinate_status"] == "adjusted"
    assert adj["D_DOWN"]["corrected_blocks"] == "39-53"

    # Without --transcripts the mRNA is read from the records.
    fv.main(["--results", str(out), "--genome", str(fa), "--alignments", str(bam)])
    assert read_tsv(out / "validation_transcripts.tsv")[0]["alignment_source"] == "file"
    adj = {r["input_id"]: r for r in read_tsv(out / "validation_summary.tsv")}
    assert adj["D_REP"]["corrected_blocks"] == "27-35"


def test_alignments_sam_minus_strand_and_fallbacks(binary, tmp_path):
    """Minus-strand transcript with one extra mRNA base, given as SAM with M
    operations. A record on another contig is ignored; a record whose SEQ is
    not the --transcripts sequence, or no record, falls back to validate's
    own alignment and says why."""
    cds_seq = "ATG" + "".join(CODONS[:19])
    gtf, fa = build(tmp_path, chrom="chrN", strand="-", exons=[(101, 140), (201, 260)],
                    cds=[(201, 250), (131, 140)], cds_seq=cds_seq)
    g = genome_seq(fa)
    ex = fv.revcomp(g[200:260]) + fv.revcomp(g[100:140])
    extra = next(b for b in "ACGT" if b not in (ex[29], ex[30]))
    mrna = ex[:30] + extra + ex[30:]               # between genome 231 and 230
    out = tmp_path / "out"
    run_mapping(binary, index(binary, gtf, tmp_path), "ENSPT\t9\t12\tD\n", out)
    rna = transcript_fasta(tmp_path, mrna)

    tx, adj = run_tx(out, fa, rna)
    assert adj["D"]["coordinate_status"] == "adjusted"
    internal = adj["D"]["corrected_blocks"]

    sam = tmp_path / "alns.sam"
    rec = "{name}\t16\t{contig}\t101\t60\t40M60N30M1I30M\t*\t0\t0\t{seq}\t*\n"
    sam.write_text("@HD\tVN:1.6\n"
                   + rec.format(name="ENSTT.1", contig="chrOther", seq=fv.revcomp(mrna))
                   + rec.format(name="ENSTT.1", contig="chrN", seq=fv.revcomp(mrna)))
    tx, adj = run_tx(out, fa, rna, "--alignments", sam)
    assert tx[0]["alignment_source"] == "file"
    assert adj["D"]["corrected_blocks"] == internal
    assert diff_rows(out, "kind", "genomic_start", "genomic_end", "transcript_allele",
                     "residue", "ambiguous_repeat") == [
        ("transcript_insertion", "230", "231", fv.revcomp(extra), "7", "false")]

    other = mrna[:50] + ("A" if mrna[50] != "A" else "C") + mrna[51:]
    sam.write_text(rec.format(name="ENSTT.1", contig="chrN", seq=fv.revcomp(other)))
    tx, adj = run_tx(out, fa, rna, "--alignments", sam)
    assert tx[0]["alignment_source"] == "internal:sequence_differs"
    assert adj["D"]["corrected_blocks"] == internal

    sam.write_text(rec.format(name="ENSTX.1", contig="chrN", seq=fv.revcomp(mrna)))
    tx, _ = run_tx(out, fa, rna, "--alignments", sam)
    assert tx[0]["alignment_source"] == "internal:not_in_file"


def test_refseq_placement_uses_the_sequence_of_its_accession(tmp_path):
    assert fv.base_transcript_id("NM_001372044_1") == "NM_001372044"
    assert fv.base_transcript_id("NM_001372044") == "NM_001372044"
    assert fv.base_transcript_id("ENST00000381192_PAR_Y") == "ENST00000381192_PAR_Y"
    assert fv.resolve_transcript_id("NM_1_1", {"NM_1": "ACGT"}) == "NM_1"
    assert fv.resolve_transcript_id("NM_1_1", {"NM_1_1": "ACGT"}) == "NM_1_1"


def test_refseq_placement_on_another_contig_is_aligned(binary, tmp_path):
    """NM_x.2 on chrA and its placement NM_x.2_1 on a patch (chrB) share the
    protein id and the mRNA (rna.fna has NM_x.2 only). Both are aligned,
    each with its own exon structure."""
    cds = "ATG" + "".join(CODONS[:9])                        # 30 nt
    region = "C" * 10 + cds + "C" * 20                        # exon 11..70
    seq = "C" * 10 + region + "C" * 130                       # 200 nt contigs
    fa = tmp_path / "genome.fa"
    fa.write_text(f">chrA\n{seq}\n>chrB\nGGGGG{seq}\n")
    lines = []
    for chrom, tid, off in (("chrA", "NM_000009.2", 0), ("chrB", "NM_000009.2_1", 5)):
        attrs = (f'gene_id "TST"; transcript_id "{tid}"; gene_name "TST"; '
                 'protein_id "NP_000009.1";')
        lines += [f"{chrom}\tt\ttranscript\t{11 + off}\t{70 + off}\t.\t+\t.\t{attrs}",
                  f"{chrom}\tt\texon\t{11 + off}\t{70 + off}\t.\t+\t.\t{attrs}",
                  f"{chrom}\tt\tCDS\t{21 + off}\t{50 + off}\t.\t+\t0\t{attrs}"]
    gtf = tmp_path / "t.gtf"
    gtf.write_text("\n".join(lines) + "\n")
    out = tmp_path / "out"
    run_mapping(binary, index(binary, gtf, tmp_path),
                "NP_000009.1\t2\t5\tPRIMARY\nNM_000009.2_1\t2\t5\tPLACEMENT\n", out)
    rna = transcript_fasta(tmp_path, region, tid="NM_000009")
    tx, adj = run_tx(out, fa, rna)
    assert {(t["transcript_id"], t["chrom"], t["fasta_transcript_id"], t["genome_vs_mrna"]) for t in tx} == {
        ("NM_000009", "chrA", "NM_000009", "identical"),
        ("NM_000009_1", "chrB", "NM_000009", "identical")}
    assert adj["PLACEMENT"]["corrected_blocks"] == "29-40"
    assert adj["PRIMARY"]["corrected_blocks"] == "24-35"


def placements_case(binary, tmp_path):
    """NM_000010.1 on chrA, where the reference carries another allele in
    codon 5 (GAT -> GAA, D5E), and its placement NM_000010.1_1 on a fix patch
    (chrP) that carries the mRNA's allele. The query names the protein, so
    `map` places it on chrA (the first placement in the annotation)."""
    cds = "ATG" + "".join(CODONS[:9])                        # MARKDCWKQE
    region = "C" * 10 + cds + "C" * 20                        # exon 11..70, CDS 21..50
    good = "C" * 10 + region + "C" * 130
    bad = good[:34] + "A" + good[35:]                         # genome 35: GAT -> GAA
    fa = tmp_path / "genome.fa"
    fa.write_text(f">chrA\n{bad}\n>chrP\nGGGGG{good}\n")
    lines = []
    for chrom, tid, off in (("chrA", "NM_000010.1", 0), ("chrP", "NM_000010.1_1", 5)):
        attrs = (f'gene_id "TST"; transcript_id "{tid}"; gene_name "TST"; '
                 'protein_id "NP_000010.1";')
        lines += [f"{chrom}\tt\ttranscript\t{11 + off}\t{70 + off}\t.\t+\t.\t{attrs}",
                  f"{chrom}\tt\texon\t{11 + off}\t{70 + off}\t.\t+\t.\t{attrs}",
                  f"{chrom}\tt\tCDS\t{21 + off}\t{50 + off}\t.\t+\t0\t{attrs}"]
    gtf = tmp_path / "t.gtf"
    gtf.write_text("\n".join(lines) + "\n")
    out = tmp_path / "out"
    run_mapping(binary, index(binary, gtf, tmp_path), "NP_000010.1\t3\t6\tD\n", out)
    rna = transcript_fasta(tmp_path, region, tid="NM_000010")
    pep = protein_fasta(tmp_path, fv.translate(cds), pid="NP_000010")
    return out, fa, rna, pep, gtf


def test_other_placements_are_checked(binary, tmp_path):
    out, fa, rna, pep, _ = placements_case(binary, tmp_path)
    fv.main(["--results", str(out), "--genome", str(fa), "--transcripts", str(rna),
             "--proteins", str(pep)])
    tx = read_tsv(out / "validation_transcripts.tsv")
    assert [(t["transcript_id"], t["chrom"], t["genome_vs_mrna"], t["n_placements"],
             t["n_placements_matching_cds"], t["n_placements_unchecked_cds"]) for t in tx] == [
        ("NM_000010", "chrA", "cds_substitution", "1", "1", "0")]
    assert [(p["chrom"], p["genome_vs_protein"], p["n_placements"], p["n_placements_matching_protein"],
             p["n_placements_unchecked_protein"]) for p in tx] == [("chrA", "substitution", "1", "1", "0")]
    placements = read_tsv(out / "validation_transcripts_placements.tsv")
    assert len(placements) == 1
    c = placements[0]
    # Each placement is a validation_transcripts row of its own, tied to the run's
    # placement by placement_of.
    assert (c["placement_of"], c["transcript_id"], c["chrom"], c["strand"]) == (
        "NM_000010", "NM_000010_1", "chrP", "+")
    assert (c["genome_vs_mrna"], c["genome_vs_protein"], c["mrna_vs_protein"]) == (
        "identical", "ok", "ok")
    assert (c["n_placements"], c["n_placements_matching_cds"], c["n_placements_unchecked_protein"]) == (
        "NA", "NA", "NA")
    assert list(c) == fv.PLACEMENT_TRANSCRIPT_HEADER
    # Residues 3-6: chrA 27-38 (genome encodes E5), chrP 32-43, nothing to correct.
    adj = {r["input_id"]: r for r in read_tsv(out / "validation_summary.tsv")}
    assert (adj["D"]["coordinate_status"], adj["D"]["corrected_blocks"]) == ("unchanged", "27-38")
    on_placement = read_tsv(out / "validation_summary_placements.tsv")
    assert [(r["input_id"], r["chrom"], r["coordinate_status"], r["corrected_blocks"],
             r["map_vs_protein"]) for r in on_placement] == [("D", "chrP", "unchanged", "32-43", "ok")]


def test_placement_on_a_contig_missing_from_the_genome(binary, tmp_path, capsys):
    """Index with the patch, genome FASTA without it (primary assembly)."""
    out, fa, rna, pep, _ = placements_case(binary, tmp_path)
    primary = tmp_path / "primary.fa"
    primary.write_text(fa.read_text().split(">chrP")[0])
    fv.main(["--results", str(out), "--genome", str(primary), "--transcripts", str(rna),
             "--proteins", str(pep), "--out-dir", str(tmp_path / "v")])
    c = read_tsv(tmp_path / "v" / "validation_transcripts_placements.tsv")[0]
    assert (c["genome_vs_mrna"], c["genome_vs_protein"]) == (
        "contig_not_in_genome", "contig_not_in_genome")
    tx = read_tsv(tmp_path / "v" / "validation_transcripts.tsv")[0]
    assert (tx["n_placements"], tx["n_placements_matching_cds"], tx["n_placements_unchecked_cds"]) == ("1", "0", "1")       # listed, not evaluable
    assert (tx["n_placements_matching_protein"], tx["n_placements_unchecked_protein"]) == ("0", "1")
    assert "on contigs missing from the genome FASTA" in capsys.readouterr().err


def test_no_placements_flag_and_annotation_listing(binary, tmp_path):
    out, fa, rna, _, gtf = placements_case(binary, tmp_path)
    fv.main(["--results", str(out), "--genome", str(fa), "--transcripts", str(rna),
             "--no-placements", "--out-dir", str(tmp_path / "v")])
    assert not (tmp_path / "v" / "validation_transcripts_placements.tsv").exists()
    assert not (tmp_path / "v" / "validation_summary_placements.tsv").exists()
    tx = read_tsv(tmp_path / "v" / "validation_transcripts.tsv")[0]
    assert (tx["n_placements"], tx["n_placements_matching_cds"], tx["n_placements_unchecked_cds"]) == ("NA", "NA", "NA")    # not checked
    # No --proteins: the protein columns are NA.
    assert (tx["genome_vs_protein"], tx["n_placements_matching_protein"],
            tx["n_placements_unchecked_protein"]) == ("NA", "NA", "NA")
    # The index and the GTF list the same placements.
    expected = {"NM_000010": ("chrA", "NM_000010.1"), "NM_000010_1": ("chrP", "NM_000010.1_1")}
    assert fv.annotation_transcripts(str(gtf)) == expected
    from_index = fv.annotation_transcripts(str(tmp_path / "t.idx"))
    assert {k: v[0] for k, v in from_index.items()} == {k: v[0] for k, v in expected.items()}


def test_no_copies_is_not_an_option(tmp_path, capsys):
    """--no-copies was renamed --no-placements before 2.5.0 was tagged, with
    no alias: argparse refuses it as an unknown option."""
    with pytest.raises(SystemExit) as exc:
        fv.main(["--results", str(tmp_path), "--genome", str(tmp_path / "g.fa"),
                 "--no-copies"])
    assert exc.value.code == 2
    assert "unrecognized arguments: --no-copies" in capsys.readouterr().err


def test_placement_cut_by_the_end_of_its_contig_is_partial(binary, tmp_path):
    """A placement whose contig ends inside the gene: what it covers matches the
    mRNA, but the mRNA continues past the placement's last exon (an alt locus
    that holds only part of the gene). v14/06: no protein frame and no
    annotated stop before the cut, so the end may be coding: cds_unaligned
    (the `partial` placement status is gone)."""
    cds = "ATG" + "".join(CODONS[:9])
    region = "C" * 10 + cds + "C" * 20 + "AAAAA"             # mRNA with a poly(A) tail
    seq = "C" * 10 + region[:-5] + "C" * 130
    cut = "C" * 10 + region[:45]                              # placement contig ends in the 3' UTR
    fa = tmp_path / "genome.fa"
    fa.write_text(f">chrA\n{seq}\n>chrP\n{cut}\n")
    lines = []
    for chrom, tid, exon, cdsr in (("chrA", "NM_000011.1", (11, 70), (21, 50)),
                                   ("chrP", "NM_000011.1_1", (11, 55), (21, 50))):
        attrs = (f'gene_id "TST"; transcript_id "{tid}"; gene_name "TST"; '
                 'protein_id "NP_000011.1";')
        lines += [f"{chrom}\tt\texon\t{exon[0]}\t{exon[1]}\t.\t+\t.\t{attrs}",
                  f"{chrom}\tt\tCDS\t{cdsr[0]}\t{cdsr[1]}\t.\t+\t0\t{attrs}"]
    gtf = tmp_path / "t.gtf"
    gtf.write_text("\n".join(lines) + "\n")
    out = tmp_path / "out"
    run_mapping(binary, index(binary, gtf, tmp_path), "NP_000011.1\t2\t5\tD\n", out)
    rna = transcript_fasta(tmp_path, region, tid="NM_000011")
    fv.main(["--results", str(out), "--genome", str(fa), "--transcripts", str(rna)])
    tx = read_tsv(out / "validation_transcripts.tsv")[0]
    assert (tx["genome_vs_mrna"], tx["mrna_unaligned_terminal_nt"]) == ("identical", "0")   # poly(A) only
    c = read_tsv(out / "validation_transcripts_placements.tsv")[0]
    assert (c["genome_vs_mrna"], c["mrna_unaligned_terminal_nt"]) == ("cds_unaligned", "15")
    assert (tx["n_placements"], tx["n_placements_matching_cds"], tx["n_placements_unchecked_cds"]) == ("1", "0", "0")       # neither matching nor unchecked


def test_substitutions_against_the_protein_keep_the_coordinate_colour(binary, tmp_path):
    """The coordinates move through the alignment, and the protein disagrees
    on every residue of the domain: same length, so substitution, each
    position listed. The BED colour follows coordinate_status (red adjusted,
    grey unchanged); orange is left for indel and not_compared."""
    idx, fa, rna = insertion_case(binary, tmp_path)
    out = tmp_path / "out"
    run_mapping(binary, idx, "ENSPT\t2\t5\tD_UP\nENSPT\t9\t14\tD_DOWN\n", out)
    protein = fv.translate("ATG" + "".join(CODONS[:14]))
    pep = protein_fasta(tmp_path, protein[:8] + "WWWWWW" + protein[14:])
    _, adj = run_tx(out, fa, rna, "--proteins", pep)
    assert (adj["D_DOWN"]["coordinate_status"], adj["D_DOWN"]["corrected_vs_protein"]) == (
        "adjusted", "substitution")
    assert adj["D_UP"]["coordinate_status"] == "unchanged"
    bed = {f[3]: f[8] for f in (line.split("\t") for line in
                                (out / "validation_summary.bed").read_text().splitlines())}
    assert bed["D_DOWN"] == "220,50,47"
    # Not moved, and the protein disagrees there too: substitution, grey.
    pep = protein_fasta(tmp_path, protein[:1] + "WWWW" + protein[5:])
    _, adj = run_tx(out, fa, rna, "--proteins", pep)
    assert (adj["D_UP"]["coordinate_status"], adj["D_UP"]["corrected_vs_protein"]) == (
        "unchanged", "substitution")
    bed = {f[3]: f[8] for f in (line.split("\t") for line in
                                (out / "validation_summary.bed").read_text().splitlines())}
    assert (bed["D_UP"], bed["D_DOWN"]) == ("120,120,120", "220,50,47")   # grey, red
    assert adj["D_DOWN"]["coordinate_status"] == "adjusted"


def test_placement_key():
    assert fv.placement_key("NM_000010.1_1") == fv.placement_key("NM_000010.1") == "NM_000010"
    assert fv.placement_key("ENST00000381192.10_PAR_Y") == "ENST00000381192"
    assert fv.placement_key("ENST00000381192.10") == "ENST00000381192"
    assert fv.placement_key("XM_000001.3") == "XM_000001"


def test_minus1_frameshift_base_is_in_the_exon_once(tmp_path):
    """PEG10-like -1 ribosomal frameshift: CDS pieces 6-15 and 15-31 share
    the slippery A (GGGAAAC, genome 15). The mRNA matches the genome exactly
    (NCBI: 267= ... 10S). Taking the A from both pieces would give a false
    1-nt deletion, and the correction a frameshift."""
    S = "CCCCC" + "ATGGCTGGGAAACTCCCCGGCTAAGG" + "CCCCC"     # 36 nt, slippery A = 15
    fa = tmp_path / "genome.fa"
    fa.write_text(f">chrF\n{S}\n")
    q = fv.Query("D", "NP_1", "NM_1", "TST", "chrF", "+", 2, 6, 0,
                 rows=[fv.CdsRow(6, 15, 1, 10, True, 9, 15),
                       fv.CdsRow(15, 31, 11, 27, True, 15, 23)],
                 exons=[(1, 5, "five_prime_UTR"), (6, 15, "CDS"), (15, 31, "CDS"),
                        (32, 36, "three_prime_UTR")])
    genome = fv.Genome(str(fa))
    T = S + "A" * 10                                           # poly(A) tail
    tx = fv.align_transcript(q, genome, "chrF", T)
    assert tx.events == []
    aln = fv.Alignment("chrF", 1, 36, False, [("=", 36), ("S", 10)], 46)
    tx = fv.align_transcript(q, genome, "chrF", T, aln)
    assert (tx.source, tx.events) == ("file", [])
    assert fv.adjust_domain(q, tx, T, "chrF")["coordinate_status"] == "unchanged"


def test_validate_table_layout(binary, tmp_path):
    """Column names and order of the six tables (2.5.0): the domain rows of
    --proteins and --transcripts merged in validation_summary (map_ columns
    for the check at map's coordinates), the protein and transcript rows in
    validation_transcripts, the placements with the same columns; the
    intermediate map runs in validate_work/."""
    out, fa, rna, pep, _ = placements_case(binary, tmp_path)
    fv.main(["--results", str(out), "--genome", str(fa), "--transcripts", str(rna),
             "--proteins", str(pep)])
    head = lambda f: (out / f).read_text().split("\n", 1)[0].split("\t")
    for f, h in (("validation_summary.tsv", fv.SUMMARY_HEADER),
                 ("validation_summary_placements.tsv", fv.SUMMARY_HEADER),
                 ("validation_transcripts.tsv", fv.VALIDATION_TRANSCRIPT_HEADER),
                 ("validation_transcripts_placements.tsv", fv.PLACEMENT_TRANSCRIPT_HEADER),
                 ("validation_differences.tsv", fv.DIFFERENCE_HEADER)):
        assert head(f) == h, f
    assert (out / "validation_summary.bed").exists()
    assert (len(fv.SUMMARY_HEADER), len(fv.VALIDATION_TRANSCRIPT_HEADER),
            len(fv.PLACEMENT_TRANSCRIPT_HEADER)) == (24, 32, 33)
    gone = ("validation_proteins.tsv", "validation_domains.tsv", "adjusted_domains.tsv",
            "adjusted_domains.bed", "adjusted_domains_copies.tsv",
            "transcript_differences.tsv", "transcript_copies.tsv")
    assert not [f for f in gone if (out / f).exists()]
    assert (out / "validate_work" / "placements").is_dir()
    assert not [p.name for p in out.iterdir() if p.name.startswith("validate_")
                and p.name != "validate_work"]
    removed = {"status", "reference_id", "cds_start_phase", "reference_length_aa", "n_diff",
               "protein_status", "protein_first_diff", "fasta_id", "translation_vs_protein",
               "first_shifted_residue", "original_span", "corrected_span",
               "genome_nt_diffs", "copy_status", "n_placements_unchecked", "diff_positions"}
    assert not removed & set(fv.SUMMARY_HEADER)
    assert not (removed - {"diff_positions"}) & set(fv.VALIDATION_TRANSCRIPT_HEADER)
    assert "strand" in fv.DIFFERENCE_HEADER and "protein_id" not in fv.DIFFERENCE_HEADER
    a = read_tsv(out / "validation_summary.tsv")[0]
    t = read_tsv(out / "validation_transcripts.tsv")[0]
    assert (a["protein_id"], a["transcript_id"]) == (t["protein_id"], t["transcript_id"])
    assert (a["input_id"], a["map_vs_protein"], a["map_n_residue_diffs"], a["map_diff_positions"],
            a["original_blocks"]) == ("D", "substitution", "1", "D5E", "27-38")
    assert (a["corrected_genomic_start"], a["corrected_genomic_end"], a["corrected_blocks"]) == (
        "27", "38", "27-38")


def test_placement_counts_zero_and_cds_coverage():
    """placement_counts: a run transcript without placements gives (0, 0, 0); an
    identical / utr_only placement counts as matching the CDS, a cds_unaligned one
    (CDS not compared whole) does not (v14/06: no separate cds_aligned)."""
    res = fv.PlacementChecks({"T1": [("T1_1", "chrP", "+"), ("T1_2", "chrQ", "+"),
                                ("T1_3", "chrR", "+")]})
    row = lambda st: {"genome_vs_mrna": st, "mrna_unaligned_terminal_nt": 0}
    res.transcript = {"T1_1": row("identical"), "T1_2": row("cds_unaligned"), "T1_3": row("unalignable")}
    res.protein = {"T1_1": "ok", "T1_2": "ok"}
    tx = fv.placement_counts(res, "transcript")
    assert tx == {"T1": (3, 1, 1)}                 # T1_2: CDS not compared whole
    assert fv.placement_counts(res, "protein") == {"T1": (3, 2, 1)}   # T1_3: not_mapped
    assert fv._counts(tx, "T2") == (0, 0, 0) and fv._counts(None, "T1") == ("NA", "NA", "NA")


def test_unresolved_aa_positions_end_to_end(binary, tmp_path):
    """The mRNA base the genome lacks (codon 7) and a range past the CDS
    (residue 16 of a 15-residue mRNA protein) are unresolved, never truncated,
    and not listed as aa changes."""
    idx, fa, rna = insertion_case(binary, tmp_path)
    out = tmp_path / "out"
    run_mapping(binary, idx, "ENSPT\t5\t8\tD_INS\nENSPT\t13\t16\tD_END\n", out)
    pep = protein_fasta(tmp_path, fv.translate("ATG" + "".join(CODONS[:14])))
    _, adj = run_tx(out, fa, rna, "--proteins", pep)
    got = {k: (r["coordinate_status"], r["validate_completeness"], r["validate_incomplete_reason"],
               r["mrna_vs_genome_aa_changes"], r["unresolved_aa_positions"]) for k, r in adj.items()}
    assert got == {"D_INS": ("adjusted", "partial", "internal_unaligned", "NA", "7"),
                   "D_END": ("adjusted", "partial", "gtf_incomplete", "NA", "16")}


def test_same_length_differences_are_substitutions():
    """Same length: every difference is a substitution, however many or
    clustered (3 clustered here, as NM_001405664.1|11-20 A13D,L14M,A17E), with
    every position listed; another length is indel. Only indel and
    not_compared leave the BED orange."""
    cmp = fv.compare("MADMRAE", "MAALRAA", 1)
    assert (cmp.status, [f"{r}{p}{o}" for p, r, o in cmp.diffs]) == (
        "substitution", ["A3D", "L4M", "A7E"])
    assert fv.compare("MAKDCWKQEA", "MAKECWKQEA", 1).status == "substitution"
    assert fv.compare("MAKD", "MAKDC", 1).status == "indel"
    assert fv.UNCONFIRMED == ("indel", fv.NOT_COMPARED)


def test_indel_is_a_protein_length_difference():
    """compare()'s indel: the sequences differ in length, with or without a
    nucleotide indel behind it (here only the residues are given)."""
    cmp = fv.compare("MAKDCW", "MAKDCWKQE", 1)
    assert (cmp.status, cmp.window) == ("indel", (7, 9))
    assert fv.compare("MAKKDCW", "MAKDCW", 1).status == "indel"
    assert "indel" in fv.UNCONFIRMED
