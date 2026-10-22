"""First-CDS frame handling, short-intron flag, and `fastCDS validate`.

Each test writes a tiny genome + GTF + protein FASTA whose CDS sequence is
known, so the expected genomic coordinates and translations can be stated
directly.
"""

from __future__ import annotations

import csv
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
    proteins = read_tsv(out / "validation_proteins.tsv")
    domains = {r["input_id"]: r for r in read_tsv(out / "validation_domains.tsv")}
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
    assert s["D_EARLY"]["protein_length_aa"] == "20"
    assert s["D_EARLY"]["cds_length_mismatch"] == "false"
    # Residues 2..4 = the first three full codons, right after the 2 lead bases.
    if strand == "+":
        assert (s["D_EARLY"]["domain_genomic_start"],
                s["D_EARLY"]["domain_genomic_end"]) == ("54", "62")
    else:
        assert (s["D_EARLY"]["domain_genomic_start"],
                s["D_EARLY"]["domain_genomic_end"]) == ("159", "167")

    pep = protein_fasta(tmp_path, "X" + fv.translate("".join(CODONS[:19])))
    proteins, domains = run_validate(out, fa, pep)
    assert proteins[0]["status"] == "ok"
    assert domains["D_EARLY"]["status"] == "ok"
    assert domains["D_SPLIT"]["status"] == "ok"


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
    assert proteins[0]["status"] == "substitution"
    assert proteins[0]["diff_positions"] == "N4K"
    assert domains["D_SUB"]["status"] == "substitution"
    assert domains["D_CLEAN"]["status"] == "ok"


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
    assert proteins[0]["status"] == "indel"
    assert proteins[0]["diff_window_start"] == "7"
    assert domains["D_UP"]["status"] == "ok"
    assert domains["D_DOWN"]["status"] == "frameshift"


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
    segments = read_tsv(out / "domain_cds_segments.tsv")
    for r in segments:
        if r["overlaps_domain"] == "coding_overlap":
            assert (r["domain_overlap_genomic_start"],
                    r["domain_overlap_genomic_end"]) == ("54", "62")
            r["domain_overlap_genomic_start"] = "55"
            r["domain_overlap_genomic_end"] = "63"
    write_tsv(out / "domain_cds_segments.tsv", segments)

    pep = protein_fasta(tmp_path, "X" + fv.translate("".join(CODONS[:19])))
    proteins, domains = run_validate(out, fa, pep)
    assert "fits_with_codon_lead_1" in proteins[0]["notes"]
    assert domains["D"]["status"] != "ok"


def test_short_intron_counted(binary, tmp_path):
    """A 1-nt gap between exons is an alignment artefact, not an intron."""
    cds_seq = "ATG" + "".join(CODONS[:9])
    gtf, fa = build(tmp_path, chrom="chrG", strand="+",
                    exons=[(10, 30), (32, 60)], cds=[(10, 30), (32, 40)],
                    cds_seq=cds_seq)
    idx = index(binary, gtf, tmp_path)
    out = tmp_path / "out"
    run_mapping(binary, idx, "ENSPT\t1\t5\tD\n", out)
    assert summary_by_id(out)["D"]["n_short_introns"] == "1"
    # Reported as an alignment gap, not as an intron.
    iso = read_tsv(out / "isoform_structure.tsv")
    assert [(r["feature_type"], r["feature_genomic_start"], r["feature_length_nt"])
            for r in iso if r["feature_type"] in ("gap", "intron")] == [("gap", "31", "1")]
    assert read_tsv(out / "domain_introns.tsv") == []

    subprocess.run([str(binary), "map", "--index", str(idx),
                    "--bed", str(out / "queries.bed"), "--out-dir", str(out),
                    "--short-intron-nt", "1"],
                   check=True, capture_output=True, text=True)
    assert summary_by_id(out)["D"]["n_short_introns"] == "0"


def test_compare_tolerates_known_translation_quirks():
    assert fv.compare("LAKUW", "MAKUW").status == "ok"            # non-ATG start
    assert fv.compare("MAK*W", "MAKUW").notes == {"selenocysteine"}
    assert fv.compare("XAKRW", "MAKRW").status == "ok"            # partial codon
    assert fv.compare("MAKRW", "MAKWW").status == "substitution"
    nonsense = fv.compare("MAK*W", "MAKRW")                       # one stop codon
    assert (nonsense.status, nonsense.notes) == ("substitution", {"premature_stop"})
    assert fv.compare("MAFLE*W", "MAKRWTW").status == "frameshift"  # garbled stretch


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
    adj = {r["input_id"]: r for r in read_tsv(out / "adjusted_domains.tsv")}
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

    assert tx[0]["status"] == "cds_indel"
    assert adj["D_DOWN"]["corrected_vs_protein"] == "ok"
    assert tx[0]["cds_transcript_only_nt"] == "1"
    assert tx[0]["first_shifted_residue"] == "7"
    assert tx[0]["cds_ambiguous_repeat"] == "true"     # the extra G sits in a GG run
    assert adj["D_UP"]["status"] == "ok"
    # fastCDS put residues 9-14 one base too far downstream.
    assert adj["D_DOWN"]["original_blocks"] == "44-50,100-110"
    assert adj["D_DOWN"]["corrected_blocks"] == "43-50,100-109"
    assert adj["D_DOWN"]["status"] == "corrected"
    assert adj["D_DOWN"]["aa_changes"] == "NA"
    bed = (out / "adjusted_domains.bed").read_text().splitlines()
    assert any(l.startswith("chrI\t42\t109\tD_DOWN") for l in bed)
    # The extra mRNA base, placed between its two flanking genome bases.
    diff = read_tsv(out / "transcript_differences.tsv")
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
    assert tx[0]["status"] == "cds_substitution"
    assert adj["D"]["status"] == "ok_substitutions"
    assert adj["D"]["corrected_blocks"] == adj["D"]["original_blocks"]
    assert adj["D"]["aa_changes"] == "R4K"           # transcript R, genome K
    diff = read_tsv(out / "transcript_differences.tsv")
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
    assert adj["D"]["status"] == "ok"
    assert adj["D"]["corrected_blocks"] == "45-56"
    assert tx[0]["translation_vs_protein"] == "ok"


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
    diff = read_tsv(out / "transcript_differences.tsv")
    assert [(d["kind"], d["genomic_start"], d["genomic_end"]) for d in diff] == [
        ("transcript_deletion", "31", "31")]
    assert adj["B"]["status"] == "ok"

    tx, adj = run_tx(out, fa, transcript_fasta(tmp_path, g[9:31] + "GA" + g[31:60]))
    diff = read_tsv(out / "transcript_differences.tsv")
    assert [(d["kind"], d["genomic_start"], d["genomic_end"], d["transcript_allele"])
            for d in diff] == [("transcript_insertion", "31", "32", "GA")]
    assert adj["A"]["status"] == "ok"
    assert adj["B"]["original_blocks"] == "32-40"
    assert adj["B"]["corrected_blocks"] == "31-37"


def test_transcripts_with_cds_only_run(binary, tmp_path):
    """--output coding has no UTR rows: the CDS is located inside the mRNA."""
    idx, fa, rna = insertion_case(binary, tmp_path)
    out = tmp_path / "out"
    run_mapping(binary, idx, "ENSPT\t9\t14\tD_DOWN\n", out, output_kind="coding")
    tx, adj = run_tx(out, fa, rna)
    assert tx[0]["aligned_on"] == "cds"
    assert adj["D_DOWN"]["corrected_blocks"] == "43-50,100-109"


def test_any_map_output_with_index(binary, tmp_path):
    """--output span has no feature table; validate re-derives it from the index."""
    idx, fa, rna = insertion_case(binary, tmp_path)
    out = tmp_path / "out"
    run_mapping(binary, idx, "ENSPT\t9\t14\tD_DOWN\n", out, output_kind="span")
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
    assert read_tsv(out / "validation_proteins.tsv")[0]["status"] == "ok"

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
