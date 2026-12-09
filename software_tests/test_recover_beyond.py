"""validate's recovery: queries map refused with domain_beyond_protein_length
(the protein is longer than the annotated CDS) placed through the
--alignments record and the protein. Automatic with --proteins and
--alignments (no option); off without either."""

from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))

import fastCDS.validate as fv  # noqa: E402
import test_validate as tv  # noqa: E402
from conftest import read_tsv, run_mapping  # noqa: E402

BLUE, ORANGE = "38,139,210", "230,145,56"
QUERIES = ("ENSPT\t2\t5\tUP\nENSPT\t15\t18\tTAIL\n"
           "ENSPT\t17\t19\tOVER\nENSPT\t19\t21\tPAST\n")


def longer_protein(binary, tmp_path, queries=QUERIES, output="all"):
    """One exon 10-120, CDS 20-61 (14 codons). The mRNA carries 4 codons
    (after codon 7) the genome lacks: the protein (18 aa) is longer than the
    annotated CDS, and map refuses TAIL (15-18), OVER (17-19) and PAST
    (19-21) with domain_beyond_protein_length (map refuses a range that starts
    past the annotated CDS). The BAM record places the insertion (31= 12I
    80=): residue k >= 11 is the genome's codon k - 4."""
    full = "ATG" + "".join(tv.CODONS[:17])
    genome_cds = full[:21] + full[33:]
    gtf, fa = tv.build(tmp_path, chrom="chrU", strand="+", exons=[(10, 120)],
                       cds=[(20, 61)], cds_seq=genome_cds)
    ex = tv.genome_seq(fa)[9:120]
    mrna = ex[:31] + full[21:33] + ex[31:]
    bam = tmp_path / "alns.bam"
    tv.write_bam(bam, [("chrU", 400)], [("ENSTT.1", 0, 0, 10, "31=12I80=", mrna)])
    idx = tv.index(binary, gtf, tmp_path)
    out = tmp_path / "map"
    run_mapping(binary, idx, queries, out, output_kind=output)
    return dict(out=out, fa=fa, idx=idx, bam=bam, prot=fv.translate(full),
                rna=tv.transcript_fasta(tmp_path, mrna))


def validate(c, tmp_path, *extra, prot=None, name="val", bam=True, proteins=True):
    """Recovery is on with the protein and the BAM (the defaults)."""
    args = ["--results", str(c["out"]), "--genome", str(c["fa"]), "--transcripts",
            str(c["rna"]), "--out-dir", str(tmp_path / name), *map(str, extra)]
    if proteins:
        args += ["--proteins", str(tv.protein_fasta(tmp_path, prot or c["prot"]))]
    if bam:
        args += ["--alignments", str(c["bam"])]
    fv.main(args)
    o = tmp_path / name
    adj = {r["input_id"]: r for r in read_tsv(o / "validation_summary.tsv")}
    bed = {f.split("\t")[3]: f.split("\t") for f in
           (o / "validation_summary.bed").read_text().splitlines() if f}
    return adj, bed, o


def summary(c):
    return {r["input_id"]: r for r in read_tsv(c["out"] / "domain_mapping_summary.tsv")}


def test_map_refuses_the_tail(binary, tmp_path):
    c = longer_protein(binary, tmp_path)
    s = summary(c)
    for q in ("TAIL", "OVER", "PAST"):
        assert (s[q]["map_completeness"], s[q]["map_incomplete_reason"]) == (
            "unmapped", "domain_beyond_protein_length")
    assert s["UP"]["map_completeness"] == "complete"


def test_off_without_alignments_or_proteins(binary, tmp_path, capsys):
    """Without --alignments, or without --proteins, nothing is recovered and
    validate says so; the rest of the run is checked as usual."""
    c = longer_protein(binary, tmp_path)
    for name, kw, need in (("nobam", {"bam": False}, "no --alignments"),
                           ("noprot", {"proteins": False}, "no --proteins")):
        adj, bed, o = validate(c, tmp_path, name=name, **kw)
        assert set(adj) == {"UP"} and set(bed) == {"UP"}, name
        assert f"recovery: off ({need}); 3 queries map refused" in capsys.readouterr().err
        meta = json.loads((o / fv.METADATA_FILE).read_text())
        assert meta["recovery"] == {"active": False, "inactive_because": need,
                                    "refused_beyond_length": 3, "recovered": 0,
                                    "not_recovered_no_structure": 0}
        assert meta["query_counts"]["recovered"] == 0
    adj, _, o = validate(c, tmp_path, name="on")
    assert set(adj) == {"UP", "TAIL", "OVER", "PAST"}
    meta = json.loads((o / fv.METADATA_FILE).read_text())
    assert meta["recovery"] == {"active": True, "inactive_because": None,
                                "refused_beyond_length": 3, "recovered": 3,
                                "not_recovered_no_structure": 0}
    assert meta["query_counts"]["recovered"] == 3
    assert "recover_beyond_length" not in meta["options"]


def test_recovered_through_the_record(binary, tmp_path):
    c = longer_protein(binary, tmp_path)
    before = {p.name: hashlib.md5(p.read_bytes()).hexdigest() for p in c["out"].iterdir()}
    adj, bed, o = validate(c, tmp_path)
    # map's files are only read
    assert {p.name: hashlib.md5(p.read_bytes()).hexdigest()
            for p in c["out"].iterdir()} == before
    t = adj["TAIL"]
    # 15-18 are the genome's codons 11-14: 50-61
    assert (t["coordinate_status"], t["validate_completeness"],
            t["validate_incomplete_reason"]) == ("recovered", "complete", "-")
    assert (t["corrected_blocks"], t["corrected_genomic_start"],
            t["corrected_genomic_end"]) == ("50-61", "50", "61")
    assert t["original_blocks"] == "NA"
    assert (t["corrected_vs_protein"], t["unresolved_aa_positions"]) == ("ok", "NA")
    assert bed["TAIL"][8] == BLUE and bed["TAIL"][1:3] == ["49", "61"]
    # the accepted query is checked as without the option
    assert adj["UP"]["coordinate_status"] == "unchanged"
    assert adj["UP"]["original_blocks"] != "NA"
    # the check at map's coordinates (map_*) has map's queries only
    assert [(r["input_id"], r["map_vs_protein"] != "NA")
            for r in read_tsv(o / "validation_summary.tsv")] == [
        ("UP", True), ("TAIL", False), ("OVER", False), ("PAST", False)]
    # one transcript row
    assert len(read_tsv(o / "validation_transcripts.tsv")) == 1


def test_beyond_protein(binary, tmp_path):
    c = longer_protein(binary, tmp_path)
    adj, bed, _ = validate(c, tmp_path)
    over, past = adj["OVER"], adj["PAST"]
    # 17-19 on an 18-aa protein: 17-18 placed, 19 unresolved
    assert (over["coordinate_status"], over["validate_completeness"],
            over["validate_incomplete_reason"]) == ("recovered", "partial", "beyond_protein")
    assert (over["corrected_blocks"], over["unresolved_aa_positions"]) == ("56-61", "19")
    assert over["corrected_vs_protein"] == "ok"
    assert bed["OVER"][8] == BLUE
    # 19-21: nothing of the protein
    assert (past["coordinate_status"], past["validate_completeness"],
            past["validate_incomplete_reason"]) == ("no_coordinates", "unmapped",
                                                    "beyond_protein")
    assert (past["corrected_blocks"], past["original_blocks"],
            past["unresolved_aa_positions"]) == ("NA", "NA", "19-21")
    assert past["corrected_vs_protein"] == "not_compared"
    assert "PAST" not in bed


def test_recovery_colour_follows_the_protein_comparison(binary, tmp_path):
    """The protein differs from the mRNA from residue 15 on, same length: the
    recovered domain's corrected_vs_protein is substitution and it stays blue;
    indel or not_compared would take orange over blue."""
    c = longer_protein(binary, tmp_path)
    prot = c["prot"][:14] + "".join("W" if a != "W" else "A" for a in c["prot"][14:])
    adj, bed, _ = validate(c, tmp_path, prot=prot)
    assert adj["TAIL"]["coordinate_status"] == "recovered"
    assert adj["TAIL"]["corrected_vs_protein"] == "substitution"
    assert bed["TAIL"][8] == BLUE
    assert fv._bed_rgb("recovered", "indel") == fv._bed_rgb("recovered", fv.NOT_COMPARED) == ORANGE


def test_the_option_is_gone(binary, tmp_path, capsys):
    """--recover-beyond-length was removed: an error that says recovery is
    automatic."""
    c = longer_protein(binary, tmp_path)
    with pytest.raises(SystemExit) as e:
        validate(c, tmp_path, "--recover-beyond-length")
    assert e.value.code == 2
    assert "recovery is automatic with --proteins and --alignments" in capsys.readouterr().err


def test_needs_neither_bam_nor_proteins(binary, tmp_path):
    """validate runs as usual with any of its inputs: --alignments alone,
    --transcripts alone, --proteins alone (none of them recovers)."""
    c = longer_protein(binary, tmp_path)
    pep = tv.protein_fasta(tmp_path, c["prot"])
    base = ["--results", str(c["out"]), "--genome", str(c["fa"])]
    for i, extra in enumerate((["--alignments", str(c["bam"])],
                               ["--transcripts", str(c["rna"])],
                               ["--proteins", str(pep)],
                               ["--alignments", str(c["bam"]), "--transcripts", str(c["rna"])])):
        o = tmp_path / f"v{i}"
        assert fv.main(base + extra + ["--out-dir", str(o)]) == 0
        assert [r["input_id"] for r in read_tsv(o / "validation_summary.tsv")] == ["UP"]


def test_unusable_record_requires_alignments(binary, tmp_path):
    """No usable record for the transcript (internal:not_in_file): validate's
    own alignment is not used to recover; map's queries still use it."""
    c = longer_protein(binary, tmp_path)
    tv.write_bam(c["bam"], [("chrU", 400)], [("OTHER.1", 0, 0, 10, "20=", "A" * 20)])
    adj, bed, o = validate(c, tmp_path)
    assert read_tsv(o / "validation_transcripts.tsv")[0]["alignment_source"].startswith(
        "internal")
    for q in ("TAIL", "OVER", "PAST"):
        assert (adj[q]["coordinate_status"], adj[q]["validate_completeness"],
                adj[q]["validate_incomplete_reason"]) == ("no_coordinates", "unmapped",
                                                          "requires_alignments")
        assert adj[q]["original_blocks"] == "NA" and q not in bed
    assert adj["UP"]["coordinate_status"] == "unchanged"


def test_protein_missing(binary, tmp_path):
    """The protein is not in --proteins (main stops when none of the run's
    is, so through check_transcripts): its length is unknown, nothing placed."""
    c = longer_protein(binary, tmp_path)
    queries, has_utr = fv.read_run(str(c["out"]), True)
    rec = fv.recover_beyond_length(str(c["out"]), queries, None, str(tmp_path))
    assert [q.input_id for q in rec] == ["TAIL", "OVER", "PAST"] and all(q.recovered for q in rec)
    rna = {"ENSTT": fv.read_fasta(str(c["rna"]))[0]["ENSTT"]}
    alns, _ = fv.read_alignments([str(c["bam"])], set(rna), rna)
    _, rows, bed = fv.check_transcripts(queries + rec, fv.Genome(str(c["fa"])), rna,
                                        None, {"OTHER": "MA"}, None, 20, alignments=alns)
    adj = {r["input_id"]: r for r in (dict(zip(fv.ADJUSTED_HEADER, map(str, x))) for x in rows)}
    assert adj["UP"]["coordinate_status"] == "unchanged"
    for q in ("TAIL", "OVER", "PAST"):
        assert (adj[q]["coordinate_status"], adj[q]["validate_incomplete_reason"],
                adj[q]["corrected_vs_protein"]) == ("no_coordinates", "no_reference", "NA")


@pytest.mark.parametrize("output", ["coding", "introns", "span", "isoform", "span --bed12", "all"])
def test_any_output_and_refused_only_transcript(binary, tmp_path, output):
    """Every --output of map; with no accepted query of the transcript the
    structure is mapped from the index (validate_work/recover_structure)."""
    c = longer_protein(binary, tmp_path, queries="ENSPT\t15\t18\tTAIL\n", output=output)
    adj, bed, o = validate(c, tmp_path, "--index", c["idx"])
    assert set(adj) == {"TAIL"}
    assert (adj["TAIL"]["coordinate_status"], adj["TAIL"]["corrected_blocks"]) == (
        "recovered", "50-61")
    assert bed["TAIL"][8] == BLUE
    assert (o / "validate_work" / "recover_structure" / SUMMARY_NAME).exists()
    tx = read_tsv(o / "validation_transcripts.tsv")
    assert [(t["transcript_id"], t["alignment_source"]) for t in tx] == [("ENSTT", "file")]
    # no protein (no --proteins) and no map_* check: map placed nothing
    assert [(r["input_id"], r["map_vs_protein"], r["original_blocks"])
            for r in read_tsv(o / "validation_summary.tsv")] == [("TAIL", "NA", "NA")]


@pytest.mark.parametrize("output", ["coding", "introns", "span", "isoform", "span --bed12", "all"])
def test_any_output_with_accepted_queries(binary, tmp_path, output):
    c = longer_protein(binary, tmp_path, output=output)
    adj, _, o = validate(c, tmp_path, "--index", c["idx"])
    assert adj["TAIL"]["corrected_blocks"] == "50-61"
    assert not (o / "validate_work" / "recover_structure").exists()


def test_refused_only_transcript_without_the_annotation(binary, tmp_path, capsys):
    """Its structure needs the annotation: without it those queries are not
    recovered (a warning, not an error); here nothing else is left."""
    c = longer_protein(binary, tmp_path, queries="ENSPT\t15\t18\tTAIL\n", output="isoform")
    (c["out"] / "run_metadata.json").unlink(missing_ok=True)
    with pytest.raises(SystemExit, match="no mapped queries"):
        validate(c, tmp_path)
    err = capsys.readouterr().err
    assert ("1 queries map refused (domain_beyond_protein_length), on 1 transcripts with "
            "no accepted query in the run, are not recovered: the run's annotation is not "
            "known") in err
    assert "1 without structure (skipped)" in err


def test_skipped_queries_are_counted(binary, tmp_path, capsys):
    """Queries of a refused-only transcript left out for want of the
    annotation are counted in the warning and in validation_metadata.json,
    next to the ones recovered through an accepted query's structure."""
    c = longer_protein(binary, tmp_path, output="all")
    # ENSPT2: a second protein on the same transcript, refused only (in the
    # run's summary, as map would write it for a transcript not in the run)
    summ = c["out"] / "domain_mapping_summary.tsv"
    rows = summ.read_text().splitlines()
    head = rows[0].split("\t")
    tail = next(r for r in rows[1:] if r.split("\t")[head.index("input_id")] == "TAIL").split("\t")
    extra = dict(zip(head, tail))
    extra.update(input_id="LOST", protein_id="ENSPX", transcript_id="ENSTX")
    summ.write_text("\n".join(rows + ["\t".join(extra[h] for h in head)]) + "\n")
    (c["out"] / "run_metadata.json").unlink()
    adj, _, o = validate(c, tmp_path)
    assert set(adj) == {"UP", "TAIL", "OVER", "PAST"}
    err = capsys.readouterr().err
    assert "1 queries map refused (domain_beyond_protein_length), on 1 transcripts" in err
    meta = json.loads((o / fv.METADATA_FILE).read_text())
    assert meta["recovery"] == {"active": True, "inactive_because": None,
                                "refused_beyond_length": 4, "recovered": 3,
                                "not_recovered_no_structure": 1}
    assert meta["query_counts"]["recovered"] == 3


def test_accepted_query_gives_the_structure_without_the_annotation(binary, tmp_path, capsys):
    """A transcript with an accepted query (UP) needs no annotation: its
    structure in the run serves its refused queries."""
    c = longer_protein(binary, tmp_path, output="isoform")
    (c["out"] / "run_metadata.json").unlink(missing_ok=True)
    adj, _, _ = validate(c, tmp_path)
    assert set(adj) == {"UP", "TAIL", "OVER", "PAST"}
    assert "not recovered" not in capsys.readouterr().err


SUMMARY_NAME = fv.SUMMARY


def placements_case(binary, tmp_path, placement_full):
    """NM_000010.1 on chrA with the short CDS of longer_protein (12 mRNA
    bases the genome lacks; CDS 21-62) and its placement NM_000010.1_1 on chrP
    (offset 5): with the whole CDS (placement_full; CDS 26-79, map accepts TAIL
    there), or with the same short CDS (CDS 26-67; map refuses TAIL there
    too). The BAM has the mRNA's record on each contig."""
    full = "ATG" + "".join(tv.CODONS[:17])
    short = full[:21] + full[33:]
    mrna = "C" * 10 + full + "C" * 20
    a = "C" * 20 + short + "C" * 20
    p = "C" * 20 + (full if placement_full else short) + "C" * 20
    fa = tmp_path / "genome.fa"
    fa.write_text(f">chrA\n{a + 'C' * (400 - len(a))}\n>chrP\n"
                  f"{'GGGGG' + p + 'C' * (395 - len(p))}\n")
    lines = []
    for chrom, tid, off, seq in (("chrA", "NM_000010.1", 0, a), ("chrP", "NM_000010.1_1", 5, p)):
        attrs = (f'gene_id "TST"; transcript_id "{tid}"; gene_name "TST"; '
                 'protein_id "NP_000010.1";')
        end = off + len(seq) - 10
        lines += [f"{chrom}\tt\ttranscript\t{11 + off}\t{end + 10}\t.\t+\t.\t{attrs}",
                  f"{chrom}\tt\texon\t{11 + off}\t{end + 10}\t.\t+\t.\t{attrs}",
                  f"{chrom}\tt\tCDS\t{21 + off}\t{end - 10}\t.\t+\t0\t{attrs}"]
    gtf = tmp_path / "t.gtf"
    gtf.write_text("\n".join(lines) + "\n")
    bam = tmp_path / "alns.bam"
    tv.write_bam(bam, [("chrA", 400), ("chrP", 400)], [
        ("NM_000010.1", 0, 0, 11, "31=12I41=", mrna),
        ("NM_000010.1", 0, 1, 16, "84=" if placement_full else "31=12I41=", mrna)])
    idx = tv.index(binary, gtf, tmp_path)
    out = tmp_path / "map"
    run_mapping(binary, idx, "NP_000010.1\t2\t5\tUP\nNP_000010.1\t15\t18\tTAIL\n", out)
    return dict(out=out, fa=fa, idx=idx, bam=bam, prot=fv.translate(full),
                rna=tv.transcript_fasta(tmp_path, mrna, tid="NM_000010"))


def run_placements(c, tmp_path, recover):
    """recover: with the BAM (recovery automatic); off: without it."""
    pep = tv.protein_fasta(tmp_path, c["prot"], pid="NP_000010")
    o = tmp_path / ("on" if recover else "off")
    fv.main(["--results", str(c["out"]), "--genome", str(c["fa"]), "--transcripts",
             str(c["rna"]), "--proteins", str(pep), "--index", str(c["idx"]),
             "--out-dir", str(o)]
            + (["--alignments", str(c["bam"])] if recover else []))
    main = {r["input_id"]: r for r in read_tsv(o / "validation_summary.tsv")}
    placement = {r["input_id"]: r for r in read_tsv(o / "validation_summary_placements.tsv")}
    return main, placement, read_tsv(o / "validation_transcripts_placements.tsv"), o


@pytest.mark.parametrize("placement_full", [True, False])
def test_recovered_queries_on_placements(binary, tmp_path, placement_full):
    c = placements_case(binary, tmp_path, placement_full)
    main, placement, tc, o = run_placements(c, tmp_path, False)
    assert set(main) == {"UP"} and set(placement) == {"UP"}
    main, placement, tc, o = run_placements(c, tmp_path, True)
    assert (main["TAIL"]["coordinate_status"], main["TAIL"]["chrom"],
            main["TAIL"]["corrected_blocks"]) == ("recovered", "chrA", "51-62")
    t = placement["TAIL"]
    assert t["chrom"] == "chrP" and t["transcript_id"] == "NM_000010_1"
    if placement_full:
        # map places the query on the placement: checked as map's own placements
        assert (t["coordinate_status"], t["original_blocks"], t["corrected_blocks"]) == (
            "unchanged", "68-79", "68-79")
        assert not (o / "validate_work" / "recover_placements_structure").exists()
    else:
        # refused on the placement too: recovered through the placement's record
        assert (t["coordinate_status"], t["original_blocks"], t["corrected_blocks"]) == (
            "recovered", "NA", "56-67")
        assert t["validate_completeness"] == "complete"
    assert t["corrected_vs_protein"] == "ok"
    assert [(r["placement_of"], r["transcript_id"], r["chrom"]) for r in tc] == [
        ("NM_000010", "NM_000010_1", "chrP")]
    # the BED keeps the run's placements only
    assert [l.split("\t")[0] for l in (o / "validation_summary.bed").read_text().splitlines()
            if "TAIL" in l] == ["chrA"]


def test_refused_only_transcript_with_placements(binary, tmp_path):
    """No accepted query: both structures are mapped without residues."""
    c = placements_case(binary, tmp_path, False)
    run_mapping(binary, c["idx"], "NP_000010.1\t15\t18\tTAIL\n", c["out"])
    main, placement, tc, o = run_placements(c, tmp_path, True)
    assert (main["TAIL"]["coordinate_status"], main["TAIL"]["corrected_blocks"]) == (
        "recovered", "51-62")
    assert (placement["TAIL"]["coordinate_status"], placement["TAIL"]["corrected_blocks"]) == (
        "recovered", "56-67")
    assert (o / "validate_work" / "recover_placements_structure").exists()
    tx = read_tsv(o / "validation_transcripts.tsv")
    assert [(r["transcript_id"], r["n_placements"]) for r in tx] == [("NM_000010", "1")]
    assert [r["genome_vs_mrna"] for r in tc] == ["cds_indel"]


# --------------------------------------------------------------------------- #
# Protein rows of transcripts (and placements) with recovered queries only
# --------------------------------------------------------------------------- #

@pytest.mark.parametrize("output", ["coding", "isoform", "span --bed12", "all"])
def test_refused_only_transcript_has_its_protein_row(binary, tmp_path, output):
    c = longer_protein(binary, tmp_path, queries="ENSPT\t15\t18\tTAIL\n", output=output)
    _, _, o = validate(c, tmp_path, "--index", c["idx"])
    prot = read_tsv(o / "validation_transcripts.tsv")
    # the annotated CDS (14 codons) against the 18-aa protein
    assert [(p["protein_id"], p["transcript_id"], p["genome_vs_protein"],
             p["protein_length_aa"], p["translated_length_aa"]) for p in prot] == [
        ("ENSPT", "ENSTT", "indel", "18", "14")]
    # the recovered query has no map_* check: map placed nothing
    assert [(r["input_id"], r["map_vs_protein"]) for r in read_tsv(o / "validation_summary.tsv")] \
        == [("TAIL", "NA")]


def test_protein_row_without_recovery(binary, tmp_path):
    """Without --alignments (no recovery) a refused-only run has nothing to check."""
    c = longer_protein(binary, tmp_path, queries="ENSPT\t15\t18\tTAIL\n", output="isoform")
    with pytest.raises(SystemExit, match="no mapped queries"):
        validate(c, tmp_path, "--index", c["idx"], bam=False)


def test_protein_row_same_as_with_accepted_queries(binary, tmp_path):
    """The protein row of a refused-only transcript is the row the transcript
    gets when map accepts some of its queries."""
    (tmp_path / "a").mkdir()
    (tmp_path / "b").mkdir()
    a = longer_protein(binary, tmp_path / "a")
    _, _, oa = validate(a, tmp_path / "a")
    b = longer_protein(binary, tmp_path / "b", queries="ENSPT\t15\t18\tTAIL\n")
    _, _, ob = validate(b, tmp_path / "b", "--index", b["idx"])
    protein = lambda o: [{h: r[h] for h in fv.PROTEIN_HEADER if h in r}
                         for r in read_tsv(o / "validation_transcripts.tsv")]
    assert protein(oa) == protein(ob)
    assert [(r["input_id"], r["map_vs_protein"] != "NA")
            for r in read_tsv(oa / "validation_summary.tsv")] == [
        ("UP", True), ("TAIL", False), ("OVER", False), ("PAST", False)]


def test_refused_only_transcript_placements_have_protein_status(binary, tmp_path):
    c = placements_case(binary, tmp_path, False)
    run_mapping(binary, c["idx"], "NP_000010.1\t15\t18\tTAIL\n", c["out"])
    _, _, tc, o = run_placements(c, tmp_path, True)
    prot = read_tsv(o / "validation_transcripts.tsv")
    assert [(p["transcript_id"], p["chrom"], p["genome_vs_protein"], p["n_placements"],
             p["n_placements_matching_protein"], p["n_placements_unchecked_protein"]) for p in prot] == [
        ("NM_000010", "chrA", "indel", "1", "0", "0")]
    # the placement's annotated CDS is as short: indel too, checked (not not_mapped)
    assert [(r["placement_of"], r["genome_vs_protein"]) for r in tc] == [("NM_000010", "indel")]
    assert [(r["input_id"], r["map_vs_protein"]) for r in read_tsv(o / "validation_summary.tsv")] \
        == [("TAIL", "NA")]


# --------------------------------------------------------------------------- #
# Residues past the annotated CDS with a verified numbering
# --------------------------------------------------------------------------- #

def truncated_cds(binary, tmp_path, cigar="111=", protein=None, queries="ENSPT\t15\t18\tTAIL\n"):
    """One exon 10-120; the annotated CDS (20-61, 14 codons) stops 4 codons
    before the protein's end: genome and mRNA are identical and go on with
    those codons at 62-73, in what the annotation calls 3' UTR. Nothing
    differs in the CDS (cds_bases None). The record (pos 10, `cigar`) places
    the mRNA; residue k >= 15 is genome 20 + 3(k-1)."""
    full = "ATG" + "".join(tv.CODONS[:17])
    gtf, fa = tv.build(tmp_path, chrom="chrU", strand="+", exons=[(10, 120)],
                       cds=[(20, 61)], cds_seq=full[:42])
    g = tv.genome_seq(fa)
    g = g[:61] + full[42:] + g[73:]               # the 4 codons after the CDS
    fa.write_text(">chrU\n" + "\n".join(g[k:k + 60] for k in range(0, len(g), 60)) + "\n")
    mrna = g[9:120]
    bam = tmp_path / "alns.bam"
    tv.write_bam(bam, [("chrU", 400)], [("ENSTT.1", 0, 0, 10, cigar, mrna)])
    idx = tv.index(binary, gtf, tmp_path)
    out = tmp_path / "map"
    run_mapping(binary, idx, queries, out)
    return dict(out=out, fa=fa, idx=idx, bam=bam, prot=protein or fv.translate(full),
                rna=tv.transcript_fasta(tmp_path, mrna))


def test_residues_past_the_annotated_cds_are_read_in_the_mrna(binary, tmp_path):
    c = truncated_cds(binary, tmp_path)
    assert summary(c)["TAIL"]["map_incomplete_reason"] == "domain_beyond_protein_length"
    adj, bed, o = validate(c, tmp_path)
    t = adj["TAIL"]
    assert (t["coordinate_status"], t["validate_completeness"], t["validate_incomplete_reason"],
            t["corrected_blocks"], t["unresolved_aa_positions"]) == (
        "recovered", "complete", "-", "62-73", "NA")
    assert (t["corrected_vs_protein"], t["substituted_nt"], t["absent_in_genome_nt"]) == (
        "ok", "0", "0")
    assert t["original_blocks"] == "NA"
    assert bed["TAIL"][8] == BLUE
    assert read_tsv(o / "validation_transcripts.tsv")[0]["genome_vs_mrna"] == "identical"


def test_bases_codons_and_whole_domains(binary, tmp_path):
    """The record leaves mRNA bases 56-58 unplaced (56= 3I 3D 52=): residue
    15 whole, residues 16 and 17 with one or two bases placed but their
    codons unresolved, residue 18 whole. Bases, codons and the domain are
    told apart: corrected_blocks (bases), unresolved_aa_positions (codons),
    validate_completeness (the domain)."""
    c = truncated_cds(binary, tmp_path, cigar="56=3I3D52=")
    adj, bed, _ = validate(c, tmp_path)
    t = adj["TAIL"]
    assert (t["coordinate_status"], t["validate_completeness"], t["validate_incomplete_reason"]) == (
        "recovered", "partial", "bam_unaligned")
    assert (t["corrected_blocks"], t["unresolved_aa_positions"], t["absent_in_genome_nt"]) == (
        "62-65,69-73", "16-17", "3")
    # residues 15 and 18 are compared: they match
    assert t["corrected_vs_protein"] == "ok"
    assert bed["TAIL"][8] == BLUE and bed["TAIL"][9:12] == ["2", "4,5", "0,7"]


def test_unverified_numbering_reads_only_the_annotated_cds(binary, tmp_path):
    """The mRNA does not encode the protein (a residue differs): numbering not
    verified (numbering_ok None), nothing is read past the annotated CDS."""
    full = fv.translate("ATG" + "".join(tv.CODONS[:17]))
    c = truncated_cds(binary, tmp_path, protein=full[:4] + "W" + full[5:])
    adj, bed, _ = validate(c, tmp_path)
    t = adj["TAIL"]
    assert (t["coordinate_status"], t["validate_completeness"], t["validate_incomplete_reason"],
            t["corrected_blocks"]) == ("no_coordinates", "unmapped", "gtf_incomplete", "NA")
    assert "TAIL" not in bed


def test_past_the_cds_needs_a_usable_record(binary, tmp_path):
    c = truncated_cds(binary, tmp_path)
    tv.write_bam(c["bam"], [("chrU", 400)], [("OTHER.1", 0, 0, 10, "20=", "A" * 20)])
    adj, bed, _ = validate(c, tmp_path)
    assert (adj["TAIL"]["coordinate_status"], adj["TAIL"]["validate_incomplete_reason"]) == (
        "no_coordinates", "requires_alignments")


def test_past_the_cds_never_for_maps_queries(binary, tmp_path):
    """map's own queries are never read past the annotated CDS: a query map
    accepts partially (13-16: 13-14 in the CDS) keeps 15-16 unresolved, with
    recovery on (BAM) or off (no --proteins: the same record, no recovery)."""
    c = truncated_cds(binary, tmp_path, queries="ENSPT\t13\t16\tPART\nENSPT\t15\t18\tTAIL\n")
    off, _, _ = validate(c, tmp_path, proteins=False, name="off")
    on, _, _ = validate(c, tmp_path, name="on")
    assert set(off) == {"PART"}
    keys = ("coordinate_status", "corrected_blocks", "unresolved_aa_positions",
            "validate_completeness", "validate_incomplete_reason", "original_blocks")
    assert {k: off["PART"][k] for k in keys} == {k: on["PART"][k] for k in keys}
    assert (on["PART"]["corrected_blocks"], on["PART"]["unresolved_aa_positions"],
            on["PART"]["validate_incomplete_reason"]) == ("56-61", "15-16", "gtf_incomplete")
    assert on["TAIL"]["corrected_blocks"] == "62-73"
