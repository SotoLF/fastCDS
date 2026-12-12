"""2.5.0: validate writes six tables. validation_summary.tsv merges the domain
rows of --proteins (map_* columns) and of --transcripts / --alignments;
validation_transcripts.tsv merges the protein and the transcript rows; the
placements have the same columns. Every column is always present (NA when the
input that gives it was not passed), the values are those of the separate
checks, the rows keep the input order (repeated input_ids included) and are
written as each query is checked."""

from __future__ import annotations

import sys

import pytest

from conftest import REPO_ROOT, read_tsv, run_mapping

sys.path.insert(0, str(REPO_ROOT / "python"))
from fastCDS import validate as fv  # noqa: E402
import test_validate as tv  # noqa: E402

# Two identical queries, one more with the same input_id and another range,
# a structure-only query, and a domain past the protein of the placement case.
QUERIES = ("NP_000010.1\t3\t6\tD\n"
           "NP_000010.1\t3\t6\tD\n"
           "NP_000010.1\t1\t2\tD\n"
           "NP_000010.1\n"
           "NP_000010.1\t8\t10\tE\n")

MODES = {
    "proteins": ("--proteins",),
    "transcripts": ("--transcripts",),
    "both": ("--proteins", "--transcripts"),
}


def case(binary, tmp_path):
    out, fa, rna, pep, gtf = tv.placements_case(binary, tmp_path)
    run_mapping(binary, tmp_path / "t.idx", QUERIES, out)
    return out, fa, rna, pep


def run(out, fa, rna, pep, mode, dest, *extra):
    args = ["--results", str(out), "--genome", str(fa), "--out-dir", str(dest), *extra]
    if "--proteins" in MODES[mode]:
        args += ["--proteins", str(pep)]
    if "--transcripts" in MODES[mode]:
        args += ["--transcripts", str(rna)]
    fv.main(args)
    return dest


def separate_checks(out, fa, rna, pep, mode):
    """The rows of check_proteins and check_transcripts (no placements)."""
    want_tx = "--transcripts" in MODES[mode]
    queries, has_utr = fv.read_run(str(out), want_tx)
    genome = fv.Genome(str(fa))
    proteins = fv.read_proteins(str(pep)) if "--proteins" in MODES[mode] else None
    p = d = t = a = None
    if proteins is not None:
        p, d = fv.check_proteins(queries, genome, proteins)
        p = [dict(zip(fv.PROTEIN_HEADER, map(str, r))) for r in p]
        d = [dict(zip(fv.DOMAIN_HEADER, map(str, r))) for r in d]
    if want_tx:
        rna_seqs = {k: v.replace("U", "T") for k, v in fv.read_fasta(str(rna))[0].items()}
        t, a, _ = fv.check_transcripts(queries, genome, rna_seqs, None, proteins,
                                       None, 20)
        t = [dict(zip(fv.TRANSCRIPT_HEADER, map(str, r))) for r in t]
        a = [dict(zip(fv.ADJUSTED_HEADER, map(str, r))) for r in a]
    return p, d, t, a


@pytest.mark.parametrize("mode", list(MODES))
def test_merged_tables_carry_the_separate_checks(binary, tmp_path, mode):
    out, fa, rna, pep = case(binary, tmp_path)
    o = run(out, fa, rna, pep, mode, tmp_path / "v", "--no-placements")
    summary = read_tsv(o / "validation_summary.tsv")
    tx = read_tsv(o / "validation_transcripts.tsv")
    p, d, t, a = separate_checks(out, fa, rna, pep, mode)

    # Rows: one per query with a range, in input order, repeats kept.
    assert [(r["input_id"], r["aa_start"], r["aa_end"]) for r in summary] == [
        ("D", "3", "6"), ("D", "3", "6"), ("D", "1", "2"), ("E", "8", "10")]
    assert summary[0] == summary[1]
    assert [r["transcript_id"] for r in tx] == ["NM_000010"]

    # Every column of the separate rows, with its name in the merged table.
    if d is not None:
        assert len(d) == len(summary)
        for r, x in zip(summary, d):
            assert all(r[h] == x[k] for h, k in fv.MAP_COLUMNS.items())
    else:
        assert {r[h] for r in summary for h in fv.MAP_COLUMNS} == {"NA"}
    if a is not None:
        assert len(a) == len(summary)
        for r, x in zip(summary, a):
            assert all(r[h] == x[h] for h in fv.ADJUSTED_HEADER)
    else:
        rest = [h for h in fv.SUMMARY_HEADER[8:] if h not in fv.MAP_COLUMNS]
        assert {r[h] for r in summary for h in rest} == {"NA"}
        # map's coordinates are there with --proteins alone
        assert [r["original_blocks"] for r in summary] == ["27-38", "27-38", "21-26", "42-50"]
    for part, renamed in ((p, fv.PROTEIN_PLACEMENT_COLUMNS), (t, fv.TRANSCRIPT_PLACEMENT_COLUMNS)):
        cols = [h for h in fv.VALIDATION_TRANSCRIPT_HEADER if h not in
                fv.PROTEIN_PLACEMENT_COLUMNS and h not in fv.TRANSCRIPT_PLACEMENT_COLUMNS]
        if part is None:
            continue
        assert len(part) == len(tx)
        for r, x in zip(tx, part):
            assert all(r[h] == x[h] for h in cols if h in x)
            assert all(r[h] == x[k] for h, k in renamed.items())
    if p is None:
        assert tx[0]["genome_vs_protein"] == tx[0]["fasta_protein_id"] == "NA"
    if t is None:
        assert tx[0]["genome_vs_mrna"] == tx[0]["alignment_source"] == "NA"

    files = {f.name for f in o.iterdir()}
    with_tx = mode != "proteins"
    assert ("validation_summary.bed" in files) == with_tx
    assert ("validation_differences.tsv" in files) == with_tx
    assert not files & {"validation_summary_placements.tsv", "validation_transcripts_placements.tsv"}


@pytest.mark.parametrize("mode", list(MODES))
def test_placements_tables(binary, tmp_path, mode):
    """The placements' rows have the columns of the run's tables; their values
    are the placement's own checks (the --proteins domain check of the placement too)."""
    out, fa, rna, pep = case(binary, tmp_path)
    o = run(out, fa, rna, pep, mode, tmp_path / "v")
    placements = read_tsv(o / "validation_transcripts_placements.tsv")
    on_placement = read_tsv(o / "validation_summary_placements.tsv")
    assert [(c["placement_of"], c["transcript_id"], c["chrom"]) for c in placements] == [
        ("NM_000010", "NM_000010_1", "chrP")]
    c = placements[0]
    assert c["genome_vs_protein"] == ("NA" if mode == "transcripts" else "ok")
    assert c["genome_vs_mrna"] == ("NA" if mode == "proteins" else "identical")
    assert {c[h] for h in fv.VALIDATION_TRANSCRIPT_HEADER if h.startswith("n_placements")} == {"NA"}
    # map_placements maps each distinct query line once (as in 2.4.0): the
    # repeated identical query has one row on the placement.
    assert [(r["input_id"], r["aa_start"], r["chrom"]) for r in on_placement] == [
        ("D", "3", "chrP"), ("D", "1", "chrP"), ("E", "8", "chrP")]
    assert {r["map_vs_protein"] for r in on_placement} == ({"NA"} if mode == "transcripts" else {"ok"})
    if mode != "proteins":
        assert [r["corrected_blocks"] for r in on_placement] == ["32-43", "26-31", "47-55"]
    tx = read_tsv(o / "validation_transcripts.tsv")[0]
    assert tx["n_placements"] == "1"
    assert (tx["n_placements_matching_protein"], tx["n_placements_unchecked_protein"]) == (
        ("NA", "NA") if mode == "transcripts" else ("1", "0"))
    assert (tx["n_placements_matching_cds"], tx["n_placements_unchecked_cds"]) == (
        ("NA", "NA") if mode == "proteins" else ("1", "0"))


def test_nothing_to_report(binary, tmp_path):
    """Structure-only queries: transcript rows, an empty summary. A transcript
    and a protein missing from the FASTAs: rows with the reason."""
    out, fa, rna, pep = case(binary, tmp_path)
    run_mapping(binary, tmp_path / "t.idx", "NP_000010.1\n", out)
    o = run(out, fa, rna, pep, "both", tmp_path / "v", "--no-placements")
    assert read_tsv(o / "validation_summary.tsv") == []
    assert (o / "validation_summary.tsv").read_text().split("\n")[0].split("\t") == fv.SUMMARY_HEADER
    assert [r["genome_vs_mrna"] for r in read_tsv(o / "validation_transcripts.tsv")] == [
        "cds_substitution"]
    assert [d["kind"] for d in read_tsv(o / "validation_differences.tsv")] == ["substitution"]

    # No protein and no transcript for the query (the CLI refuses FASTAs
    # without any id of the run, so through check_queries).
    run_mapping(binary, tmp_path / "t.idx", "NP_000010.1\t3\t6\tD\n", out)
    queries, has_utr = fv.read_run(str(out), True)
    genome = fv.Genome(str(fa))
    tx, summary = [], []
    fv.check_queries(queries, fv.ProteinCheck(genome, {}),
                     fv.TranscriptCheck(genome, {}, None, {}, None, 20),
                     tx, summary, [], [])
    s = dict(zip(fv.SUMMARY_HEADER, map(str, summary[0])))
    t = dict(zip(fv.VALIDATION_TRANSCRIPT_HEADER, map(str, tx[0])))
    assert (t["genome_vs_protein"], t["genome_vs_mrna"]) == ("no_reference", "no_transcript")
    assert (s["map_vs_protein"], s["coordinate_status"], s["validate_incomplete_reason"],
            s["original_blocks"], s["corrected_vs_protein"]) == (
        "no_reference", "no_coordinates", "no_transcript", "27-38", "NA")


def test_rows_are_written_as_the_queries_are_checked(binary, tmp_path):
    """check_queries appends each query's rows before it checks the next."""
    out, fa, rna, pep = case(binary, tmp_path)
    queries, has_utr = fv.read_run(str(out), True)
    genome = fv.Genome(str(fa))
    proteins = fv.read_proteins(str(pep))
    rna_seqs = fv.read_fasta(str(rna))[0]
    seen = []

    class Counted(fv.ProteinCheck):
        def step(self, q):
            seen.append(q)
            return super().step(q)

    class Sink(list):
        def append(self, row):
            super().append((len(seen), row))

    tx, summary = Sink(), Sink()
    fv.check_queries(queries, Counted(genome, proteins),
                     fv.TranscriptCheck(genome, rna_seqs, None, proteins, None, 20),
                     tx, summary, [], [])
    assert [n for n, _ in summary] == [1, 2, 3, 5]
    assert [n for n, _ in tx] == [1]


def test_work_directory(binary, tmp_path):
    """The map runs validate makes (structure, placements) go to validate_work/."""
    _, fa, rna, pep = case(binary, tmp_path)
    out = tmp_path / "span"
    run_mapping(binary, tmp_path / "t.idx", QUERIES, out, output_kind="span")
    fv.main(["--results", str(out), "--genome", str(fa), "--transcripts", str(rna),
             "--index", str(tmp_path / "t.idx"), "--out-dir", str(tmp_path / "v")])
    work = tmp_path / "v" / "validate_work"
    assert sorted(p.name for p in work.iterdir()) == ["placements", "structure"]
    assert not [p for p in (tmp_path / "v").iterdir()
                if p.name.startswith("validate_") and p.name != "validate_work"]
