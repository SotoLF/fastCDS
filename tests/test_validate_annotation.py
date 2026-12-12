"""validate with every --output of map, and how it finds the run's annotation.

The mRNA is always aligned to the whole transcript (exons, UTRs included):
a run without isoform_structure.tsv has its structure regenerated from the
annotation, given with --index / --gtf or recorded in run_metadata.json. The
recorded one is used only when it can be checked (absolute path, same size,
same kind); otherwise validate says why and asks for --index.
"""

from __future__ import annotations

import gzip
import json
import os
import shutil
import subprocess
import sys

import pytest

from conftest import REPO_ROOT, read_tsv, run_mapping

sys.path.insert(0, str(REPO_ROOT / "python"))
from fastCDS import validate as fv  # noqa: E402

import test_validate as tv  # noqa: E402

QUERY = "ENSPT\t9\t14\tD\n"
OUTPUTS = ["coding", "introns", "span", "isoform", "all", "span --bed12"]


def case(binary, tmp_path):
    """insertion_case of test_validate, keeping the GTF: one mRNA-only base in
    codon 7."""
    mrna = "ATG" + "".join(tv.CODONS[:14])
    genome_cds = mrna[:19] + mrna[20:]
    exons = [(10, 50), (100, 160)]
    gtf, fa = tv.build(tmp_path, chrom="chrI", strand="+", exons=exons,
                       cds=[(20, 50), (100, 112)], cds_seq=genome_cds)
    ex = tv.exon_seq(tv.genome_seq(fa), exons)
    rna = tv.transcript_fasta(tmp_path, ex[:29] + mrna[19] + ex[29:])
    pep = tv.protein_fasta(tmp_path, fv.translate(mrna))
    return dict(gtf=gtf, fa=fa, rna=rna, pep=pep, idx=tv.index(binary, gtf, tmp_path))


def validate(c, results, out, *extra, transcripts=True):
    args = ["--results", str(results), "--genome", str(c["fa"]), "--proteins", str(c["pep"]),
            "--out-dir", str(out), *map(str, extra)]
    if transcripts:
        args += ["--transcripts", str(c["rna"])]
    fv.main(args)
    return {f: (out / f).read_bytes() for f in ("validation_summary.tsv",
                                                "validation_transcripts.tsv")}


def map_run(binary, c, out, kind="all", ann=None):
    run_mapping(binary, ann or c["idx"], QUERY, out, output_kind=kind)
    return out


def test_every_map_output_gives_the_same_tables(binary, tmp_path):
    """Every --output (and --bed12): the same validation tables, with
    --transcripts (structure regenerated from run_metadata.json when the run
    has no isoform_structure.tsv) and with --proteins alone."""
    c = case(binary, tmp_path)
    ref = ref_p = None
    for kind in OUTPUTS:
        res = map_run(binary, c, tmp_path / kind.replace(" ", ""), kind)
        got = validate(c, res, tmp_path / f"v_{kind.replace(' ', '')}")
        got_p = validate(c, res, tmp_path / f"p_{kind.replace(' ', '')}", transcripts=False)
        regenerated = (tmp_path / f"v_{kind.replace(' ', '')}" / "validate_work" / "structure").exists()
        assert regenerated == (kind not in ("isoform", "all")), kind
        ref, ref_p = ref or got, ref_p or got_p
        assert got == ref, kind
        assert got_p == ref_p, kind
    tx = read_tsv(tmp_path / "v_all" / "validation_transcripts.tsv")[0]
    assert (tx["genome_vs_mrna"], tx["mrna_unaligned_terminal_nt"], tx["mrna_vs_protein"]) == (
        "cds_indel", "0", "ok")
    assert "aligned_on" not in tx


def test_protein_only_needs_no_structure(binary, tmp_path):
    """--proteins alone reads the CDS rows of the run: no annotation needed."""
    c = case(binary, tmp_path)
    res = map_run(binary, c, tmp_path / "m", "coding")
    (res / "run_metadata.json").unlink()
    validate(c, res, tmp_path / "v", transcripts=False)
    assert not (tmp_path / "v" / "validate_work").exists()
    # map's coordinates read the genome, which lacks the mRNA base of codon 7
    assert read_tsv(tmp_path / "v" / "validation_summary.tsv")[0]["map_vs_protein"] == "substitution"


def test_moved_annotation(binary, tmp_path, capsys):
    """The recorded annotation was moved: validate says so; a run with
    isoform_structure.tsv still validates (placements not checked), a run without
    it needs --index."""
    c = case(binary, tmp_path)
    iso = map_run(binary, c, tmp_path / "iso", "isoform")
    cod = map_run(binary, c, tmp_path / "cod", "coding")
    moved = tmp_path / "elsewhere.idx"
    shutil.move(c["idx"], moved)
    validate(c, iso, tmp_path / "v_iso")
    err = capsys.readouterr().err
    assert "does not exist (moved or deleted)" in err and "placements: not checked" in err
    with pytest.raises(SystemExit, match="does not exist.*pass --index"):
        validate(c, cod, tmp_path / "v_cod")
    validate(c, cod, tmp_path / "v_cod2", "--index", moved)
    assert (tmp_path / "v_cod2" / "validate_work" / "structure").exists()


def test_replaced_annotation_is_not_used(binary, tmp_path):
    """Same path, another size: replaced, not used."""
    c = case(binary, tmp_path)
    cod = map_run(binary, c, tmp_path / "cod", "coding")
    with open(c["idx"], "ab") as fh:
        fh.write(b"\0")
    with pytest.raises(SystemExit, match="replaced"):
        validate(c, cod, tmp_path / "v")


def _rewrite_meta(res, **changes):
    meta = json.loads((res / "run_metadata.json").read_text())
    for k, v in changes.items():
        if v is None:
            meta.pop(k, None)
        else:
            meta[k] = v
    (res / "run_metadata.json").write_text(json.dumps(meta))


def test_relative_paths_of_old_runs(binary, tmp_path, monkeypatch):
    """Runs before 2.5.0 recorded the path as typed and no size: a relative
    path is not resolved (whatever the current directory holds); with a
    recorded size that matches, it is."""
    c = case(binary, tmp_path)
    cod = map_run(binary, c, tmp_path / "cod", "coding")
    monkeypatch.chdir(tmp_path)
    _rewrite_meta(cod, annotation_source=c["idx"].name, annotation_size_bytes=None,
                  annotation_kind=None)
    with pytest.raises(SystemExit, match="relative path.*no size"):
        validate(c, cod, tmp_path / "v1")
    _rewrite_meta(cod, annotation_size_bytes=os.path.getsize(c["idx"]))
    validate(c, cod, tmp_path / "v2")
    # an absolute path without a size (2.4.0 --output all) is used
    _rewrite_meta(cod, annotation_source=str(c["idx"]), annotation_size_bytes=None)
    validate(c, cod, tmp_path / "v3")


def test_unreadable_metadata_is_reported(binary, tmp_path):
    c = case(binary, tmp_path)
    cod = map_run(binary, c, tmp_path / "cod", "coding")
    (cod / "run_metadata.json").write_text("{not json")
    with pytest.raises(SystemExit, match="cannot be read"):
        validate(c, cod, tmp_path / "v")


def test_explicit_annotation_wins_with_a_warning(binary, tmp_path, capsys):
    """--index other than the recorded one (another size): used, with a warning."""
    c = case(binary, tmp_path)
    cod = map_run(binary, c, tmp_path / "cod", "coding")
    other = tmp_path / "other.idx"
    shutil.copy(c["idx"], other)
    with open(other, "ab") as fh:
        fh.write(b"\0")
    validate(c, cod, tmp_path / "v", "--index", other)
    assert "is not the annotation the run recorded" in capsys.readouterr().err
    assert (tmp_path / "v" / "validate_work" / "structure").exists()


def test_annotation_kind_from_the_file(binary, tmp_path):
    """The type comes from the file: an index named .gtf and a GTF named .idx
    both work, whatever flag passes them; a compressed GTF is refused (map
    reads plain GTFs only)."""
    c = case(binary, tmp_path)
    cod = map_run(binary, c, tmp_path / "cod", "coding")
    idx_as_gtf = tmp_path / "index.gtf"
    shutil.copy(c["idx"], idx_as_gtf)
    gtf_as_idx = tmp_path / "annotation.idx"
    shutil.copy(c["gtf"], gtf_as_idx)
    assert (fv.annotation_kind(str(idx_as_gtf)), fv.annotation_kind(str(gtf_as_idx))) == (
        "index", "gtf")
    ref = validate(c, cod, tmp_path / "v0", "--index", c["idx"])
    assert validate(c, cod, tmp_path / "v1", "--gtf", idx_as_gtf) == ref
    assert validate(c, cod, tmp_path / "v2", "--index", gtf_as_idx) == ref
    gz = tmp_path / "annotation.gtf.gz"
    with open(c["gtf"], "rb") as src, gzip.open(gz, "wb") as dst:
        dst.write(src.read())
    with pytest.raises(SystemExit, match="compressed"):
        validate(c, cod, tmp_path / "v3", "--gtf", gz)


def test_transcript_checks_need_exons(binary, tmp_path):
    """The API: queries read without the exon structure cannot be aligned."""
    c = case(binary, tmp_path)
    res = map_run(binary, c, tmp_path / "m", "all")
    queries, has_utr = fv.read_run(str(res), prefer_utr=False)
    assert not has_utr and not queries[0].exons and queries[0].rows
    rna = {k: v for k, v in fv.read_fasta(str(c["rna"]))[0].items()}
    with pytest.raises(ValueError, match="isoform_structure"):
        fv.check_transcripts(queries, fv.Genome(str(c["fa"])), rna, None, None, None, 20)
    queries, has_utr = fv.read_run(str(res))          # default: the exons
    assert has_utr and queries[0].exons


def test_validate_does_not_touch_the_run_metadata(binary, tmp_path):
    """validate writes next to the run by default: run_metadata.json stays map's."""
    c = case(binary, tmp_path)
    res = map_run(binary, c, tmp_path / "m", "coding")
    before = (res / "run_metadata.json").read_bytes()
    fv.main(["--results", str(res), "--genome", str(c["fa"]), "--transcripts", str(c["rna"])])
    assert (res / "run_metadata.json").read_bytes() == before
    assert (res / "validation_summary.tsv").exists()
    # the regenerated structure has its own metadata, inside validate_work/
    inner = json.loads((res / "validate_work" / "structure" / "run_metadata.json").read_text())
    assert inner["output_kind"] == "isoform"


def test_validation_metadata(binary, tmp_path):
    """validation_metadata.json records the run read, the annotation used and
    where the structure came from, the inputs, options and files written."""
    c = case(binary, tmp_path)
    res = map_run(binary, c, tmp_path / "m", "coding")
    validate(c, res, tmp_path / "v")
    meta = json.loads((tmp_path / "v" / fv.METADATA_FILE).read_text())
    assert (meta["tool"], meta["command"]) == ("fastCDS", "validate")
    assert meta["results"] == str(res)
    assert meta["map_run"]["output_kind"] == "coding"
    assert meta["annotation"] == {"source": str(c["idx"]), "kind": "index",
                                  "size_bytes": os.path.getsize(c["idx"]),
                                  "origin": "run_metadata"}
    assert meta["structure_source"] == "validate_work/structure"
    assert meta["inputs"]["genome"]["path"] == str(c["fa"])
    assert meta["inputs"]["alignments"] is None
    assert meta["options"]["short_gap_nt"] == fv.SHORT_GAP_NT
    assert meta["placements_checked"] is True
    assert meta["files"] == ["validation_summary.tsv", "validation_summary.bed",
                             "validation_transcripts.tsv", "validation_differences.tsv",
                             "validation_summary_placements.tsv",
                             "validation_transcripts_placements.tsv"]
    # an isoform run with its annotation gone: structure from the run, no annotation
    iso = map_run(binary, c, tmp_path / "iso", "isoform")
    os.remove(c["idx"])
    validate(c, iso, tmp_path / "w", transcripts=False)
    meta = json.loads((tmp_path / "w" / fv.METADATA_FILE).read_text())
    assert (meta["annotation"], meta["structure_source"], meta["placements_checked"]) == (
        None, "run:isoform_structure.tsv", False)
    assert "does not exist" in meta["annotation_notes"][0]
