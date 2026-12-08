"""Write failures and truncated tables.

map and index check that every output was written whole (a full disk or an I/O
error leaves the stream failed): they print an error naming the file, never
"Wrote" for it, and exit non-zero. validate refuses a truncated or malformed
map table (last line cut, a row with missing fields, a bad number, summary and
feature rows out of step) with a one-line error, not a traceback."""

from __future__ import annotations

import os
import subprocess
import sys

import pytest

from conftest import REPO_ROOT
from test_validate import CODONS, build, protein_fasta

VALIDATE = REPO_ROOT / "python" / "fastCDS" / "validate.py"
needs_dev_full = pytest.mark.skipif(not os.path.exists("/dev/full"), reason="no /dev/full")


def small_run(binary, tmp_path, output="all"):
    """A one-transcript annotation and a run of map with two queries."""
    cds_seq = "ATG" + "".join(CODONS[:19]) + "TAA"
    gtf, fa = build(tmp_path, chrom="chrW", strand="+", exons=[(51, 100), (151, 200)],
                    cds=[(51, 90), (151, 173)], cds_seq=cds_seq)
    pep = protein_fasta(tmp_path, "M" + "ARKDCWKQEGHILKMFPST")
    bed = tmp_path / "q.bed"
    bed.write_text("ENSPT\t2\t8\tD1\nENSPT\t10\t15\tD2\n")
    return gtf, fa, pep, bed


def run_map(binary, gtf, bed, out, *extra):
    return subprocess.run([str(binary), "map", "--gtf", str(gtf), "--bed", str(bed),
                           "--out-dir", str(out), *extra], capture_output=True, text=True)


@needs_dev_full
@pytest.mark.parametrize("batch", ["0", "1"])
@pytest.mark.parametrize("name", ["domain_mapping_summary.tsv", "domain_cds_segments.bed",
                                  "isoform_structure.tsv", "unmapped_domains.tsv",
                                  "run_metadata.json"])
def test_map_write_failure_exits_non_zero(binary, tmp_path, batch, name):
    gtf, _, _, bed = small_run(binary, tmp_path)
    bed.write_text(bed.read_text() + "MISSING\t1\t5\tD3\n")    # unmapped_domains.tsv too
    out = tmp_path / "out"
    out.mkdir()
    (out / name).symlink_to("/dev/full")
    p = run_map(binary, gtf, bed, out, "--output", "all", "--batch-size", batch)
    assert p.returncode != 0
    assert f"could not write {out / name} completely" in p.stderr
    assert f"Wrote {out / name}" not in p.stderr


@needs_dev_full
@pytest.mark.parametrize("batch", ["0", "1"])
@pytest.mark.parametrize("kind", ["coding", "introns", "span", "isoform"])
def test_map_metadata_write_failure_every_output(binary, tmp_path, batch, kind):
    """run_metadata.json is written by every --output, and checked like the tables."""
    gtf, _, _, bed = small_run(binary, tmp_path)
    out = tmp_path / "out"
    out.mkdir()
    (out / "run_metadata.json").symlink_to("/dev/full")
    p = run_map(binary, gtf, bed, out, "--output", kind, "--batch-size", batch)
    assert p.returncode != 0
    assert f"could not write {out / 'run_metadata.json'} completely" in p.stderr


def test_map_writes_normally(binary, tmp_path):
    gtf, _, _, bed = small_run(binary, tmp_path)
    for batch in ("0", "1"):
        out = tmp_path / f"out{batch}"
        p = run_map(binary, gtf, bed, out, "--output", "all", "--batch-size", batch)
        assert p.returncode == 0, p.stderr
        assert "Error" not in p.stderr
        assert f"Wrote {out / 'domain_mapping_summary.tsv'}" in p.stderr
    a, b = tmp_path / "out0", tmp_path / "out1"
    for f in sorted(os.listdir(a)):
        if f != "run_metadata.json":
            assert (a / f).read_bytes() == (b / f).read_bytes(), f


@needs_dev_full
def test_index_write_failure_exits_non_zero(binary, tmp_path):
    gtf, _, _, _ = small_run(binary, tmp_path)
    p = subprocess.run([str(binary), "index", "--gtf", str(gtf), "--out", "/dev/full"],
                       capture_output=True, text=True)
    assert p.returncode != 0
    assert "Write error" in p.stderr


def run_validate(out, fa, pep, *extra):
    return subprocess.run([sys.executable, str(VALIDATE), "--results", str(out),
                           "--genome", str(fa), "--proteins", str(pep),
                           "--out-dir", str(out / "v"), *extra],
                          capture_output=True, text=True)


def cut_last_line(path):
    data = path.read_bytes()
    path.write_bytes(data[:data.rstrip(b"\n").rfind(b"\n") + 1 + 7])


def drop_fields(path):
    lines = path.read_text().splitlines(keepends=True)
    lines[1] = "\t".join(lines[1].rstrip("\n").split("\t")[:-3]) + "\n"
    path.write_text("".join(lines))


def bad_number(path):
    lines = path.read_text().splitlines(keepends=True)
    head = lines[0].rstrip("\n").split("\t")
    f = lines[1].rstrip("\n").split("\t")
    col = "feature_genomic_start" if "feature_genomic_start" in head else "aa_start"
    f[head.index(col)] = "12x"
    lines[1] = "\t".join(f) + "\n"
    path.write_text("".join(lines))


def drop_last_row(path):
    lines = path.read_text().splitlines(keepends=True)
    path.write_text("".join(lines[:-1]))


@pytest.mark.parametrize("output,table", [("isoform", "isoform_structure.tsv"),
                                          ("coding", "domain_cds_segments.tsv"),
                                          ("coding", "domain_mapping_summary.tsv")])
@pytest.mark.parametrize("damage,message", [
    (cut_last_line, "the last line is incomplete"),
    (lambda p: p.write_text(""), "empty file"),
    (drop_fields, "fields"),
    (bad_number, "bad value"),
])
def test_validate_refuses_a_damaged_table(binary, tmp_path, output, table, damage, message):
    gtf, fa, pep, bed = small_run(binary, tmp_path)
    out = tmp_path / "run"
    assert run_map(binary, gtf, bed, out, "--output", output).returncode == 0
    assert run_validate(out, fa, pep).returncode == 0            # intact run
    damage(out / table)
    p = run_validate(out, fa, pep)
    assert p.returncode != 0
    assert "Traceback" not in p.stderr
    assert str(out / table) in p.stderr and message in p.stderr
    assert "truncated or malformed" in p.stderr


def test_validate_summary_shorter_than_the_feature_table(binary, tmp_path):
    """A summary cut at a row boundary (its last query lost): the feature
    rows of that query have no summary row."""
    gtf, fa, pep, bed = small_run(binary, tmp_path)
    out = tmp_path / "run"
    assert run_map(binary, gtf, bed, out, "--output", "coding").returncode == 0
    drop_last_row(out / "domain_mapping_summary.tsv")
    p = run_validate(out, fa, pep)
    assert p.returncode != 0
    assert "Traceback" not in p.stderr
    assert "rows out of step" in p.stderr
