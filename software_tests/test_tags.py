"""is_mane_select / is_ensembl_canonical: GENCODE `MANE_Select` and RefSeq
`MANE Select` both count; a flag is NA when the annotation does not use that
tag at all (or has no tag), true/false otherwise. Checked through a built
index and through --gtf, and with an index written before the tag-vocabulary
bits existed (tag byte = 1), which keeps the old rule."""

from __future__ import annotations

import subprocess

import pytest

from conftest import run_mapping, summary_by_id

TX = [  # (transcript, protein, tags of its lines)
    ("T1", "P1", "A"),
    ("T2", "P2", "B"),
]
STYLES = {
    # style: (tag attribute for transcript T1, for T2)
    "gencode": ('tag "basic"; tag "MANE_Select"; tag "Ensembl_canonical";', 'tag "basic";'),
    "refseq": ('tag "MANE Select"; tag "RefSeq Select";', 'tag "RefSeq Select";'),
    "tags_no_mane": ('tag "basic";', 'tag "basic";'),
    "no_tags": ("", ""),
}
WANT = {  # (is_mane_select, is_ensembl_canonical) for T1, T2
    "gencode": (("true", "true"), ("false", "false")),
    "refseq": (("true", "NA"), ("false", "NA")),
    "tags_no_mane": (("NA", "NA"), ("NA", "NA")),
    "no_tags": (("NA", "NA"), ("NA", "NA")),
}


def write_gtf(path, style):
    lines = []
    for i, ((tx, prot, _), tags) in enumerate(zip(TX, STYLES[style])):
        s = 1000 + i * 1000
        a = f'gene_id "G{i}"; transcript_id "{tx}"; gene_name "G{i}"; {tags}'
        lines += [f"chrT\tt\texon\t{s}\t{s + 89}\t.\t+\t.\t{a}",
                  f'chrT\tt\tCDS\t{s}\t{s + 89}\t.\t+\t0\t{a} protein_id "{prot}";']
    path.write_text("\n".join(lines) + "\n")


def flags(out):
    s = summary_by_id(out)
    return tuple((s[f"Q{i}"]["is_mane_select"], s[f"Q{i}"]["is_ensembl_canonical"]) for i in (1, 2))


BED = "P1\t1\t10\tQ1\nP2\t1\t10\tQ2\n"


@pytest.mark.parametrize("style", list(STYLES))
def test_tag_flags_by_annotation_style(binary, tmp_path, style):
    gtf = tmp_path / "t.gtf"
    write_gtf(gtf, style)
    idx = tmp_path / "t.idx"
    subprocess.run([str(binary), "index", "--gtf", str(gtf), "--out", str(idx)],
                   check=True, capture_output=True, text=True)
    run_mapping(binary, idx, BED, tmp_path / "via_index")
    assert flags(tmp_path / "via_index") == WANT[style]
    # the feature tables carry the same flags
    seg = (tmp_path / "via_index" / "domain_cds_segments.tsv").read_text().splitlines()
    h = seg[0].split("\t")
    row = dict(zip(h, seg[1].split("\t")))
    assert (row["is_mane_select"], row["is_ensembl_canonical"]) == WANT[style][0]
    # mapping straight from the GTF gives the same
    out = tmp_path / "via_gtf"
    out.mkdir()
    (out / "q.bed").write_text(BED)
    subprocess.run([str(binary), "map", "--gtf", str(gtf), "--bed", str(out / "q.bed"),
                    "--out-dir", str(out)], check=True, capture_output=True, text=True)
    assert flags(out) == WANT[style]
    # index tag byte (after magic + version): 0 without tags, else bit 0 + bit 7
    # + vocabulary bits
    b = idx.read_bytes()[8]
    if style == "no_tags":
        assert b == 0
    else:
        assert b & 0x81 == 0x81
        assert bool(b & 0x02) == (style in ("gencode", "refseq"))
        assert bool(b & 0x04) == (style == "gencode")


@pytest.mark.parametrize("style", ["gencode", "refseq", "tags_no_mane"])
def test_old_index_keeps_old_rule(binary, tmp_path, style):
    """An index written by fastCDS <= 2.4.0 has tag byte 1 (no vocabulary
    bits): any tag in the GTF -> a missing flag is false, as before."""
    gtf = tmp_path / "t.gtf"
    write_gtf(gtf, style)
    idx = tmp_path / "t.idx"
    subprocess.run([str(binary), "index", "--gtf", str(gtf), "--out", str(idx)],
                   check=True, capture_output=True, text=True)
    raw = bytearray(idx.read_bytes())
    raw[8] = 1                                       # what 2.4.0 wrote
    old = tmp_path / "old.idx"
    old.write_bytes(bytes(raw))
    run_mapping(binary, old, BED, tmp_path / "out")
    got = flags(tmp_path / "out")
    # per-transcript bits are read as stored; absent vocabulary is not NA here
    assert got[1] == ("false", "false")
    assert got[0][0] == ("true" if style in ("gencode", "refseq") else "false")
    assert got[0][1] == ("true" if style == "gencode" else "false")
