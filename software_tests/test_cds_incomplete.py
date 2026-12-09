"""cds_incomplete / cds_length_mismatch from what the GTF can state (index v5).

- GENCODE / Ensembl: `tag "cds_start_NF"` / `tag "cds_end_NF"` (unchanged).
- RefSeq: `partial "true"` on the CDS lines says the CDS is incomplete; a
  missing `start_codon` / `stop_codon` line says which end; both codon lines
  present -> `internal` (the missing part is inside the model).
- A GTF that uses neither vocabulary: `start` when the first CDS phase shows
  it, else NA (the absence of a tag it never writes proves nothing; codon
  lines alone are not evidence either).
- A v4 index (no partial / codon bits) read by the new code: the NF rule is
  kept when the index shows NF tags, NA otherwise. v3 stays readable.
- The Python index reader accepts v3 / v4 / v5."""

from __future__ import annotations

import struct
import subprocess
import sys
from pathlib import Path

import pytest

from conftest import run_mapping, summary_by_id

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))
from fastCDS import validate as fv  # noqa: E402


def tx_lines(i, tid, pid, *, attrs="", cds_attrs="", phase=0, nt=90,
             start_codon=False, stop_codon=False, exon_attrs=""):
    """One single-exon + transcript; CDS of `nt` bases starting at the exon start."""
    s = 1000 + i * 1000
    e = s + nt - 1
    a = f'gene_id "G{i}"; transcript_id "{tid}"; gene_name "G{i}"; {attrs}'
    out = [f"chrT\tt\texon\t{s}\t{e + 3}\t.\t+\t.\t{a} {exon_attrs}",
           f'chrT\tt\tCDS\t{s}\t{e}\t.\t+\t{phase}\t{a} protein_id "{pid}"; {cds_attrs}']
    if start_codon:
        out.append(f"chrT\tt\tstart_codon\t{s}\t{s + 2}\t.\t+\t0\t{a} {cds_attrs}")
    if stop_codon:
        out.append(f"chrT\tt\tstop_codon\t{e + 1}\t{e + 3}\t.\t+\t0\t{a} {cds_attrs}")
    return out


P = 'partial "true";'
# name: (tx_lines kwargs, cds_incomplete, cds_length_mismatch)
REFSEQ = {
    "R_FULL": (dict(start_codon=True, stop_codon=True, attrs='tag "MANE Select";'), "no", "false"),
    "R_3P": (dict(cds_attrs=P, start_codon=True), "end", "false"),
    "R_3P_REM": (dict(cds_attrs=P, start_codon=True, nt=91), "end", "false"),
    "R_5P": (dict(cds_attrs=P, stop_codon=True), "start", "false"),
    "R_5P_PHASE": (dict(cds_attrs=P, stop_codon=True, phase=1, nt=91), "start", "false"),
    "R_BOTH": (dict(cds_attrs=P), "both", "false"),
    "R_INTERNAL": (dict(cds_attrs=P, start_codon=True, stop_codon=True), "internal", "false"),
    "R_INTERNAL_REM": (dict(cds_attrs=P, start_codon=True, stop_codon=True, nt=91), "internal", "true"),
    # partial only on the mRNA / UTR lines: the CDS is complete
    "R_UTR_PARTIAL": (dict(exon_attrs=P, start_codon=True, stop_codon=True), "no", "false"),
}
GENCODE = {
    "G_FULL": (dict(attrs='tag "basic"; tag "MANE_Select";', start_codon=True, stop_codon=True), "no", "false"),
    "G_START_NF": (dict(attrs='tag "cds_start_NF";', stop_codon=True), "start", "false"),
    "G_END_NF": (dict(attrs='tag "cds_end_NF";', start_codon=True, nt=91), "end", "false"),
    "G_BOTH_NF": (dict(attrs='tag "cds_start_NF"; tag "cds_end_NF";'), "both", "false"),
    "G_PHASE": (dict(attrs='tag "basic";', phase=2, nt=89, stop_codon=True), "start", "false"),
}
GENERIC = {  # no cds_*_NF tags, no partial; some tags and codon lines
    "X_PLAIN": (dict(attrs='tag "MANE_Select";', start_codon=True, stop_codon=True), "NA", "false"),
    "X_NO_CODONS": (dict(), "NA", "false"),
    "X_REM": (dict(nt=91), "NA", "true"),
    "X_PHASE": (dict(phase=1, nt=91), "start", "false"),
}
STYLES = {"refseq": REFSEQ, "gencode": GENCODE, "generic": GENERIC}


def write_gtf(path, cases):
    lines = []
    for i, (name, (kw, _, _)) in enumerate(cases.items()):
        lines += tx_lines(i, name, "P" + name, **kw)
    path.write_text("\n".join(lines) + "\n")


def bed(cases):
    return "".join(f"P{n}\t1\t5\t{n}\n" for n in cases)


def build(binary, gtf, idx):
    subprocess.run([str(binary), "index", "--gtf", str(gtf), "--out", str(idx)],
                   check=True, capture_output=True, text=True)


def got(out):
    return {k: (r["cds_incomplete"], r["cds_length_mismatch"]) for k, r in summary_by_id(out).items()}


def want(cases, **override):
    return {k: override.get(k, (v[1], v[2])) for k, v in cases.items()}


def downgrade(v5: bytes, version: int) -> bytes:
    """The same index as fastCDS 2.4.0 (v4) / older (v3) wrote it: no CDS
    incompleteness vocabulary byte, no partial / codon bits (v3: no NF bits)."""
    assert struct.unpack_from("<I", v5, 4)[0] == 5
    u16 = lambda o: struct.unpack_from("<H", v5, o)[0]     # noqa: E731
    u32 = lambda o: struct.unpack_from("<I", v5, o)[0]     # noqa: E731
    out = bytearray(v5[:4]) + struct.pack("<I", version) + v5[8:9]
    off = 10

    def intervals(o):
        n = u32(o)
        o += 4
        for _ in range(n):
            o += 2 + u16(o) + fv._INTERVAL_FIXED
        return o

    start = off
    n = u32(off)
    off += 4
    for _ in range(n):
        for _ in range(4):
            off += 2 + u16(off)
        off = intervals(off + 4)
    n = u32(off)
    off += 4
    for _ in range(n):
        for _ in range(4):
            off += 2 + u16(off)
        out += v5[start:off]
        flags = v5[off] & (0x07 if version >= 4 else 0x01)
        out += bytes([flags, v5[off + 1]])
        start = off + 2
        off = intervals(start)
    assert off == len(v5)
    out += v5[start:off]
    return bytes(out)


@pytest.mark.parametrize("style", list(STYLES))
def test_cds_incomplete_by_annotation_style(binary, tmp_path, style):
    cases = STYLES[style]
    gtf, idx = tmp_path / "t.gtf", tmp_path / "t.idx"
    write_gtf(gtf, cases)
    build(binary, gtf, idx)
    assert struct.unpack_from("<I", idx.read_bytes(), 4)[0] == 5
    run_mapping(binary, idx, bed(cases), tmp_path / "via_index")
    assert got(tmp_path / "via_index") == want(cases)
    # mapping straight from the GTF gives the same
    out = tmp_path / "via_gtf"
    out.mkdir()
    (out / "q.bed").write_text(bed(cases))
    subprocess.run([str(binary), "map", "--gtf", str(gtf), "--bed", str(out / "q.bed"),
                    "--out-dir", str(out)], check=True, capture_output=True, text=True)
    assert got(out) == want(cases)


def test_vocabulary_byte(binary, tmp_path):
    """v5 header byte after the tag byte: bit 0 cds_*_NF used, bit 1 partial
    used, bit 2 codon lines present."""
    expect = {"refseq": 0x06, "gencode": 0x05, "generic": 0x04}
    for style, cases in STYLES.items():
        gtf, idx = tmp_path / f"{style}.gtf", tmp_path / f"{style}.idx"
        write_gtf(gtf, cases)
        build(binary, gtf, idx)
        assert idx.read_bytes()[9] == expect[style], style


def test_refseq_partial_without_codon_lines(binary, tmp_path):
    """partial "true" but no codon lines anywhere in the GTF: a partial CDS is
    incomplete at an unknown end -> NA (start if the phase shows it); a CDS
    without partial is complete."""
    cases = {
        "N_FULL": (dict(), "no", "false"),
        "N_PARTIAL": (dict(cds_attrs=P), "NA", "false"),
        "N_PARTIAL_REM": (dict(cds_attrs=P, nt=91), "NA", "true"),
        "N_PARTIAL_PHASE": (dict(cds_attrs=P, phase=1, nt=91), "start", "false"),
    }
    gtf, idx = tmp_path / "t.gtf", tmp_path / "t.idx"
    write_gtf(gtf, cases)
    build(binary, gtf, idx)
    run_mapping(binary, idx, bed(cases), tmp_path / "out")
    assert got(tmp_path / "out") == want(cases)


@pytest.mark.parametrize("style", list(STYLES))
def test_old_index_versions(binary, tmp_path, style):
    """v4 (fastCDS 2.4.0; the first Zenodo deposit is v3): NF tags as
    before when the index shows them; otherwise NA unless the phase shows a
    missing start. v3: no NF bits either."""
    cases = STYLES[style]
    gtf, idx = tmp_path / "t.gtf", tmp_path / "t.idx"
    write_gtf(gtf, cases)
    build(binary, gtf, idx)
    v5 = idx.read_bytes()
    expect_v4 = {
        "gencode": want(cases),
        "refseq": {k: ("start" if v[1] == "start" and "phase" in v[0] else "NA",
                       "true" if v[0].get("nt", 90) % 3 and "phase" not in v[0] else "false")
                   for k, v in cases.items()},
        "generic": want(cases),
    }[style]
    expect_v3 = {k: ("start" if "phase" in v[0] else "NA",
                     "true" if v[0].get("nt", 90) % 3 and "phase" not in v[0] else "false")
                 for k, v in cases.items()}
    if style == "gencode":
        # v3 never stored the NF tags: their ends are unknown (cds_length_mismatch
        # then flags the 3'-incomplete CDS whose length is not a multiple of 3)
        expect_v3["G_END_NF"] = ("NA", "true")
    for version, expect in ((4, expect_v4), (3, expect_v3)):
        old = tmp_path / f"v{version}.idx"
        old.write_bytes(downgrade(v5, version))
        run_mapping(binary, old, bed(cases), tmp_path / f"out_v{version}")
        assert got(tmp_path / f"out_v{version}") == expect, version
        # the Python index reader (validate's placement search) reads every version
        assert fv.annotation_transcripts(str(old)) == fv.annotation_transcripts(str(idx))
    assert fv.annotation_transcripts(str(idx)) == fv.annotation_transcripts(str(gtf))


def test_newer_index_rejected(binary, tmp_path):
    gtf, idx = tmp_path / "t.gtf", tmp_path / "t.idx"
    write_gtf(gtf, GENERIC)
    build(binary, gtf, idx)
    raw = bytearray(idx.read_bytes())
    raw[4:8] = struct.pack("<I", 6)
    bad = tmp_path / "v6.idx"
    bad.write_bytes(bytes(raw))
    (tmp_path / "q.bed").write_text(bed(GENERIC))
    p = subprocess.run([str(binary), "map", "--index", str(bad), "--bed", str(tmp_path / "q.bed"),
                        "--out-dir", str(tmp_path / "o")], capture_output=True, text=True)
    assert p.returncode != 0
    assert "Rebuild" in p.stderr
