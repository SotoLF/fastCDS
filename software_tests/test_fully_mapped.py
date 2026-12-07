"""map_completeness / map_incomplete_reason of `fastCDS map` (from the internal
fully_mapped): complete only when every requested nt was projected onto the
annotated CDS. A range that covers the partial first
codon of a 5'-incomplete CDS (first CDS frame 1 or 2) is `partial`; the
coordinates it gets are unchanged. Both strands, a CDS over three exons whose
inner pieces have non-zero frames, with and without a CDS-length mismatch;
coordinates are checked against an independent projection."""

from __future__ import annotations

import subprocess

import pytest

from conftest import read_tsv, run_mapping, summary_by_id

CDS_LENS = (10, 20)          # first two CDS pieces; windows 1-4 / 2-5 cross an intron


def write_gtf(path, strand, phase, mismatch):
    """One transcript, CDS over 3 exons; returns the genomic position of every
    CDS nt in transcript order and the codon lead."""
    lens = list(CDS_LENS) + [63 + phase + int(mismatch)]
    pieces, g = [], 1000
    for n in lens:
        pieces.append((g, g + n - 1))
        g += n + 100
    if strand == "-":
        pieces = [(10_000 - e, 10_000 - s) for s, e in pieces]
    attrs = ('gene_id "G1"; transcript_id "T1"; gene_name "G1"; protein_id "P1"; '
             'tag "cds_start_NF";' if phase else
             'gene_id "G1"; transcript_id "T1"; gene_name "G1"; protein_id "P1";')
    lo = min(s for s, _ in pieces)
    hi = max(e for _, e in pieces)
    lines = [f"chrS\tt\ttranscript\t{lo}\t{hi}\t.\t{strand}\t.\t{attrs}"]
    p = phase
    pos = []
    for n, ((s, e), length) in enumerate(zip(pieces, lens), 1):
        lines.append(f"chrS\tt\texon\t{s}\t{e}\t.\t{strand}\t.\t{attrs} exon_number \"{n}\";")
        lines.append(f"chrS\tt\tCDS\t{s}\t{e}\t.\t{strand}\t{p}\t{attrs} exon_number \"{n}\";")
        p = (3 - (length - p) % 3) % 3
        pos.extend(range(s, e + 1) if strand == "+" else range(e, s - 1, -1))
    path.write_text("\n".join(lines) + "\n")
    return pos, (3 - phase) % 3


@pytest.mark.parametrize("mismatch", [False, True])
@pytest.mark.parametrize("phase", [0, 1, 2])
@pytest.mark.parametrize("strand", ["+", "-"])
def test_fully_mapped_counts_every_requested_nt(binary, tmp_path, strand, phase, mismatch):
    gtf = tmp_path / "t.gtf"
    pos, lead = write_gtf(gtf, strand, phase, mismatch)
    idx = tmp_path / "t.idx"
    subprocess.run([str(binary), "index", "--gtf", str(gtf), "--out", str(idx)],
                   check=True, capture_output=True, text=True)
    plen = (len(pos) + lead) // 3
    windows = [(1, 1), (1, 4), (1, 10), (2, 5), (4, 8), (plen - 2, plen), (plen - 1, plen + 1),
               (plen + 1, plen + 2)]
    bed = "".join(f"P1\t{a}\t{b}\tW{a}_{b}\n" for a, b in windows)
    out = tmp_path / "out"
    run_mapping(binary, idx, bed, out)
    s = summary_by_id(out)
    seg = {}
    for r in read_tsv(out / "domain_cds_segments.tsv"):
        if r["overlaps_domain"] == "coding_overlap":
            seg.setdefault(r["input_id"], set()).update(
                range(int(r["feature_genomic_start"]),      # the row lies in the domain
                      int(r["feature_genomic_end"]) + 1))
    for a, b in windows:
        qid = f"W{a}_{b}"
        nts = [3 * (k - 1) + j - lead for k in range(a, b + 1) for j in range(3)]
        want = {pos[n] for n in nts if 0 <= n < len(pos)}
        projected = len(want)
        assert seg.get(qid, set()) == want, qid           # coordinates unchanged
        full = len(want) == len(nts)
        refused = not want                         # no requested nt in the CDS
        want = ("unmapped", "domain_beyond_protein_length") if refused else \
            (("complete", "-") if full else ("partial", "gtf_incomplete"))
        assert (s[qid]["map_completeness"], s[qid]["map_incomplete_reason"]) == want, qid
        # refused beyond the CDS: the transcript was resolved, its CDS flags kept
        assert s[qid]["cds_length_mismatch"] == str(mismatch).lower(), qid
        # mapped_length_nt: the projected nt, from map's own bounds
        assert s[qid]["requested_length_nt"] == str(len(nts)), qid
        assert s[qid]["mapped_length_nt"] == str(projected), qid
        # residue 1 of a lead-padded CDS is partial; every later start is not
        if a == 1 and lead and b <= plen:
            assert not full
        if a > 1 and b <= plen:
            assert full
