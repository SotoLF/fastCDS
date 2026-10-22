"""UniProt features go only to ENSPs of the canonical isoform.

UniProt FT coordinates are on the displayed (canonical) sequence, while its
`DR Ensembl` lines can point at ENSPs of other isoforms, tagged `[ACC-n]`.
"""

from __future__ import annotations

import json
import sys

from conftest import REPO_ROOT

sys.path.insert(0, str(REPO_ROOT / "python"))
from fastCDS.prepare import _uniprot  # noqa: E402

SEQ = "MAKRGTEVLSDWQPNHYFIC"

DAT = f"""\
ID   MULTI_HUMAN             Reviewed;          20 AA.
AC   P99999; Q00000;
CC   -!- ALTERNATIVE PRODUCTS:
CC       Event=Alternative splicing; Named isoforms=2;
CC       Name=1;
CC         IsoId=P99999-2; Sequence=Displayed;
CC       Name=2;
CC         IsoId=P99999-1; Sequence=VSP_000001;
DR   Ensembl; ENST00000000001.1; ENSP00000000001.1; ENSG00000000001.1. [P99999-2]
DR   Ensembl; ENST00000000002.1; ENSP00000000002.1; ENSG00000000001.1. [P99999-1]
FT   DOMAIN          5..15
FT                   /note="Test domain"
SQ   SEQUENCE   20 AA;  2000 MW;  0000000000000000 CRC64;
     {SEQ[:10]} {SEQ[10:]}
//
ID   SINGLE_HUMAN            Reviewed;          20 AA.
AC   P88888;
DR   Ensembl; ENST00000000003.1; ENSP00000000003.2; ENSG00000000003.1.
FT   DOMAIN          2..10
FT                   /note="Other domain"
SQ   SEQUENCE   20 AA;  2000 MW;  0000000000000000 CRC64;
     {SEQ[:10]} {SEQ[10:]}
//
"""


def _parse(tmp_path):
    path = tmp_path / "entries.dat"
    path.write_text(DAT)
    return _uniprot.parse_dat(str(path), feature_types={"DOMAIN"})


def test_dat_keeps_only_canonical_isoform_xrefs(tmp_path):
    raw, entries, _ = _parse(tmp_path)
    multi = entries["P99999"]
    # The displayed isoform here is -2, not -1: the tag decides, not the suffix.
    assert multi.canonical == "P99999-2"
    assert multi.sequence == SEQ
    rows, rejected, _ = _uniprot.assign_ensps(raw, entries)
    ensps = sorted({r[0] for r in rows})
    assert ensps == ["ENSP00000000001", "ENSP00000000003"]
    assert any("isoform P99999-1" in why for _, why in rejected)


def test_sequence_check_drops_length_mismatch_keeps_substitutions(tmp_path):
    raw, entries, _ = _parse(tmp_path)
    pep = {
        "ENSP00000000001": SEQ[:-2],              # different protein
        "ENSP00000000003": "MAKWGTEVLSDWQPNHYFIC",  # reference allele differs
    }
    rows, rejected, report = _uniprot.assign_ensps(raw, entries, ensembl_pep=pep)
    assert sorted({r[0] for r in rows}) == ["ENSP00000000003"]
    status = {r[1]: r[3] for r in report}
    assert status["ENSP00000000001"] == "length_differs"
    assert status["ENSP00000000002"] == "other_isoform"
    assert status["ENSP00000000003"] == "substitutions"
    assert any("length differs" in why for _, why in rejected)


def test_json_reads_isoform_ids(tmp_path):
    entry = {
        "primaryAccession": "P99999",
        "sequence": {"value": SEQ},
        "comments": [{
            "commentType": "ALTERNATIVE PRODUCTS",
            "isoforms": [
                {"isoformIds": ["P99999-1"], "isoformSequenceStatus": "Displayed"},
                {"isoformIds": ["P99999-2"], "isoformSequenceStatus": "Described"},
            ],
        }],
        "uniProtKBCrossReferences": [
            {"database": "Ensembl", "id": "ENST00000000001.1",
             "isoformId": "P99999-1",
             "properties": [{"key": "ProteinId", "value": "ENSP00000000001.1"}]},
            {"database": "Ensembl", "id": "ENST00000000002.1",
             "isoformId": "P99999-2",
             "properties": [{"key": "ProteinId", "value": "ENSP00000000002.1"}]},
        ],
        "features": [{"type": "Domain", "location": {"start": {"value": 5},
                                                     "end": {"value": 15}},
                      "description": "Test domain"}],
    }
    path = tmp_path / "entry.json"
    path.write_text(json.dumps(entry))
    raw, entries, _ = _uniprot.parse_json(str(path), feature_types={"DOMAIN"})
    rows, _, _ = _uniprot.assign_ensps(raw, entries)
    assert {r[0] for r in rows} == {"ENSP00000000001"}


def test_isoform_entry_goes_to_that_isoform(tmp_path):
    """An isoform entry (REST P99999-2.json) carries features on its own
    sequence, so they belong to the ENSPs of P99999-2, not the canonical."""
    entry = {
        "primaryAccession": "P99999-2",
        "sequence": {"value": SEQ * 3},
        "uniProtKBCrossReferences": [
            {"database": "Ensembl", "isoformId": "P99999-1",
             "properties": [{"key": "ProteinId", "value": "ENSP00000000001.1"}]},
            {"database": "Ensembl", "isoformId": "P99999-2",
             "properties": [{"key": "ProteinId", "value": "ENSP00000000002.1"}]},
        ],
        "features": [{"type": "Domain", "location": {"start": {"value": 30},
                                                     "end": {"value": 50}}}],
    }
    path = tmp_path / "isoform.json"
    path.write_text(json.dumps(entry))
    raw, entries, _ = _uniprot.parse_json(str(path), feature_types={"DOMAIN"})
    rows, _, _ = _uniprot.assign_ensps(raw, entries)
    assert rows == [("ENSP00000000002", 30, 50, "DOMAIN", "")]
