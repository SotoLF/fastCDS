"""Parse UniProt feature tables (.dat / REST .json) into fastCDS rows.

Extracted from `scripts/prepare_from_uniprot_features.py`. Supports both
the classic flat-file with ``FT`` records and the REST JSON output.

UniProt feature coordinates refer to the sequence of the entry: the canonical
("Displayed") isoform for a regular entry (P04637), or the isoform itself for
an isoform entry (P04637-2, e.g. from the REST API). The Ensembl
cross-references can point at ENSPs of other isoforms; those are tagged with
the isoform id, e.g.

    DR   Ensembl; ENST00000269305.9; ENSP00000269305.4; ENSG00000141510.18. [P04637-1]
    DR   Ensembl; ENST00000413465.6; ENSP00000410739.2; ENSG00000141510.18. [P04637-8]

Only the ENSPs of the entry's own isoform receive the features. Passing the
Ensembl peptide FASTA additionally checks each ENSP against the UniProt
sequence (see `assign_ensps`).
"""

from __future__ import annotations

import json
import re
from dataclasses import dataclass, field

from ._mapping import strip_version, open_text


DEFAULT_FEATURE_TYPES = {
    "DOMAIN", "REPEAT", "REGION", "ZN_FING", "DNA_BIND",
    "COILED", "TRANSMEM", "MOTIF", "TOPO_DOM",
}


# Match: "FT   DOMAIN          93..312" — fuzzy positions are skipped.
FT_HEADER_RE = re.compile(
    r"^FT\s+(\w+)\s+(?P<start><?\??\d+)\.\.(?P<end>>?\??\d+)"
)
FT_NOTE_RE = re.compile(r'/note="([^"]+)"')
FT_ID_RE   = re.compile(r'/id="([^"]+)"')
DR_ENSEMBL_RE = re.compile(r"^DR\s+Ensembl;\s+([^;\s]+);\s+([^;\s]+);\s+([^.\s]+)")
DR_ISOFORM_RE = re.compile(r"\[([^\]]+)\]\s*$")
DISPLAYED_RE = re.compile(r"IsoId=([^;,\s]+)[^;]*;\s*Sequence=Displayed")
AC_RE   = re.compile(r"^AC\s+([^;]+);")


@dataclass
class Entry:
    """The parts of a UniProt entry needed to place its features on ENSPs."""
    accession: str
    sequence: str = ""
    canonical: str = ""     # e.g. "P04637-1"; empty for single-isoform entries
    ensembl: list[tuple[str, str]] = field(default_factory=list)  # (ENSP, isoform or "")

    @property
    def isoform(self) -> str:
        """Isoform whose sequence, and feature coordinates, this entry holds."""
        if "-" in self.accession:
            return self.accession
        return self.canonical or f"{self.accession}-1"

    def split_ensps(self) -> tuple[list[str], list[tuple[str, str]]]:
        """(ENSPs of this entry's isoform, (ENSP, isoform) of the others).

        Untagged xrefs belong to the entry's sequence: UniProt only adds the
        tag when an entry has several isoforms.
        """
        keep: list[str] = []
        other: list[tuple[str, str]] = []
        for ensp, iso in self.ensembl:
            if not iso or iso == self.isoform:
                if ensp not in keep:
                    keep.append(ensp)
            else:
                other.append((ensp, iso))
        return keep, other


def parse_dat(path: str, *, feature_types: set[str]
              ) -> tuple[list, dict[str, Entry], list]:
    """Parse a UniProt .dat / .txt / .dat.gz flat-file.

    Returns ``(rows, entries_by_acc, rejected)``.
    """
    rows: list[tuple[str, int, int, str, str]] = []
    entries: dict[str, Entry] = {}
    rejected: list[tuple[str, str]] = []

    cur: Entry | None = None
    seq: list[str] = []
    in_seq = False
    pending: dict | None = None

    def flush_pending():
        nonlocal pending
        if pending and cur is not None:
            rows.append((cur.accession, pending["s"], pending["e"],
                         pending["domain"], pending["desc"]))
        pending = None

    def close_entry():
        nonlocal cur, seq, in_seq
        flush_pending()
        if cur is not None:
            cur.sequence = "".join(seq)
            entries[cur.accession] = cur
        cur, seq, in_seq = None, [], False

    with open_text(path) as fh:
        for line in fh:
            if line.startswith("ID ") or line.startswith("//"):
                close_entry()
                continue
            if in_seq:
                seq.append(line.replace(" ", "").strip())
                continue
            if line.startswith("AC "):
                m = AC_RE.match(line)
                if m and cur is None:
                    cur = Entry(m.group(1).strip())
                continue
            if line.startswith("SQ "):
                in_seq = True
                continue
            if cur is None:
                continue
            if line.startswith("CC ") and "Sequence=Displayed" in line:
                m = DISPLAYED_RE.search(line)
                if m:
                    cur.canonical = m.group(1)
                continue
            if line.startswith("DR "):
                m = DR_ENSEMBL_RE.match(line)
                if m:
                    iso = DR_ISOFORM_RE.search(line)
                    cur.ensembl.append((strip_version(m.group(2)),
                                        iso.group(1) if iso else ""))
                continue
            if not line.startswith("FT"):
                continue
            m = FT_HEADER_RE.match(line)
            if m:
                flush_pending()
                ftype = re.match(r"^FT\s+(\w+)", line).group(1)
                if ftype not in feature_types:
                    continue
                s_str = m.group("start").lstrip("<>?")
                e_str = m.group("end").lstrip("<>?")
                if not s_str.isdigit() or not e_str.isdigit():
                    rejected.append((line.rstrip("\n"),
                                     "fuzzy location, skipped"))
                    continue
                s, e = int(s_str), int(e_str)
                if e < s:
                    rejected.append((line.rstrip("\n"), "end<start"))
                    continue
                pending = {"s": s, "e": e, "type": ftype,
                           "domain": ftype, "desc": ""}
                continue
            if pending is not None:
                m_note = FT_NOTE_RE.search(line)
                if m_note:
                    pending["desc"] = re.sub(r"\s+", " ", m_note.group(1)).strip()
                    if pending["desc"] and len(pending["desc"]) <= 40:
                        pending["domain"] = (
                            pending["type"] + "_" +
                            re.sub(r"[^A-Za-z0-9_.-]+", "_", pending["desc"]))
                m_id = FT_ID_RE.search(line)
                if m_id:
                    pending["domain"] = pending["type"] + "_" + m_id.group(1)

        close_entry()

    return rows, entries, rejected


def parse_json(path: str, *, feature_types: set[str]
               ) -> tuple[list, dict[str, Entry], list]:
    """Parse a UniProt REST .json file (single entry, list, or `{results: [...]}`).

    Returns ``(rows, entries_by_acc, rejected)``.
    """
    rows: list[tuple[str, int, int, str, str]] = []
    entries: dict[str, Entry] = {}
    rejected: list[tuple[str, str]] = []

    def consume_entry(entry: dict):
        acc = entry.get("primaryAccession", "")
        if not acc:
            return
        ent = Entry(acc, sequence=(entry.get("sequence") or {}).get("value", ""))
        for xref in (entry.get("uniProtKBCrossReferences", []) or []):
            if xref.get("database") != "Ensembl":
                continue
            for prop in (xref.get("properties", []) or []):
                if prop.get("key") in ("ProteinId", "EnsemblProteinId") and prop.get("value"):
                    ent.ensembl.append((strip_version(prop["value"]),
                                        xref.get("isoformId") or ""))
        for comment in (entry.get("comments", []) or []):
            if comment.get("commentType") != "ALTERNATIVE PRODUCTS":
                continue
            for iso in (comment.get("isoforms", []) or []):
                if iso.get("isoformSequenceStatus") == "Displayed" and iso.get("isoformIds"):
                    ent.canonical = iso["isoformIds"][0]
        entries[acc] = ent

        for feat in (entry.get("features", []) or []):
            ftype = (feat.get("type") or "").upper().replace(" ", "_")
            if ftype not in feature_types and ftype.replace("-", "_") not in feature_types:
                continue
            loc = feat.get("location", {}) or {}
            s = (loc.get("start", {}) or {}).get("value")
            e = (loc.get("end", {}) or {}).get("value")
            if s is None or e is None or not isinstance(s, int) or not isinstance(e, int):
                rejected.append((json.dumps(feat), "fuzzy/missing location"))
                continue
            if e < s:
                rejected.append((json.dumps(feat), "end<start"))
                continue
            desc = (feat.get("description") or "").strip()
            domain_id = ftype
            fid = feat.get("featureId")
            if fid:
                domain_id = f"{ftype}_{fid}"
            elif desc:
                domain_id = (f"{ftype}_" +
                             re.sub(r"[^A-Za-z0-9_.-]+", "_", desc)[:40])
            rows.append((acc, s, e, domain_id,
                         re.sub(r"\s+", " ", desc).strip()))

    with open_text(path) as fh:
        first = fh.readline()
        fh.seek(0)
        if first.lstrip().startswith("{") and not first.lstrip().startswith('{"results"'):
            ok = True
            try:
                json.loads(first)
            except json.JSONDecodeError:
                ok = False
            if ok:
                for line in fh:
                    line = line.strip()
                    if not line: continue
                    try:
                        consume_entry(json.loads(line))
                    except json.JSONDecodeError as e:
                        rejected.append((line[:120], f"bad json: {e}"))
                return rows, entries, rejected
        doc = json.load(fh)
        if isinstance(doc, dict) and "results" in doc:
            for entry in doc["results"]:
                consume_entry(entry)
        elif isinstance(doc, list):
            for entry in doc:
                consume_entry(entry)
        elif isinstance(doc, dict):
            consume_entry(doc)
        else:
            rejected.append((str(type(doc)), "unrecognized JSON shape"))
    return rows, entries, rejected


SEQUENCE_REPORT_HEADER = ("accession", "protein_id", "isoform", "status",
                          "uniprot_length_aa", "ensembl_length_aa",
                          "n_substitutions")


def assign_ensps(raw: list[tuple[str, int, int, str, str]],
                 entries: dict[str, Entry],
                 *,
                 fallback=None,
                 ensembl_pep: dict[str, str] | None = None,
                 min_length: int = 5,
                 ) -> tuple[list, list, list]:
    """Turn UniProt feature rows into ENSP rows.

    Per accession, the candidate ENSPs are the inline Ensembl xrefs of the
    entry's isoform, or ``fallback.lookup(acc)`` when the entry has none.
    With ``ensembl_pep`` ({ENSP: sequence}) each candidate is also compared
    with the UniProt sequence: a length difference means a different protein
    and the ENSP is dropped; same-length substitutions (reference alleles
    that differ) are kept and reported.

    Returns ``(rows, rejected, sequence_report)``.
    """
    rows: list[tuple[str, int, int, str, str]] = []
    rejected: list[tuple[str, str]] = []
    report: list[tuple] = []
    targets: dict[str, list[str]] = {}

    def resolve(acc: str) -> list[str]:
        entry = entries.get(acc) or Entry(acc)
        keep, other = entry.split_ensps()
        for ensp, iso in other:
            rejected.append((f"{acc} {ensp}",
                             f"Ensembl xref is isoform {iso}; features are on "
                             f"{entry.isoform}"))
            report.append((acc, ensp, iso, "other_isoform", len(entry.sequence) or "NA",
                           "NA", "NA"))
        if not keep and not entry.ensembl and fallback is not None:
            keep = list(fallback.lookup(acc))
        if ensembl_pep is None or not entry.sequence:
            return keep
        checked = []
        for ensp in keep:
            pep = ensembl_pep.get(ensp)
            if pep is None:
                status, n_sub = "not_in_pep", "NA"
                checked.append(ensp)
            elif len(pep) != len(entry.sequence):
                status, n_sub = "length_differs", "NA"
                rejected.append((f"{acc} {ensp}",
                                 f"sequence length differs (UniProt "
                                 f"{len(entry.sequence)} aa, Ensembl {len(pep)} aa)"))
            else:
                n_sub = sum(a != b for a, b in zip(pep, entry.sequence))
                status = "identical" if n_sub == 0 else "substitutions"
                checked.append(ensp)
            report.append((acc, ensp, entry.isoform, status,
                           len(entry.sequence),
                           "NA" if pep is None else len(pep), n_sub))
        return checked

    for acc, s, e, did, desc in raw:
        if (e - s + 1) < min_length:
            continue
        if acc not in targets:
            targets[acc] = resolve(acc)
        if not targets[acc]:
            rejected.append((f"{acc} {s}-{e} {did}", "no ENSP"))
            continue
        for ensp in targets[acc]:
            rows.append((ensp, s, e, did, desc))
    return rows, rejected, report
