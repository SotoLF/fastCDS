"""Check a `fastCDS map` run against sequence, and correct it when possible.

fastCDS places residues on the genome from the annotation alone. That is exact
when the domain coordinates come from proteins translated from the reference
genome (Ensembl/GENCODE), but RefSeq and UniProt sequences follow the mRNA and
can disagree with the reference. This command reads a finished run and, given
the genome plus

  --proteins     the protein FASTA the coordinates came from: translates the
                 reported bases and flags residues the genome does not encode
                 (substitutions) and broken reading frames (indels);
  --transcripts  the real mRNA sequences (RefSeq rna.fna, MANE refseq_rna.fna;
                 not *_rna_from_genomic.fna, which is derived from the genome):
                 aligns each transcript to its exons, reports every
                 nucleotide difference, and recomputes the genomic
                 coordinates of each domain through the alignment, so
                 transcript/genome indels no longer shift them.

Both can be given. Outputs (next to the run, or in --out-dir):

  validation_proteins.tsv   --proteins: one row per protein
  validation_domains.tsv    --proteins: one row per domain
  validation_transcripts.tsv  --transcripts: one row per transcript
  adjusted_domains.tsv      --transcripts: original and corrected coordinates
  adjusted_domains.bed      --transcripts: BED12 with the corrected blocks
  transcript_differences.tsv  --transcripts: every genome/mRNA difference on the
                            genome (+ strand alleles, region, residue)

The original run is never modified. Any `map` output works: if the run has no
CDS table (--output introns / span / bed12), pass --index (or --gtf) and the
structure is regenerated for the mapped queries.

Only the standard library is used, so this runs from the plain `bin/fastCDS`
wrapper as well as from the pip install.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import mmap
import os
import re
import shutil
import subprocess
import sys
from collections import Counter
from dataclasses import dataclass, field

SUMMARY = "domain_mapping_summary.tsv"
SEGMENT_FILES = ("isoform_structure.tsv", "domain_cds_segments.tsv")
EXONIC = {"five_prime_UTR", "CDS", "three_prime_UTR"}
# Spaces between exons shorter than this (map's `gap` rows) are aligned too:
# the mRNA may or may not contain those genome bases.
SHORT_GAP_NT = 30
UNMAPPED_STATUSES = {
    "protein_not_in_index", "no_CDS_for_protein",
    "domain_beyond_protein_length", "no_overlap",
}

# More than this many isolated differences, or any premature stop, and we call
# it a frame problem rather than substitutions.
MAX_SUBSTITUTIONS = 10
# Share of checked proteins/transcripts that may disagree before we suspect
# the inputs (assembly or release mismatch) rather than the biology.
SUSPICIOUS_SHARE = 0.2

_BASES = "TCAG"
_STANDARD = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
_VERT_MITO = "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSS**VVVVAAAADDEEGGGG"
# Ensembl/UCSC names plus the RefSeq accessions of the human and mouse mtDNA.
MITO_CONTIGS = {"MT", "chrM", "M", "chrMT", "NC_012920.1", "NC_005089.1"}
_VERSION = re.compile(r"\.\d+")

ID_KINDS = [
    ("Ensembl protein", re.compile(r"^ENS[A-Z]*P\d")),
    ("Ensembl transcript", re.compile(r"^ENS[A-Z]*T\d")),
    ("RefSeq protein", re.compile(r"^[NXYWA]P_\d")),
    ("RefSeq transcript", re.compile(r"^[NX][MR]_\d")),
    ("UniProt accession", re.compile(
        r"^([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})(-\d+)?$")),
]


def _codon_table(aas: str) -> dict[str, str]:
    codons = (a + b + c for a in _BASES for b in _BASES for c in _BASES)
    return dict(zip(codons, aas))


STANDARD_TABLE = _codon_table(_STANDARD)
MITO_TABLE = _codon_table(_VERT_MITO)
_COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


def translate(nt: str, table: dict[str, str] = STANDARD_TABLE) -> str:
    """Translate whole codons; anything with a non-ACGT base becomes X."""
    get = table.get
    return "".join(get(nt[i:i + 3], "X") for i in range(0, len(nt) - 2, 3))


def revcomp(nt: str) -> str:
    return nt.translate(_COMPLEMENT)[::-1]


def strip_version(x: str) -> str:
    """Same rule as the C++ side: drop ".N", keep suffixes (NM_1.2_1 -> NM_1_1)."""
    return _VERSION.sub("", x, count=1)


def id_kind(x: str) -> str:
    for name, pat in ID_KINDS:
        if pat.match(x):
            return name
    return "other"


def describe_ids(ids) -> str:
    c = Counter(id_kind(i) for i in ids)
    n = sum(c.values()) or 1
    return ", ".join(f"{k} {100 * v / n:.0f}%" for k, v in c.most_common())


def warn(msg: str) -> None:
    print(f"[validate] warning: {msg}", file=sys.stderr)


# --------------------------------------------------------------------------- #
# Sequence access
# --------------------------------------------------------------------------- #

def read_chrom_aliases(path: str) -> dict[str, set[str]]:
    """Contig name aliases from NCBI's *_assembly_report.txt (sequence name,
    GenBank and RefSeq accessions, UCSC name) or from a plain two-column
    file (one pair of equivalent names per line)."""
    groups = []
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            names = {f[0], f[4], f[6], f[9]} if len(f) >= 10 else set(line.split()[:2])
            groups.append({n for n in names if n and n != "na"})
    alias: dict[str, set[str]] = {}
    for g in groups:
        for n in g:
            alias.setdefault(n, set()).update(g - {n})
    return alias


class Genome:
    """Random access to an uncompressed FASTA through its .fai index.

    A missing .fai is built on the fly (slow for a full genome; `samtools
    faidx` is much faster) and saved next to the FASTA when possible.
    """

    def __init__(self, path: str, aliases: dict[str, set[str]] | None = None):
        with open(path, "rb") as fh:
            if fh.read(2) == b"\x1f\x8b":
                raise SystemExit(
                    f"{path} is gzip-compressed. Decompress it first "
                    "(gunzip -k), then index with `samtools faidx`.")
        self.path = path
        self.aliases = aliases or {}
        self.index = self._load_fai(path)
        self._fh = open(path, "rb")
        self._mm = mmap.mmap(self._fh.fileno(), 0, access=mmap.ACCESS_READ)

    @staticmethod
    def _load_fai(path: str) -> dict[str, tuple[int, int, int, int]]:
        fai = path + ".fai"
        if not os.path.exists(fai):
            print(f"[validate] no {fai}; building it (run `samtools faidx` "
                  "to do this faster next time)", file=sys.stderr)
            rows = Genome._build_fai(path)
            try:
                with open(fai, "w") as out:
                    for name, (length, off, lb, lw) in rows.items():
                        out.write(f"{name}\t{length}\t{off}\t{lb}\t{lw}\n")
            except OSError:
                pass
            return rows
        rows = {}
        with open(fai) as fh:
            for line in fh:
                name, length, off, lb, lw = line.split("\t")[:5]
                rows[name] = (int(length), int(off), int(lb), int(lw))
        return rows

    @staticmethod
    def _build_fai(path: str) -> dict[str, tuple[int, int, int, int]]:
        rows = {}
        name = None
        length = off = lb = lw = 0
        pos = 0
        with open(path, "rb") as fh:
            for line in fh:
                if line.startswith(b">"):
                    if name is not None:
                        rows[name] = (length, off, lb, lw)
                    name = line[1:].split()[0].decode()
                    length = lb = lw = 0
                    off = pos + len(line)
                else:
                    if lb == 0:
                        lw = len(line)
                        lb = len(line.rstrip(b"\r\n"))
                    length += len(line.rstrip(b"\r\n"))
                pos += len(line)
        if name is not None:
            rows[name] = (length, off, lb, lw)
        return rows

    def resolve(self, chrom: str) -> str | None:
        """Find `chrom` in the FASTA: exact, through --chrom-alias, with or
        without a chr prefix, and the usual mtDNA names."""
        names = [chrom] + sorted(self.aliases.get(chrom, ()))
        candidates = names + [n[3:] if n.startswith("chr") else "chr" + n for n in names]
        if any(n in MITO_CONTIGS for n in names):
            candidates += sorted(MITO_CONTIGS)
        for c in candidates:
            if c in self.index:
                return c
        return None

    def fetch(self, contig: str, start: int, end: int) -> str:
        """1-based inclusive slice, uppercase."""
        length, off, lb, lw = self.index[contig]
        if start < 1 or end > length:
            raise IndexError(f"{contig}:{start}-{end} outside 1-{length}")
        s, e = start - 1, end - 1
        a = off + (s // lb) * lw + s % lb
        b = off + (e // lb) * lw + e % lb + 1
        return self._mm[a:b].replace(b"\n", b"").replace(b"\r", b"").decode().upper()


def fasta_id(header: str) -> str:
    """Ensembl (>ENSP... pep), RefSeq (>NP_000537.3 ...), UniProt
    (>sp|P04637|P53_HUMAN) and GENCODE (>ENST...|ENSG...|...) headers."""
    token = header[1:].split(None, 1)[0]
    if token.startswith(("sp|", "tr|")):
        token = token.split("|")[1]
    elif "|" in token:
        token = token.split("|")[0]
    return strip_version(token)


def read_fasta(path: str, wanted: set[str] | None = None
               ) -> tuple[dict[str, str], list[str]]:
    """{unversioned id: sequence} for the ids in `wanted` (all if None), plus a
    sample of the ids seen, for diagnostics."""
    seqs: dict[str, list[str]] = {}
    sample: list[str] = []
    cur: list[str] | None = None
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                sid = fasta_id(line)
                if len(sample) < 500:
                    sample.append(sid)
                cur = seqs.setdefault(sid, []) if wanted is None or sid in wanted else None
            elif cur is not None:
                cur.append(line.strip())
    return {k: "".join(v).upper() for k, v in seqs.items()}, sample


def read_proteins(path: str) -> dict[str, str]:
    """Protein FASTA -> {unversioned id: sequence}."""
    seqs, _ = read_fasta(path)
    return {k: v.rstrip("*") for k, v in seqs.items()}


def read_id_map(path: str) -> dict[str, str]:
    """Two columns: fastCDS id, id used in the FASTA."""
    out = {}
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            a, b = line.rstrip("\n").split("\t")[:2]
            out[strip_version(a)] = strip_version(b)
    return out


# --------------------------------------------------------------------------- #
# Reading a map run
# --------------------------------------------------------------------------- #

@dataclass
class CdsRow:
    g_start: int
    g_end: int
    nt_start: int
    nt_end: int
    in_domain: bool
    dom_g_start: int = 0
    dom_g_end: int = 0


@dataclass
class Query:
    input_id: str
    protein_id: str
    transcript_id: str
    gene_name: str
    chrom: str
    strand: str
    aa_start: int | None
    aa_end: int | None
    cds_start_phase: int | None
    rows: list[CdsRow] = field(default_factory=list)
    # Exonic pieces (UTR and CDS) in transcript order, when the run has them.
    exons: list[tuple[int, int, str]] = field(default_factory=list)


def _int(x: str) -> int | None:
    return None if x in ("", "NA") else int(x)


def segment_file(results: str, prefer_utr: bool = False) -> str | None:
    """isoform_structure.tsv has UTRs; domain_cds_segments.tsv is smaller."""
    order = SEGMENT_FILES if prefer_utr else SEGMENT_FILES[::-1]
    return next((os.path.join(results, f) for f in order
                 if os.path.exists(os.path.join(results, f))), None)


def read_run(results: str, prefer_utr: bool = False) -> tuple[list[Query], bool]:
    """Pair every mapped summary row with its feature rows.

    Both files are written in input order, one block per mapped query, so we
    walk them in parallel. A block ends when the query id changes or the
    genomic feature order stops increasing. Returns (queries, has_utr).
    """
    seg_path = segment_file(results, prefer_utr)
    queries: list[Query] = []
    with open(os.path.join(results, SUMMARY)) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["status"] in UNMAPPED_STATUSES:
                continue
            queries.append(Query(
                input_id=r["input_id"], protein_id=r["protein_id"],
                transcript_id=r["transcript_id"], gene_name=r["gene_name"],
                chrom=r["chrom"], strand=r["strand"],
                aa_start=_int(r["aa_start"]), aa_end=_int(r["aa_end"]),
                cds_start_phase=_int(r.get("cds_start_phase", "NA")),
            ))

    has_utr = seg_path.endswith("isoform_structure.tsv")
    qi = -1
    prev_key = prev_order = None
    exon_rows: list[tuple[int, int, int, str]] = []
    # Only the first query of each protein keeps the transcript structure;
    # later ones (other domains of the same protein) keep their domain rows.
    seen: set[str] = set()
    full = True

    def close_block():
        if qi >= 0 and full:
            exon_rows.sort()
            queries[qi].exons = [(s, e, k) for _, s, e, k in exon_rows]
        exon_rows.clear()

    with open(seg_path) as fh:
        reader = csv.reader(fh, delimiter="\t")
        col = {name: i for i, name in enumerate(next(reader))}
        c_type, c_id, c_pid = col["feature_type"], col["input_id"], col["protein_id"]
        c_order, c_otx = col["feature_order_genomic"], col["feature_order_transcript"]
        c_gs, c_ge = col["feature_genomic_start"], col["feature_genomic_end"]
        for r in reader:
            key = (r[c_id], r[c_pid])
            order = int(r[c_order])
            if key != prev_key or order <= prev_order:
                close_block()
                qi += 1
                full = key[1] not in seen
                seen.add(key[1])
            prev_key, prev_order = key, order
            kind = r[c_type]
            if kind == "intron" and int(r[col["feature_length_nt"]]) < SHORT_GAP_NT:
                kind = "gap"          # runs from before the gap feature type
            if kind not in EXONIC and kind != "gap":
                continue
            q = queries[qi]
            if (q.input_id, q.protein_id) != key:
                raise SystemExit(f"{seg_path}: rows out of step with {SUMMARY} "
                                 f"at query {key}")
            if full:
                exon_rows.append((int(r[c_otx]), int(r[c_gs]), int(r[c_ge]), kind))
            if kind != "CDS":
                continue
            in_dom = r[col["overlaps_domain"]] == "coding_overlap"
            if not full and not in_dom:
                continue
            q.rows.append(CdsRow(
                g_start=int(r[c_gs]), g_end=int(r[c_ge]),
                nt_start=int(r[col["cds_nt_start"]]),
                nt_end=int(r[col["cds_nt_end"]]),
                in_domain=in_dom,
                dom_g_start=int(r[col["domain_overlap_genomic_start"]]) if in_dom else 0,
                dom_g_end=int(r[col["domain_overlap_genomic_end"]]) if in_dom else 0,
            ))
        close_block()
    return queries, has_utr


def find_binary() -> str | None:
    """The C++ mapper: $FASTCDS_BIN, the repo build, the wheel, or PATH."""
    here = os.path.dirname(os.path.abspath(__file__))
    for c in (os.environ.get("FASTCDS_BIN"),
              os.path.join(here, "..", "..", "build", "fastCDS"),
              os.path.join(here, "_bin", "fastCDS-core"),
              shutil.which("fastCDS-core")):
        if c and os.path.isfile(c) and os.access(c, os.X_OK):
            return c
    return None


def regenerate_structure(results: str, annotation: str, out_dir: str) -> str:
    """Re-map the queries of `results` with --output isoform into
    out_dir/validate_structure and return that directory."""
    binary = find_binary()
    if binary is None:
        raise SystemExit("cannot find the fastCDS binary to regenerate the "
                         "structure (set FASTCDS_BIN)")
    work = os.path.join(out_dir, "validate_structure")
    os.makedirs(work, exist_ok=True)
    bed = os.path.join(work, "queries.bed")
    with open(os.path.join(results, SUMMARY)) as fh, open(bed, "w") as out:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["status"] in UNMAPPED_STATUSES:
                continue
            qid = r["protein_id"] if r["protein_id"] != "NA" else r["transcript_id"]
            fields = [qid]
            if r["aa_start"] != "NA":
                fields += [r["aa_start"], r["aa_end"]]
                if r["domain_id"] != "NA":
                    fields.append(r["domain_id"])
            out.write("\t".join(fields) + "\n")
    flag = "--gtf" if annotation.endswith((".gtf", ".gtf.gz")) else "--index"
    proc = subprocess.run([binary, "map", flag, annotation, "--bed", bed,
                           "--out-dir", work, "--output", "isoform"],
                          capture_output=True, text=True)
    if proc.returncode != 0:
        raise SystemExit(f"regenerating the structure failed:\n{proc.stderr}")
    print(f"[validate] regenerated transcript structure in {work}", file=sys.stderr)
    return work


def annotation_from_metadata(results: str) -> str | None:
    path = os.path.join(results, "run_metadata.json")
    try:
        with open(path) as fh:
            src = json.load(fh).get("annotation_source")
        return src if src and os.path.exists(src) else None
    except (OSError, ValueError):
        return None


# --------------------------------------------------------------------------- #
# Protein comparison
# --------------------------------------------------------------------------- #

@dataclass
class Comparison:
    status: str                      # ok | substitution | frameshift | indel
    diffs: list[tuple[int, str, str]]
    notes: set[str]
    window: tuple[int, int] | None   # residues of the reference affected


def _differences(obs: str, ref: str, first: int
                 ) -> tuple[list[tuple[int, str, str]], set[str]]:
    """Residue differences, minus the ones translation alone can't settle:
    X on either side, Sec/Pyl read through a stop codon, and a non-ATG start
    codon that the protein records as M."""
    diffs, notes = [], set()
    for i, (o, r) in enumerate(zip(obs, ref)):
        if o == r:
            continue
        pos = first + i
        if o == "X" or r == "X":
            notes.add("ambiguous_residue")
        elif r == "U" and o == "*":
            notes.add("selenocysteine")
        elif r == "O" and o == "*":
            notes.add("pyrrolysine")
        elif pos == 1 and r == "M":
            notes.add("non_ATG_start")
        else:
            diffs.append((pos, r, o))
    return diffs, notes


def compare(obs: str, ref: str, first: int = 1) -> Comparison:
    """Compare a translation with the reference residues it should encode.

    `first` is the residue number of obs[0] / ref[0] in the full protein.
    """
    diffs, notes = _differences(obs, ref, first)
    if len(obs) == len(ref):
        if not diffs:
            return Comparison("ok", [], notes, None)
        # Reference-allele differences are isolated residues (a stop codon
        # among them is a nonsense allele, like ACTN3 R577X). An out-of-frame
        # stretch differs almost everywhere.
        span = diffs[-1][0] - diffs[0][0] + 1
        out_of_frame = (len(diffs) > MAX_SUBSTITUTIONS
                        or (len(diffs) >= 3 and len(diffs) > span / 2))
        if not out_of_frame and any(o == "*" for _, _, o in diffs):
            notes.add("premature_stop")
        status = "frameshift" if out_of_frame else "substitution"
        return Comparison(status, diffs, notes, (diffs[0][0], diffs[-1][0]))

    # Different lengths: trim the shared prefix and suffix; what's left is
    # where the transcript and the genome disagree.
    n = min(len(obs), len(ref))
    p = 0
    while p < n and (obs[p] == ref[p] or "X" in (obs[p], ref[p])):
        p += 1
    s = 0
    while s < n - p and obs[-1 - s] == ref[-1 - s]:
        s += 1
    start = first + p
    end = max(start, first + len(ref) - 1 - s)
    return Comparison("indel", [], notes, (start, end))


def _fmt_diffs(diffs: list[tuple[int, str, str]], limit: int) -> str:
    shown = ",".join(f"{r}{pos}{o}" for pos, r, o in diffs[:limit])
    if len(diffs) > limit:
        shown += f",...(+{len(diffs) - limit})"
    return shown or "NA"


def _cds_bases(genome: Genome, contig: str, strand: str,
               pieces: list[tuple[int, int]]) -> str:
    seq = "".join(genome.fetch(contig, a, b) for a, b in pieces)
    return seq if strand == "+" else revcomp(seq)


def _protein_pieces(rows: list[CdsRow]) -> list[tuple[int, int]]:
    """Genomic pieces of the whole CDS in genomic order. Split rows of one
    CDS are contiguous on the CDS nt axis; a gap there means a broken run."""
    expected = 1
    for r in sorted(rows, key=lambda r: r.nt_start):
        if r.nt_start != expected:
            raise ValueError(f"CDS rows not contiguous at nt {expected}")
        expected = r.nt_end + 1
    return sorted((r.g_start, r.g_end) for r in rows)


def _domain_pieces(rows: list[CdsRow]) -> list[tuple[int, int]]:
    return sorted((r.dom_g_start, r.dom_g_end) for r in rows if r.in_domain)


def _lead(phase: int | None) -> int:
    return (3 - phase % 3) % 3 if phase else 0


def _translate_cds(nt: str, lead: int, ref_len: int, table: dict[str, str]) -> str:
    seq = "N" * lead + nt
    obs = translate(seq, table)
    # Some GTFs include the stop codon in the last CDS.
    if obs.endswith("*") and len(obs) == ref_len + 1:
        obs = obs[:-1]
    # A 3'-incomplete CDS can end in two bases that already fix the residue
    # (CTN is Leu whatever N is); NCBI translates those, so do the same.
    tail = seq[len(seq) - len(seq) % 3:]
    if len(tail) == 2 and len(obs) == ref_len - 1:
        aas = {table.get(tail + b) for b in "ACGT"}
        if len(aas) == 1:
            obs += aas.pop()
    return obs


def _table(q: Query, contig: str | None) -> dict[str, str]:
    mito = q.chrom in MITO_CONTIGS or contig in MITO_CONTIGS
    return MITO_TABLE if mito else STANDARD_TABLE


def _check_protein(q: Query, ref: str, genome: Genome, contig: str
                   ) -> tuple[Comparison, int]:
    table = _table(q, contig)
    nt = _cds_bases(genome, contig, q.strand, _protein_pieces(q.rows))
    lead = _lead(q.cds_start_phase)
    obs = _translate_cds(nt, lead, len(ref), table)
    cmp = compare(obs, ref)
    if cmp.status != "ok":
        # Runs from fastCDS < 2.4 ignored the first-CDS frame. If another
        # codon grid fits, say which.
        for alt in (0, 1, 2):
            if alt != lead and compare(_translate_cds(nt, alt, len(ref), table),
                                       ref).status == "ok":
                cmp.notes.add(f"fits_with_codon_lead_{alt}")
                break
    return cmp, len(obs)


def _check_domain(q: Query, ref: str, genome: Genome, contig: str) -> Comparison:
    nt = _cds_bases(genome, contig, q.strand, _domain_pieces(q.rows))
    if q.aa_start == 1:
        nt = "N" * _lead(q.cds_start_phase) + nt
    obs = translate(nt, _table(q, contig))
    expected = ref[q.aa_start - 1:q.aa_end]
    if len(obs) < len(expected):
        # Domain runs past the annotated CDS ('partial' in the summary):
        # compare the part that was mapped.
        expected = expected[:len(obs)]
    return compare(obs, expected, q.aa_start)


def _notes(notes: set[str]) -> str:
    return ",".join(sorted(notes)) or "NA"


def check_proteins(queries: list[Query], genome: Genome, proteins: dict[str, str],
                   id_map: dict[str, str] | None = None, max_positions: int = 20,
                   protein_rows=None, domain_rows=None):
    """Rows of validation_proteins.tsv and validation_domains.tsv, appended to
    the given sinks (lists by default)."""
    protein_rows = [] if protein_rows is None else protein_rows
    domain_rows = [] if domain_rows is None else domain_rows
    seen: dict[str, tuple[str, Comparison | None]] = {}

    for q in queries:
        ref_id = (id_map or {}).get(q.protein_id, q.protein_id)
        ref = proteins.get(ref_id)
        contig = genome.resolve(q.chrom)

        if q.protein_id not in seen:
            phase = "NA" if q.cds_start_phase is None else q.cds_start_phase
            row = [q.protein_id, ref_id, q.transcript_id, q.gene_name,
                   q.chrom, q.strand, phase, len(ref) if ref else "NA"]
            status = cmp = None
            if ref is None:
                status = "no_reference"
            elif contig is None:
                status = "contig_not_in_genome"
            else:
                try:
                    cmp, obs_len = _check_protein(q, ref, genome, contig)
                except (ValueError, IndexError):
                    # CDS rows with gaps on the nt axis or outside the contig.
                    status = "unreadable_cds"
            if cmp is None:
                seen[q.protein_id] = (status, None)
                row += ["NA", status, "NA", "NA", "NA", "NA", "NA"]
            else:
                seen[q.protein_id] = (cmp.status, cmp)
                row += [obs_len, cmp.status,
                        "NA" if cmp.status == "indel" else len(cmp.diffs),
                        cmp.window[0] if cmp.window else "NA",
                        cmp.window[1] if cmp.window else "NA",
                        _fmt_diffs(cmp.diffs, max_positions), _notes(cmp.notes)]
            protein_rows.append(row)

        if q.aa_start is None:
            continue
        pstatus, pcmp = seen[q.protein_id]
        pfirst = pcmp.window[0] if pcmp and pcmp.window else "NA"
        row = [q.input_id, q.protein_id, q.aa_start, q.aa_end]
        if pcmp is None:
            row += [pstatus, "NA", "NA", pstatus, pfirst, "NA"]
        elif q.aa_end > len(ref):
            row += ["beyond_reference", "NA", "NA", pstatus, pfirst, "NA"]
        else:
            cmp = _check_domain(q, ref, genome, contig)
            row += [cmp.status,
                    "NA" if cmp.status == "indel" else len(cmp.diffs),
                    _fmt_diffs(cmp.diffs, max_positions),
                    pstatus, pfirst, _notes(cmp.notes)]
        domain_rows.append(row)
    return protein_rows, domain_rows



# --------------------------------------------------------------------------- #
# Transcript alignment
# --------------------------------------------------------------------------- #

ANCHOR = 20        # bases that must agree to resume the alignment
MAX_SHIFT = 5000   # largest indel we look for


@dataclass
class Event:
    kind: str          # sub | ins (transcript-only bases) | del (genome-only bases)
    g: int             # position in the genome-side sequence
    t: int             # position in the transcript
    n: int             # bases involved
    ambiguous: bool = False   # indel inside a repeat: position not unique


def _resync(G: str, T: str, gi: int, tj: int) -> tuple[int, int] | None:
    """Smallest (a, b) such that G[gi+a:] and T[tj+b:] agree on ANCHOR bases,
    by total shift a + b; equal shifts (substitutions) win ties."""
    best = None
    a = 0
    while a <= MAX_SHIFT and gi + a + ANCHOR <= len(G):
        if best is not None and a > sum(best):
            break
        reach = MAX_SHIFT if best is None else sum(best) - a
        pos = T.find(G[gi + a:gi + a + ANCHOR], tj, min(len(T), tj + reach + ANCHOR))
        if pos >= 0:
            b = pos - tj
            if best is None or a + b < sum(best) or (a + b == sum(best) and a == b):
                best = (a, b)
        a += 1
    return best


def align(G: str, T: str, gi: int = 0, tj: int = 0
          ) -> tuple[list[tuple[int, int, int]], list[Event]]:
    """Align two nearly identical sequences: runs of identity broken by a
    few substitutions and indels. Returns matched blocks (g, t, length) and
    events. Extending each match as far as it goes places an indel at the
    3'-most position of a repeat (the HGVS convention); such indels are
    marked ambiguous."""
    blocks: list[tuple[int, int, int]] = []
    events: list[Event] = []
    nG, nT = len(G), len(T)
    while gi < nG and tj < nT:
        g0, t0 = gi, tj
        while gi < nG and tj < nT and G[gi] == T[tj]:
            gi += 1
            tj += 1
        if gi > g0:
            blocks.append((g0, t0, gi - g0))
        if gi >= nG or tj >= nT:
            break
        step = _resync(G, T, gi, tj)
        if step is None:
            break
        a, b = step
        m = min(a, b)
        if m:
            events.append(Event("sub", gi, tj, m))
            blocks.append((gi, tj, m))           # aligned 1:1, bases differ
        # An indel is ambiguous when it can slide one base 5': the base
        # before it equals its last base.
        if a > b:
            g = gi + m
            amb = g > 0 and G[g - 1] == G[gi + a - 1]
            events.append(Event("del", g, tj + m, a - b, amb))
        elif b > a:
            g = gi + m
            amb = g > 0 and G[g - 1] == T[tj + b - 1]
            events.append(Event("ins", g, tj + m, b - a, amb))
        gi += a
        tj += b
    return blocks, events


@dataclass
class TxAlignment:
    status: str               # identical | aligned | unalignable | no_transcript | contig_not_in_genome
    mode: str = "exons"       # exons (UTRs included) | cds
    events: list[Event] = field(default_factory=list)   # genome vs mRNA differences
    cds_first: int = 0        # first / last annotated CDS base on the genome side
    cds_last: int = 0
    cds_t: int = -1           # first CDS base in the transcript
    # Annotated CDS with the genome/mRNA differences applied, one entry per
    # coding base: (genomic position or -1 when the genome lacks the base,
    # transcript index, genome-side base). Only kept when the CDS is affected.
    cds_bases: list[tuple[int, int, str]] | None = None
    first_moved: int | None = None   # index in cds_bases where positions start to move
    differences: list[list] = field(default_factory=list)  # rows of transcript_differences.tsv


def _pieces(q: Query, use_utr: bool) -> list[tuple[int, int, str]]:
    pieces = q.exons if use_utr else [(r.g_start, r.g_end, "CDS") for r in q.rows]
    return sorted(pieces, reverse=(q.strand == "-"))


def _spliced(q: Query, genome: Genome, contig: str, pieces
             ) -> tuple[str, list[int], int, int]:
    """Spliced sequence in transcript orientation, the genomic coordinate of
    each base, and the first/last CDS base."""
    seq: list[str] = []
    pos: list[int] = []
    first = last = None
    for s, e, kind in pieces:
        nt = genome.fetch(contig, s, e)
        if q.strand == "+":
            seq.append(nt)
            pos.extend(range(s, e + 1))
        else:
            seq.append(revcomp(nt))
            pos.extend(range(e, s - 1, -1))
        if kind == "CDS":
            if first is None:
                first = len(pos) - (e - s + 1)
            last = len(pos) - 1
    return "".join(seq), pos, first or 0, last or 0


def _coding_positions(q: Query) -> list[int]:
    """Genomic coordinate of every annotated coding base, in translation
    order. Programmed frameshifts show up as skipped or repeated bases."""
    out: list[int] = []
    for s, e, _ in _pieces(q, False):
        out.extend(range(s, e + 1) if q.strand == "+" else range(e, s - 1, -1))
    return out


def align_transcript(q: Query, genome: Genome, contig: str, T: str,
                     use_utr: bool) -> TxAlignment:
    mode = "exons" if use_utr else "cds"
    G, gpos, cds_first, cds_last = _spliced(q, genome, contig, _pieces(q, use_utr))
    if use_utr and G == T:
        return TxAlignment("identical", mode, [], cds_first, cds_last, cds_first)
    if not use_utr:
        off = T.find(G)
        if off >= 0:
            return TxAlignment("identical", mode, [], 0, len(G) - 1, off)

    gi = tj = 0
    if not use_utr:
        # Only the CDS is on the genome side: find where it starts in the mRNA.
        for a in range(0, max(0, min(len(G) - ANCHOR, 200))):
            pos = T.find(G[a:a + ANCHOR])
            if pos >= 0:
                gi, tj = a, pos
                break
        else:
            return TxAlignment("unalignable", mode)
    blocks, events = align(G, T, gi, tj)
    if sum(n for _, _, n in blocks) < 0.8 * (min(len(G), len(T)) if use_utr else len(G)):
        return TxAlignment("unalignable", mode)
    gap_pos = {p for s, e, kind in _pieces(q, use_utr) if kind == "gap"
               for p in range(s, e + 1)}
    if gap_pos:
        _snap_deletions_to_gaps(G, blocks, events, {i for i, p in enumerate(gpos) if p in gap_pos})

    g2t = [-1] * len(G)
    for g0, t0, n in blocks:
        for i in range(n):
            g2t[g0 + i] = t0 + i
    cds_t = g2t[cds_first] if g2t[cds_first] >= 0 else tj - gi
    tx = TxAlignment("aligned", mode, events, cds_first, cds_last, cds_t)
    tx.differences = _located_differences(q, G, gpos, T, events, cds_first, cds_last, cds_t)
    if not any(cds_first <= e.g <= cds_last for e in events):
        return tx                       # coding bases untouched

    # Walk the annotated CDS and apply the genome/mRNA differences: bases the
    # mRNA has and the genome lacks are inserted (no genomic coordinate) and
    # genome-only bases are dropped. A base the annotation itself skips
    # (programmed frameshift) is in both sequences, so it stays skipped.
    g_of = {p: i for i, p in enumerate(gpos)}
    insert_at = {e.g: e for e in events if e.kind == "ins"}
    dropped = {e.g + k for e in events if e.kind == "del" for k in range(e.n)}
    gap_pos = {p for s, e, kind in _pieces(q, use_utr) if kind == "gap"
               for p in range(s, e + 1)}
    bases: list[tuple[int, int, str]] = []
    prev_g = None

    def moved():
        if tx.first_moved is None:
            tx.first_moved = len(bases)

    def mrna_only_before(g):
        ins = insert_at.get(g)
        if ins is not None and prev_g == g - 1:
            moved()
            bases.extend((-1, ins.t + k, "-") for k in range(ins.n))

    for p in _coding_positions(q):
        g = g_of.get(p)
        if g is None:
            continue
        if prev_g is not None and g > prev_g + 1:
            # Genome bases between two CDS pieces that the annotation left out
            # (a `gap`): coding if the mRNA has them, genome-only otherwise.
            for gg in range(prev_g + 1, g):
                if gpos[gg] not in gap_pos:
                    continue      # skipped on purpose: programmed frameshift
                mrna_only_before(gg)
                prev_g = gg
                if gg not in dropped:
                    moved()
                    bases.append((gpos[gg], g2t[gg], G[gg]))
        mrna_only_before(g)
        prev_g = g
        if g in dropped:
            moved()
            continue
        bases.append((p, g2t[g], G[g]))
    tx.cds_bases = bases
    return tx


def _snap_deletions_to_gaps(G: str, blocks: list[tuple[int, int, int]],
                            events: list[Event], gap_g: set[int]) -> None:
    """A genome-only stretch can often sit at several places that give the
    same mRNA (repeats, motifs like CTGCAG). align() picks the 3'-most. When
    the annotation left a gap of the same length nearby and removing the gap
    instead yields the same sequence, put the deletion on the gap, so the
    alignment agrees with the annotated structure and no coordinate moves."""
    runs, cur = [], []
    for i in sorted(gap_g):
        if cur and i != cur[-1] + 1:
            runs.append(cur)
            cur = []
        cur.append(i)
    if cur:
        runs.append(cur)
    for ev in events:
        if ev.kind != "del":
            continue
        for run in runs:
            s, n = run[0], len(run)
            if n != ev.n or s == ev.g or abs(s - ev.g) > 50:
                continue
            lo, hi = min(s, ev.g), max(s, ev.g) + n
            if G[lo:s] + G[s + n:hi] != G[lo:ev.g] + G[ev.g + n:hi]:
                continue
            before = next((i for i, (g0, t0, m) in enumerate(blocks)
                           if g0 + m == ev.g and t0 + m == ev.t), None)
            after = next((i for i, (g0, t0, _) in enumerate(blocks)
                          if g0 == ev.g + ev.n and t0 == ev.t), None)
            if before is None or after is None:
                break
            k = s - ev.g          # < 0: move 5', > 0: move 3'
            g0, t0, m0 = blocks[before]
            g1, t1, m1 = blocks[after]
            if m0 + k <= 0 or m1 - k <= 0:
                break
            blocks[before] = (g0, t0, m0 + k)
            blocks[after] = (g1 + k, t1 + k, m1 - k)
            ev.g += k
            ev.t += k
            break


def _located_differences(q: Query, G: str, gpos: list[int], T: str, events: list[Event],
                         cds_first: int, cds_last: int, cds_t: int) -> list[list]:
    """One row per genome/mRNA difference, placed on the genome. Alleles are
    given on the + strand, like a VCF, so they can be joined with variant
    databases. An insertion in the mRNA is placed between its two flanking
    genome bases."""
    minus = q.strand == "-"
    lead = _lead(q.cds_start_phase)

    def fwd(seq: str) -> str:
        return (revcomp(seq) if minus else seq) or "-"

    rows = []
    for e in events:
        if e.kind == "ins":
            flank = [gpos[i] for i in (e.g - 1, e.g) if 0 <= i < len(gpos)]
            start, end = min(flank), max(flank)
            genome_allele, mrna_allele = "-", fwd(T[e.t:e.t + e.n])
            kind = "transcript_insertion"
        else:
            span = gpos[e.g:e.g + e.n]
            start, end = min(span), max(span)
            genome_allele = fwd(G[e.g:e.g + e.n])
            mrna_allele = fwd(T[e.t:e.t + e.n]) if e.kind == "sub" else "-"
            kind = "substitution" if e.kind == "sub" else "transcript_deletion"
        if e.g < cds_first:
            region, residue = "5'UTR", "NA"
        elif e.g > cds_last:
            region, residue = "3'UTR", "NA"
        else:
            region, residue = "CDS", (e.t - cds_t + lead) // 3 + 1
        rows.append([q.transcript_id, q.protein_id, q.gene_name, q.chrom, q.strand,
                     region, kind, start, end, genome_allele, mrna_allele,
                     e.t + 1, residue, str(e.ambiguous).lower()])
    return rows


def _blocks(coords: list[int]) -> list[tuple[int, int]]:
    """Group genomic coordinates into contiguous (start, end) blocks, sorted."""
    out: list[list[int]] = []
    for c in sorted(set(coords)):
        if out and c == out[-1][1] + 1:
            out[-1][1] = c
        else:
            out.append([c, c])
    return [(a, b) for a, b in out]


def _fmt_blocks(blocks: list[tuple[int, int]]) -> str:
    return ",".join(f"{a}-{b}" for a, b in blocks) or "NA"


def adjust_domain(q: Query, tx: TxAlignment, T: str, contig: str | None,
                  ref: str | None = None) -> dict:
    """Corrected coordinates of one domain through the transcript alignment.
    With the source protein, also checks what the genome encodes at the
    corrected coordinates (bases the genome lacks count as unknown)."""
    original = _blocks([c for s, e in _domain_pieces(q.rows) for c in range(s, e + 1)])
    row = {"original_blocks": original, "corrected_blocks": original,
           "status": "ok", "genome_nt_diffs": 0, "absent_in_genome_nt": 0,
           "ambiguous_repeat": False, "aa_changes": [], "vs_protein": "NA"}
    if tx.cds_bases is None:
        return row

    lead = _lead(q.cds_start_phase)
    bases = tx.cds_bases
    span = bases[max(0, 3 * (q.aa_start - 1) - lead):3 * q.aa_end - lead]
    corrected = _blocks([p for p, _, _ in span if p >= 0])
    subs = sum(1 for p, t, b in span if p >= 0 and t >= 0 and T[t] != b)
    ts = [t for _, t, _ in span if t >= 0]
    row.update(corrected_blocks=corrected, genome_nt_diffs=subs,
               absent_in_genome_nt=sum(1 for p, _, _ in span if p < 0),
               ambiguous_repeat=bool(ts) and any(
                   e.ambiguous and min(ts) <= e.t <= max(ts)
                   for e in tx.events if e.kind != "sub"))

    # Residues the genome encodes differently from the mRNA at the corrected position.
    table = _table(q, contig)
    padded = [(-1, -1, "N")] * lead + bases
    changes = []
    encoded = []
    for k in range(q.aa_start, q.aa_end + 1):
        codon = padded[3 * (k - 1):3 * k]
        if len(codon) < 3:
            break
        mrna = "".join(T[t] if t >= 0 else "N" for _, t, _ in codon)
        gen = "".join(b if p >= 0 else "N" for p, _, b in codon)
        a, b = table.get(mrna, "X"), table.get(gen, "X")
        encoded.append(b)
        if a != b:
            changes.append((k, a, b))
    row["aa_changes"] = changes
    if ref is not None and encoded:
        obs = "".join(encoded)
        exp = ref[q.aa_start - 1:q.aa_start - 1 + len(obs)]
        if obs.endswith("*") and len(obs) == len(exp) + 1:
            obs = obs[:-1]
        row["vs_protein"] = compare(obs, exp, q.aa_start).status

    if corrected != original:
        row["status"] = "corrected"
    elif subs:
        row["status"] = "ok_substitutions"
    return row


def check_transcripts(queries: list[Query], genome: Genome, transcripts: dict[str, str],
                      use_utr: bool, tx_map: dict[str, str] | None,
                      proteins: dict[str, str] | None, protein_map: dict[str, str] | None,
                      max_positions: int, tx_rows=None, dom_rows=None, bed=None,
                      diff_rows=None):
    """Rows of validation_transcripts.tsv, adjusted_domains.tsv and the BED12,
    appended to the given sinks (lists by default)."""
    tx_rows = [] if tx_rows is None else tx_rows
    dom_rows = [] if dom_rows is None else dom_rows
    bed = [] if bed is None else bed
    diff_rows = [] if diff_rows is None else diff_rows
    done: dict[str, TxAlignment] = {}
    for q in queries:
        tid = (tx_map or {}).get(q.transcript_id, q.transcript_id)
        contig = genome.resolve(q.chrom)
        T = transcripts.get(tid, "")
        if q.transcript_id not in done:
            if contig is None:
                tx = TxAlignment("contig_not_in_genome")
            elif not T:
                tx = TxAlignment("no_transcript")
            elif (use_utr and not q.exons) or not q.rows:
                tx = TxAlignment("unalignable")
            else:
                try:
                    tx = align_transcript(q, genome, contig, T, use_utr)
                except (IndexError, ValueError):
                    tx = TxAlignment("unalignable")
            done[q.transcript_id] = tx
            for d in tx.differences:
                diff_rows.append(d)
            tx.differences = []
            tx_rows.append(_transcript_row(q, tid, tx, T, genome, contig,
                                           proteins, protein_map))
        tx = done[q.transcript_id]

        if q.aa_start is None:
            continue
        base = [q.input_id, q.protein_id, q.transcript_id, q.chrom, q.strand,
                q.aa_start, q.aa_end]
        if tx.status not in ("identical", "aligned"):
            original = _blocks([c for s, e in _domain_pieces(q.rows) for c in range(s, e + 1)])
            dom_rows.append(base + [tx.status, _span(original), _fmt_blocks(original),
                                    "NA", "NA", "NA", "NA", "NA", "NA", "NA"])
            continue
        ref = (proteins.get((protein_map or {}).get(q.protein_id, q.protein_id))
               if proteins is not None else None)
        r = adjust_domain(q, tx, T, contig, ref)
        dom_rows.append(base + [
            r["status"], _span(r["original_blocks"]), _fmt_blocks(r["original_blocks"]),
            _span(r["corrected_blocks"]), _fmt_blocks(r["corrected_blocks"]),
            r["genome_nt_diffs"], r["absent_in_genome_nt"],
            str(r["ambiguous_repeat"]).lower(),
            _fmt_diffs(r["aa_changes"], max_positions), r["vs_protein"],
        ])
        bed.append(_bed12(q, r["corrected_blocks"], r["status"]))
    return tx_rows, dom_rows, bed


def _span(blocks: list[tuple[int, int]]) -> str:
    return f"{blocks[0][0]}-{blocks[-1][1]}" if blocks else "NA"


def _bed12(q: Query, blocks: list[tuple[int, int]], status: str) -> str:
    if not blocks:
        return ""
    start, end = blocks[0][0] - 1, blocks[-1][1]
    sizes = ",".join(str(b - a + 1) for a, b in blocks)
    starts = ",".join(str(a - 1 - start) for a, _ in blocks)
    rgb = "220,50,47" if status == "corrected" else "120,120,120"
    return "\t".join(map(str, [q.chrom, start, end, q.input_id, 0, q.strand,
                               start, end, rgb, len(blocks), sizes, starts]))


def _transcript_row(q: Query, tid: str, tx: TxAlignment, T: str,
                    genome: Genome, contig: str | None,
                    proteins: dict[str, str] | None,
                    protein_map: dict[str, str] | None) -> list:
    row = [q.transcript_id, tid, q.protein_id, q.gene_name, q.chrom, q.strand]
    if tx.status not in ("identical", "aligned"):
        return row + [tx.status, tx.mode if tx.status == "unalignable" else "NA",
                      "NA", "NA", "NA", "NA", "NA", "NA", "NA", "NA"]
    in_cds = [e for e in tx.events if tx.cds_first <= e.g <= tx.cds_last]
    in_utr = [e for e in tx.events if not tx.cds_first <= e.g <= tx.cds_last]
    cds_subs = sum(e.n for e in in_cds if e.kind == "sub")
    cds_indels = [e for e in in_cds if e.kind != "sub"]
    if not tx.events:
        status = "identical"
    elif cds_indels:
        status = "cds_indel"
    elif cds_subs:
        status = "cds_substitution"
    else:
        status = "utr_only"
    lead = _lead(q.cds_start_phase)
    first_shift = ((tx.first_moved + lead) // 3 + 1
                   if tx.first_moved is not None else "NA")
    vs_protein = "NA"
    if proteins is not None:
        ref = proteins.get((protein_map or {}).get(q.protein_id, q.protein_id))
        if ref is not None:
            if tx.cds_bases is not None:
                coding = "".join(T[t] if t >= 0 else "N" for _, t, _ in tx.cds_bases)
            else:
                # No coding differences: the annotated CDS read from the genome
                # is the mRNA's coding sequence, programmed frameshifts included.
                coding = _cds_bases(genome, contig, q.strand, _protein_pieces(q.rows))
            obs = _translate_cds(coding, lead, len(ref), _table(q, None))
            vs_protein = compare(obs, ref).status
    return row + [
        status, tx.mode, cds_subs, len(cds_indels),
        sum(e.n for e in cds_indels if e.kind == "ins"),
        sum(e.n for e in cds_indels if e.kind == "del"),
        len(in_utr), first_shift,
        str(any(e.ambiguous for e in in_cds)).lower(), vs_protein,
    ]


# --------------------------------------------------------------------------- #
# Input checks
# --------------------------------------------------------------------------- #

def check_contigs(queries: list[Query], genome: Genome) -> None:
    chroms = {q.chrom for q in queries}
    missing = sorted(c for c in chroms if genome.resolve(c) is None)
    if not chroms or not missing:
        return
    if len(missing) == len(chroms):
        raise SystemExit(
            "none of the run's chromosomes are in the genome FASTA.\n"
            f"  run:    {', '.join(sorted(chroms)[:5])}\n"
            f"  genome: {', '.join(list(genome.index)[:5])}\n"
            "  Pass --chrom-alias (NCBI *_assembly_report.txt, or a two-column "
            "name map), or use the genome of the same annotation.")
    n = sum(1 for q in queries if q.chrom in missing)
    warn(f"{len(missing)} contigs ({n} queries) not in the genome, e.g. "
         f"{', '.join(missing[:3])}; those rows are reported as contig_not_in_genome")


def check_ids(label: str, needed: set[str], found: set[str], sample: list[str],
              map_flag: str) -> None:
    if not needed:
        return
    hit = len(needed & found)
    if hit == 0:
        raise SystemExit(
            f"none of the run's {label} ids are in the {label} FASTA.\n"
            f"  run ids:   {describe_ids(needed)} (e.g. {', '.join(sorted(needed)[:3])})\n"
            f"  FASTA ids: {describe_ids(sample)} (e.g. {', '.join(sample[:3])})\n"
            f"  Use the FASTA of the same annotation, or pass {map_flag} "
            "(two columns: run id, FASTA id).")
    if hit < 0.5 * len(needed):
        warn(f"only {hit} of {len(needed)} {label} ids are in the FASTA "
             "(different release?); the rest are reported as missing")


def check_share(label: str, bad: int, total: int, hint: str) -> None:
    if total >= 50 and bad > SUSPICIOUS_SHARE * total:
        warn(f"{bad} of {total} {label} disagree with the genome. That is far "
             f"more than real annotations show; {hint}")


# --------------------------------------------------------------------------- #
# Output
# --------------------------------------------------------------------------- #

PROTEIN_HEADER = [
    "protein_id", "reference_id", "transcript_id", "gene_name", "chrom",
    "strand", "cds_start_phase", "reference_length_aa", "translated_length_aa",
    "status", "n_diff", "diff_window_start", "diff_window_end",
    "diff_positions", "notes",
]
DOMAIN_HEADER = [
    "input_id", "protein_id", "aa_start", "aa_end", "status", "n_diff",
    "diff_positions", "protein_status", "protein_first_diff", "notes",
]
TRANSCRIPT_HEADER = [
    "transcript_id", "fasta_id", "protein_id", "gene_name", "chrom", "strand",
    "status", "aligned_on", "cds_substituted_nt", "cds_indels",
    "cds_transcript_only_nt", "cds_genome_only_nt", "utr_events",
    "first_shifted_residue", "cds_ambiguous_repeat", "translation_vs_protein",
]
DIFFERENCE_HEADER = [
    "transcript_id", "protein_id", "gene_name", "chrom", "strand", "region",
    "kind", "genomic_start", "genomic_end", "genome_allele", "transcript_allele",
    "transcript_position", "residue", "ambiguous_repeat",
]
ADJUSTED_HEADER = [
    "input_id", "protein_id", "transcript_id", "chrom", "strand", "aa_start",
    "aa_end", "status", "original_span", "original_blocks", "corrected_span",
    "corrected_blocks", "genome_nt_diffs", "absent_in_genome_nt",
    "ambiguous_repeat", "aa_changes", "corrected_vs_protein",
]


class TableSink:
    """Writes rows as they are produced and counts one status column, so a
    million-domain run never holds its tables in memory."""

    def __init__(self, path: str, header: list[str] | None, status_col: int | None = None):
        self._fh = open(path, "w", newline="")
        self._w = csv.writer(self._fh, delimiter="\t", lineterminator="\n")
        if header:
            self._w.writerow(header)
        self.status_col = status_col
        self.counts: Counter = Counter()

    def append(self, row) -> None:
        if not row:
            return
        if isinstance(row, str):          # pre-formatted line (BED)
            self._fh.write(row + "\n")
            return
        self._w.writerow(row)
        if self.status_col is not None:
            self.counts[row[self.status_col]] += 1

    def close(self) -> None:
        self._fh.close()

    def tally(self) -> str:
        return ", ".join(f"{k} {v}" for k, v in self.counts.most_common())


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(
        prog="fastCDS validate",
        description="Check a `fastCDS map` run against the genome plus the "
                    "source proteins and/or transcripts; with transcripts, "
                    "also correct the coordinates.",
        epilog="Protein statuses: ok, substitution, frameshift, indel, "
               "beyond_reference, no_reference, contig_not_in_genome. "
               "Transcript statuses: identical, utr_only, cds_substitution, "
               "cds_indel, unalignable, no_transcript. Domain correction: ok, "
               "ok_substitutions (coordinates unchanged, genome differs), "
               "corrected (coordinates moved through the alignment).")
    p.add_argument("--results", required=True,
                   help="Output directory of `fastCDS map` (any --output).")
    p.add_argument("--genome", required=True,
                   help="Uncompressed genome FASTA of the same assembly as the "
                        "GTF. A .fai next to it is used if present.")
    p.add_argument("--proteins",
                   help="Protein FASTA the domain coordinates refer to "
                        "(Ensembl pep.all, RefSeq protein.faa, UniProt). May be gzipped.")
    p.add_argument("--transcripts",
                   help="mRNA FASTA (RefSeq rna.fna, MANE refseq_rna.fna). Must be "
                        "the real transcript sequences, not *_rna_from_genomic.fna. "
                        "May be gzipped.")
    p.add_argument("--id-map", help="TSV: run protein_id -> protein FASTA id.")
    p.add_argument("--transcript-id-map",
                   help="TSV: run transcript_id -> transcript FASTA id.")
    p.add_argument("--chrom-alias",
                   help="Contig name map: NCBI *_assembly_report.txt or two columns.")
    p.add_argument("--index", help="fastCDS index (or GTF) used for the run; needed "
                                   "only when the run has no CDS table.")
    p.add_argument("--gtf", help="Alternative to --index.")
    p.add_argument("--out-dir", help="Where to write the tables. Default: --results.")
    p.add_argument("--max-positions", type=int, default=20,
                   help="Differences listed per row (default 20).")
    args = p.parse_args(argv)
    if not args.proteins and not args.transcripts:
        p.error("give --proteins, --transcripts, or both")

    out_dir = args.out_dir or args.results
    os.makedirs(out_dir, exist_ok=True)
    annotation = args.index or args.gtf or annotation_from_metadata(args.results)

    run_dir = args.results
    want_utr = bool(args.transcripts)
    seg = segment_file(run_dir, want_utr)
    if seg is None or (want_utr and not seg.endswith("isoform_structure.tsv") and annotation):
        if annotation is None:
            raise SystemExit(f"{run_dir} has no CDS table ({' or '.join(SEGMENT_FILES)}); "
                             "pass --index (or --gtf) so the structure can be regenerated")
        run_dir = regenerate_structure(args.results, annotation, out_dir)
    queries, has_utr = read_run(run_dir, want_utr)
    if not queries:
        raise SystemExit("the run has no mapped queries to check")

    aliases = read_chrom_aliases(args.chrom_alias) if args.chrom_alias else None
    genome = Genome(args.genome, aliases)
    check_contigs(queries, genome)
    print(f"[validate] {len(queries)} mapped queries, {len(genome.index)} contigs",
          file=sys.stderr)

    proteins = protein_map = None
    if args.proteins:
        protein_map = read_id_map(args.id_map) if args.id_map else None
        needed = {(protein_map or {}).get(q.protein_id, q.protein_id) for q in queries}
        seqs, sample = read_fasta(args.proteins, needed)
        proteins = {k: v.rstrip("*") for k, v in seqs.items()}
        check_ids("protein", needed, set(proteins), sample, "--id-map")
        prow = TableSink(os.path.join(out_dir, "validation_proteins.tsv"), PROTEIN_HEADER, 9)
        drow = TableSink(os.path.join(out_dir, "validation_domains.tsv"), DOMAIN_HEADER, 4)
        check_proteins(queries, genome, proteins, protein_map, args.max_positions,
                       prow, drow)
        prow.close()
        drow.close()
        print(f"[validate] proteins: {prow.tally()}", file=sys.stderr)
        if drow.counts:
            print(f"[validate] domains:  {drow.tally()}", file=sys.stderr)
        bad = sum(prow.counts[s] for s in ("frameshift", "indel", "substitution"))
        check_share("proteins", bad, sum(prow.counts.values()),
                    "check that the genome, GTF and proteins are the same "
                    "assembly and release")

    if args.transcripts:
        tx_map = read_id_map(args.transcript_id_map) if args.transcript_id_map else None
        needed = {(tx_map or {}).get(q.transcript_id, q.transcript_id) for q in queries}
        transcripts, sample = read_fasta(args.transcripts, needed)
        transcripts = {k: v.replace("U", "T") for k, v in transcripts.items()}
        check_ids("transcript", needed, set(transcripts), sample, "--transcript-id-map")
        if not has_utr:
            warn("the run has CDS rows only (no UTRs); aligning the CDS to the "
                 "transcripts. Map with --output isoform or all, or pass --index, "
                 "to align whole transcripts.")
        trows = TableSink(os.path.join(out_dir, "validation_transcripts.tsv"),
                          TRANSCRIPT_HEADER, 6)
        arows = TableSink(os.path.join(out_dir, "adjusted_domains.tsv"), ADJUSTED_HEADER, 7)
        bed = TableSink(os.path.join(out_dir, "adjusted_domains.bed"), None)
        diffs = TableSink(os.path.join(out_dir, "transcript_differences.tsv"),
                          DIFFERENCE_HEADER, 6)
        check_transcripts(queries, genome, transcripts, has_utr, tx_map, proteins,
                          protein_map, args.max_positions, trows, arows, bed, diffs)
        for sink in (trows, arows, bed, diffs):
            sink.close()
        print(f"[validate] transcripts: {trows.tally()}", file=sys.stderr)
        if arows.counts:
            print(f"[validate] domain coordinates: {arows.tally()}", file=sys.stderr)
        statuses = trows.counts
        checked = sum(statuses[s] for s in ("identical", "utr_only",
                                            "cds_substitution", "cds_indel"))
        check_share("transcripts", statuses["cds_indel"] + statuses["cds_substitution"]
                    + statuses["unalignable"], checked + statuses["unalignable"],
                    "check that the genome, GTF and transcripts match")
        refseq = sum(1 for t in transcripts if id_kind(t) == "RefSeq transcript")
        if checked >= 1000 and statuses["identical"] == checked and refseq > checked / 2:
            warn("every RefSeq transcript is identical to the genome. Real RefSeq "
                 "mRNAs differ in a few hundred cases; is the FASTA genome-derived "
                 "(*_rna_from_genomic.fna)?")

    print(f"[validate] tables written to {out_dir}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
