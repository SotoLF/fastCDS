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
  --alignments   precomputed transcript-to-genome alignments (BAM or SAM),
                 used instead of validate's own alignment: NCBI publishes
                 the alignments behind each RefSeq annotation release
                 (RefSeq_transcripts_alignments/*_knownrefseq_alns.bam and
                 *_modelrefseq_alns.bam), and any spliced aligner works
                 (minimap2 -ax splice --eqx). Transcripts without a usable
                 record are aligned by validate.

--proteins and --transcripts/--alignments can be combined. Outputs (next to
the run, or in --out-dir):

  validation_summary.tsv      one row per query with a range: map's
                              coordinates checked against the protein
                              (map_*, --proteins), and the original and
                              corrected coordinates (--transcripts)
  validation_summary.bed      --transcripts: BED12 with the corrected blocks
  validation_transcripts.tsv  one row per placed transcript: its protein
                              (--proteins) and its mRNA (--transcripts)
  validation_differences.tsv  --transcripts: every genome/mRNA difference on
                              the genome (+ strand alleles, region, residue)
  validation_summary_placements.tsv, validation_transcripts_placements.tsv
                              the same for every other placement of a run
                              transcript (patch, alt locus, PAR)
  validation_metadata.json    what the run used: the map run, the annotation
                              and where it came from, the structure, inputs,
                              options, recovery and files (map's run_metadata.json is
                              never written)

Every column is always present, NA when the input that gives it was not
passed. The map runs validate makes itself go to validate_work/.

Recovery: with --proteins and --alignments, the queries map refused as
domain_beyond_protein_length (the protein is longer than the annotated CDS)
are also placed, through each transcript's --alignments record (never
validate's own alignment), as coordinate_status recovered; without either
input they are left out, as map left them, and validate says how many.

Placements: RefSeq places some transcripts on several contigs (NM_x on chr22
and NM_x_1 on a fix patch; PAR and alt-locus placements too); `map` reports
the first, on the primary assembly. When the annotation is known
(--index/--gtf, or the run's run_metadata.json), validate also maps every
query onto the other placements and checks them, so a transcript that differs
from chr22 but matches a patch shows that (n_placements_matching_* in
validation_transcripts.tsv, each placement in
validation_transcripts_placements.tsv). --no-placements skips this.

The original run is never modified. Any `map` output works. The mRNA is
always aligned to the whole annotated transcript (UTRs included): when the
run has no isoform_structure.tsv (--output coding / introns / span), the
structure is regenerated for the mapped queries from the run's annotation
(--index / --gtf, or the one its run_metadata.json records, if that file is
still there and the same size); without it validate stops and asks for
--index. --proteins alone needs only a CDS table (or the annotation).

Only the standard library is used, so this runs from the plain `bin/fastCDS`
wrapper as well as from the pip install.
"""

from __future__ import annotations

import argparse
import csv
import dataclasses
import gzip
import io
import json
import mmap
import os
import re
import shutil
import struct
import subprocess
import sys
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass, field

SUMMARY = "domain_mapping_summary.tsv"

# validate's output files.
SUMMARY_FILE = "validation_summary.tsv"
SUMMARY_BED = "validation_summary.bed"
TRANSCRIPTS_FILE = "validation_transcripts.tsv"
DIFFERENCES_FILE = "validation_differences.tsv"
SUMMARY_PLACEMENTS_FILE = "validation_summary_placements.tsv"
TRANSCRIPTS_PLACEMENTS_FILE = "validation_transcripts_placements.tsv"
# What the validate run used (never run_metadata.json: that is map's, and
# --out-dir defaults to the map run).
METADATA_FILE = "validation_metadata.json"
# map runs validate makes itself (structure, placements, recovered queries).
WORK_DIR = "validate_work"
# validate_work/ subdirectory of the queries mapped onto other placements.
PLACEMENTS_WORK = "placements"

SEGMENT_FILES = ("isoform_structure.tsv", "domain_cds_segments.tsv")
EXONIC = {"five_prime_UTR", "CDS", "three_prime_UTR", "frameshift_gap", "exon"}
# Alignment, not structure: map writes every space between exon lines as an
# intron; validate aligns the spaces shorter than this as part of the
# transcript (as `gap` pieces), since the annotation often splits an exon
# around a transcript/genome indel and the mRNA may or may not contain those
# genome bases (POLR2A: a 2-nt deletion). A real intron that short (XBP1,
# 26 nt) is then aligned as a deletion. Leaving them out would make an
# --alignments record that aligns those bases unusable (exon_mismatch).
SHORT_GAP_NT = 30
UNMAPPED_STATUSES = {
    "protein_not_in_index", "no_CDS_for_protein",
    "domain_beyond_protein_length", "no_overlap",
}


def new_query_block(prev_key, prev_order: int | None, key, order: int) -> bool:
    """Whether a feature-table row starts the block of another query. map
    writes each query's rows together, numbered 1..n by feature_order_genomic,
    so a block ends when the (input_id, protein_id) key changes or the order
    stops increasing (a repeated input_id on the same protein). Shared by
    read_run and the plots."""
    return key != prev_key or prev_order is None or order <= prev_order


def map_refused(r: dict) -> bool:
    """A summary row of a query map refused: map_completeness unmapped, or, in
    runs written before map_completeness existed, status = the reason."""
    if "map_completeness" in r:
        return r["map_completeness"] == "unmapped"
    return r["status"] in UNMAPPED_STATUSES

# Share of checked proteins/transcripts that may disagree before we suspect
# the inputs (assembly or release mismatch) rather than the biology.
SUSPICIOUS_SHARE = 0.2

_BASES = "TCAG"
# Standard NCBI Genetic Codes (https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi)
GENETIC_CODES: dict[int, str] = {
    1:  "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",  # Standard
    2:  "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSS**VVVVAAAADDEEGGGG",  # Vertebrate Mitochondrial
    3:  "FFLLSSSSYY**CCWWTTTTPPPPHHQQRRRRIIMMTTTTNNKKSSRRVVVVAAAADDEEGGGG",  # Yeast Mitochondrial
    4:  "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",  # Mold/Protozoan/Coelenterate Mito
    5:  "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSSSVVVVAAAADDEEGGGG",  # Invertebrate Mitochondrial
    6:  "FFLLSSSSYYQQCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",  # Ciliate/Dasycladacean/Hexamita
    9:  "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNNKSSSSVVVVAAAADDEEGGGG",  # Echinoderm/Flatworm Mito
    10: "FFLLSSSSYY**CCCWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",  # Euplotid Nuclear
    11: "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",  # Bacterial/Archaeal/Plant Plastid
    12: "FFLLSSSSYY**CC*WLLLSPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",  # Alternative Yeast Nuclear
    13: "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSGGVVVVAAAADDEEGGGG",  # Ascidian Mitochondrial
    14: "FFLLSSSSYYY*CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNNKSSSSVVVVAAAADDEEGGGG",  # Alternative Flatworm Mito
    16: "FFLLSSSSYY*LCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",  # Chlorophycean Mitochondrial
    21: "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNNKSSSSVVVVAAAADDEEGGGG",  # Trematode Mitochondrial
    22: "FFLLSS*SYY*LCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",  # Scenedesmus obliquus Mito
    23: "FF*LSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",  # Thraustochytrium Mito
    24: "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSSKVVVVAAAADDEEGGGG",  # Rhabdopleuridae Mito
    25: "FFLLSSSSYY**CCGWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",  # Candidate Division SR1
    26: "FFLLSSSSYY**CC*WLLLAPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",  # Pachysolen tannophilus
    27: "FFLLSSSSYYQQCCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",  # Karyorelict Nuclear
    28: "FFLLSSSSYYQQCCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",  # Condylostoma Nuclear
    29: "FFLLSSSSYYYYCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",  # Mesodinium Nuclear
    30: "FFLLSSSSYYEECC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",  # Peritrich Nuclear
    31: "FFLLSSSSYYEECCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",  # Blastocrithidia Nuclear
    33: "FFLLSSSSYYY*CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSSKVVVVAAAADDEEGGGG",  # Cephalodiscidae Mito
}
_STANDARD = GENETIC_CODES[1]
_VERT_MITO = GENETIC_CODES[2]
# Ensembl/UCSC names plus the RefSeq accessions of the human and mouse mtDNA.
MITO_CONTIGS = {"MT", "chrM", "M", "chrMT", "NC_012920.1", "NC_005089.1"}
_EXTRA_MITO_CONTIGS: set[str] = set()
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


def get_codon_table(code_id: int) -> dict[str, str]:
    if code_id not in GENETIC_CODES:
        valid = ", ".join(str(k) for k in sorted(GENETIC_CODES))
        raise ValueError(f"unsupported NCBI genetic code {code_id}; supported: {valid}")
    return _codon_table(GENETIC_CODES[code_id])


STANDARD_TABLE = _codon_table(_STANDARD)
MITO_TABLE = _codon_table(_VERT_MITO)
_ACTIVE_TABLE = STANDARD_TABLE
_ACTIVE_MITO_TABLE = MITO_TABLE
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


_PLACEMENT_SUFFIX = re.compile(r"^([NX][MR]_\d+)_\d+$")


def base_transcript_id(x: str) -> str:
    """RefSeq annotates PAR and alt/fix-scaffold placements as NM_x.2_1, which
    `map` reports as NM_x_1. They have the sequence (and the alignment
    records) of NM_x."""
    m = _PLACEMENT_SUFFIX.match(x)
    return m.group(1) if m else x


def placement_key(tid: str) -> str:
    """One transcript placed on several contigs: its RefSeq placements on
    PAR, alt loci and patches (NM_x.2_1, NM_x.2_2, ...) and GENCODE PAR
    placements (ENST..._PAR_Y) share this key with the primary transcript."""
    x = base_transcript_id(strip_version(tid))
    return x[:-len("_PAR_Y")] if x.endswith("_PAR_Y") else x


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
    # A query map refused with domain_beyond_protein_length, placed by validate
    # (recovery, with --proteins and --alignments): its rows carry the
    # structure, none in the domain.
    recovered: bool = False


def _int(x: str) -> int | None:
    return None if x in ("", "NA") else int(x)


TRUNCATED_HINT = ("the table is truncated or malformed (an interrupted map run or a full "
                  "disk?); run map again")


def _table_error(path: str, line: int | None, what: str) -> SystemExit:
    where = f"{path}, line {line}" if line else path
    return SystemExit(f"{where}: {what}; {TRUNCATED_HINT}")


def check_table_complete(path: str) -> None:
    """A table map wrote is not empty and ends with a newline: a write cut
    short (full disk, killed run) leaves the last line incomplete."""
    if os.path.getsize(path) == 0:
        raise _table_error(path, None, "empty file")
    with open(path, "rb") as fh:
        fh.seek(-1, os.SEEK_END)
        if fh.read(1) != b"\n":
            raise _table_error(path, None, "the last line is incomplete")


def read_summary(results: str):
    """Rows of the run's domain_mapping_summary.tsv as dicts, refusing a
    truncated or malformed table with a clear error."""
    path = os.path.join(results, SUMMARY)
    check_table_complete(path)
    with open(path) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if not reader.fieldnames:
            raise _table_error(path, 1, "no header")
        for r in reader:
            if None in r or None in r.values():
                raise _table_error(path, reader.line_num,
                                   f"not {len(reader.fieldnames)} fields")
            yield r


def segment_file(results: str, prefer_utr: bool = False) -> str | None:
    """isoform_structure.tsv has UTRs; domain_cds_segments.tsv is smaller."""
    order = SEGMENT_FILES if prefer_utr else SEGMENT_FILES[::-1]
    return next((os.path.join(results, f) for f in order
                 if os.path.exists(os.path.join(results, f))), None)


def read_run(results: str, prefer_utr: bool = True) -> tuple[list[Query], bool]:
    """Pair every mapped summary row with its feature rows.

    Both files are written in input order, one block per mapped query, so we
    walk them in parallel. A block ends when the query id changes or the
    genomic feature order stops increasing. Returns (queries, has_utr).
    The exon structure (Query.exons, what the mRNA is aligned to) is read
    from isoform_structure.tsv only (has_utr True); from
    domain_cds_segments.tsv (prefer_utr False, or the only table) the queries
    carry their CDS rows and no exons, enough for the protein checks.
    """
    seg_path = segment_file(results, prefer_utr)
    queries: list[Query] = []
    for r in read_summary(results):
        if map_refused(r):
            continue
        try:
            queries.append(Query(
                input_id=r["input_id"], protein_id=r["protein_id"],
                transcript_id=r["transcript_id"], gene_name=r["gene_name"],
                chrom=r["chrom"], strand=r["strand"],
                aa_start=_int(r["aa_start"]), aa_end=_int(r["aa_end"]),
                cds_start_phase=_int(r.get("cds_start_phase", "NA")),
            ))
        except (KeyError, ValueError) as exc:
            raise _table_error(os.path.join(results, SUMMARY), None,
                               f"bad value or missing column ({exc})") from None

    has_utr = seg_path.endswith("isoform_structure.tsv")
    qi = -1
    prev_key = prev_order = None
    exon_rows: list[tuple[int, int, int, str]] = []
    # Only the first query of each transcript keeps its structure; later ones
    # (other domains of the same protein) keep their domain rows. Other
    # placements (RefSeq NM_x_1) share the protein id, so the key is the
    # transcript.
    seen: set[tuple[str, str]] = set()
    full = True

    def close_block():
        if qi >= 0 and full and has_utr:
            exon_rows.sort()
            queries[qi].exons = [(s, e, k) for _, s, e, k in exon_rows]
        exon_rows.clear()

    check_table_complete(seg_path)
    with open(seg_path) as fh:
        reader = csv.reader(fh, delimiter="\t")
        try:
            header = next(reader)
        except StopIteration:
            raise _table_error(seg_path, 1, "no header") from None
        col = {name: i for i, name in enumerate(header)}
        ncol = len(header)
        try:
            c_type, c_id, c_pid = col["feature_type"], col["input_id"], col["protein_id"]
            c_order, c_otx = col["feature_order_genomic"], col["feature_order_transcript"]
            c_gs, c_ge = col["feature_genomic_start"], col["feature_genomic_end"]
            # Rows are split at the domain borders, so a coding_overlap row lies
            # wholly in the domain. Runs written before v9 also carry that
            # interval as domain_overlap_genomic_start/_end; read it when present.
            c_ds = col.get("domain_overlap_genomic_start", c_gs)
            c_de = col.get("domain_overlap_genomic_end", c_ge)
        except KeyError as exc:
            raise _table_error(seg_path, 1, f"no column {exc}") from None
        try:
            for r in reader:
                if len(r) != ncol:
                    raise _table_error(seg_path, reader.line_num,
                                       f"{len(r)} fields, expected {ncol}")
                key = (r[c_id], r[c_pid])
                order = int(r[c_order])
                if new_query_block(prev_key, prev_order, key, order):
                    close_block()
                    qi += 1
                    tkey = (key[1], queries[qi].transcript_id if qi < len(queries) else "")
                    full = tkey not in seen
                    seen.add(tkey)
                prev_key, prev_order = key, order
                kind = r[c_type]
                if kind == "intron" and int(r[col["feature_length_nt"]]) < SHORT_GAP_NT:
                    kind = "gap"          # aligned with the exons (SHORT_GAP_NT);
                                          # runs before v14 already write `gap`
                if kind not in EXONIC and kind != "gap":
                    continue
                if qi >= len(queries):
                    raise SystemExit(f"{seg_path}: rows out of step with {SUMMARY} "
                                     f"at query {key}")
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
                    dom_g_start=int(r[c_ds]) if in_dom else 0,
                    dom_g_end=int(r[c_de]) if in_dom else 0,
                ))
        except (KeyError, ValueError) as exc:
            raise _table_error(seg_path, reader.line_num, f"bad value ({exc})") from None
        close_block()
    return queries, has_utr


def software_version() -> str:
    """The version, as fastCDS.__version__ (this module also runs on its own):
    the VERSION file of a source checkout, else the installed package."""
    top = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")
    if os.path.isfile(os.path.join(top, "VERSION")) and \
            os.path.isfile(os.path.join(top, "CMakeLists.txt")):
        with open(os.path.join(top, "VERSION")) as fh:
            return fh.read().strip()
    try:
        from importlib.metadata import version
        return version("fastCDS")
    except Exception:
        return "unknown"


def _file_info(path: str | None) -> dict | None:
    if not path:
        return None
    try:
        size = os.path.getsize(path)
    except OSError:
        size = None
    return {"path": os.path.abspath(path), "size_bytes": size}


MAP_RUN_KEYS = ("version", "output_kind", "bed12", "annotation_source", "annotation_kind",
                "annotation_size_bytes", "index_format_version")


def write_validation_metadata(path: str, *, results: str, run_meta: dict | None,
                              ann: "Annotation | None", notes: list[str],
                              structure_source: str, args, placements_checked: bool,
                              n_queries: int, n_recovered: int, recovery: dict,
                              out_dir: str,
                              cli: list[str]) -> None:
    """validation_metadata.json: what this validate run read and wrote."""
    import time
    files = [f for f in (SUMMARY_FILE, SUMMARY_BED, TRANSCRIPTS_FILE, DIFFERENCES_FILE,
                         SUMMARY_PLACEMENTS_FILE, TRANSCRIPTS_PLACEMENTS_FILE)
             if os.path.exists(os.path.join(out_dir, f))]
    meta = {
        "tool": "fastCDS",
        "version": software_version(),
        "command": "validate",
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "results": os.path.abspath(results),
        "map_run": ({k: run_meta.get(k) for k in MAP_RUN_KEYS}
                    if run_meta is not None else None),
        "annotation": (None if ann is None else {
            "source": ann.path, "kind": ann.kind, "size_bytes": ann.size_bytes,
            "origin": ann.origin}),
        "annotation_notes": notes,
        "structure_source": structure_source,
        "inputs": {
            "genome": _file_info(args.genome),
            "proteins": _file_info(args.proteins),
            "transcripts": _file_info(args.transcripts),
            "alignments": [_file_info(a) for a in args.alignments or []] or None,
            "id_map": _file_info(args.id_map),
            "transcript_id_map": _file_info(args.transcript_id_map),
            "chrom_alias": _file_info(args.chrom_alias),
        },
        "options": {
            "no_placements": bool(args.no_placements),
            "max_positions": args.max_positions,
            "align_scoring": [float(x) for x in args.align_scoring.split(",")],
            "short_gap_nt": SHORT_GAP_NT,
        },
        "placements_checked": placements_checked,
        "recovery": recovery,
        "query_counts": {"mapped": n_queries, "recovered": n_recovered},
        "files": files,
        "cli": cli,
    }
    try:
        with open(path, "w") as fh:
            json.dump(meta, fh, indent=2)
            fh.write("\n")
    except OSError as exc:
        raise SystemExit(f"could not write {path} completely ({exc})") from None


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


def regenerate_structure(results: str, annotation: str, out_dir: str,
                         threads: int = 1) -> str:
    """Re-map the queries of `results` with --output isoform into
    out_dir/validate_work/structure and return that directory."""
    binary = find_binary()
    if binary is None:
        raise SystemExit("cannot find the fastCDS binary to regenerate the "
                         "structure (set FASTCDS_BIN)")
    work = os.path.join(out_dir, WORK_DIR, "structure")
    os.makedirs(work, exist_ok=True)
    bed = os.path.join(work, "queries.bed")
    with open(bed, "w") as out:
        for r in read_summary(results):
            if map_refused(r):
                continue
            qid = r["protein_id"] if r["protein_id"] != "NA" else r["transcript_id"]
            fields = [qid]
            if r["aa_start"] != "NA":
                fields += [r["aa_start"], r["aa_end"]]
                name = r["domain_id"] if "domain_id" in r else r["input_id"]
                if name != "NA":
                    fields.append(name)
            out.write("\t".join(fields) + "\n")
    cmd = [binary, "map", *map_annotation_args(annotation), "--bed", bed,
           "--out-dir", work, "--output", "isoform"]
    if threads > 1:
        cmd += ["--threads", str(threads)]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0:
        raise SystemExit(f"regenerating the structure failed:\n{proc.stderr}")
    print(f"[validate] regenerated transcript structure in {work}", file=sys.stderr)
    return work


GZIP_MAGIC = b"\x1f\x8b"


def annotation_kind(path: str) -> str:
    """index or gtf, from the file's first bytes (the fastCDS index magic),
    not from its name."""
    with open(path, "rb") as fh:
        head = fh.read(4)
    return "index" if len(head) == 4 and struct.unpack("<I", head)[0] == INDEX_MAGIC else "gtf"


def map_annotation_args(annotation: str) -> list[str]:
    """`--index PATH` or `--gtf PATH` for a map run; map reads neither a
    compressed GTF nor anything else."""
    if annotation_kind(annotation) == "index":
        return ["--index", annotation]
    with open(annotation, "rb") as fh:
        if fh.read(2) == GZIP_MAGIC:
            raise SystemExit(f"{annotation} is compressed; fastCDS map reads a plain GTF "
                             "or an index: decompress it or pass the run's index")
    return ["--gtf", annotation]


@dataclass
class Annotation:
    """The annotation validate uses (structure, placements, recovered queries)."""
    path: str                 # absolute
    kind: str                 # index | gtf
    size_bytes: int
    origin: str               # explicit (--index / --gtf) | run_metadata


def read_run_metadata(results: str) -> tuple[dict | None, str | None]:
    """(the run's run_metadata.json, None), or (None, why there is none)."""
    path = os.path.join(results, "run_metadata.json")
    if not os.path.exists(path):
        return None, "the run has no run_metadata.json"
    try:
        with open(path) as fh:
            meta = json.load(fh)
    except (OSError, ValueError) as exc:
        return None, f"{path} cannot be read ({exc})"
    if not isinstance(meta, dict):
        return None, f"{path} is not a JSON object"
    return meta, None


def resolve_annotation(explicit: str | None, results: str
                       ) -> tuple[Annotation | None, dict | None, list[str]]:
    """The annotation of the run: --index / --gtf when given, otherwise the one
    run_metadata.json records, used only when it can be checked:
    - an absolute path that exists, with the recorded size when there is one
      (runs before 2.5.0 recorded none, and only with --output all);
    - not a relative path (runs before 2.5.0 wrote the path as typed, relative
      to a directory validate does not know), unless its size was recorded and
      matches; a moved or replaced file is not used.
    The size flags a moved or replaced file; equal sizes do not prove the same
    file. Returns (annotation or None, run metadata or None, notes: why the
    recorded annotation was not used, or how it differs from --index)."""
    meta, why = read_run_metadata(results)
    notes = [] if meta is not None or why.endswith("no run_metadata.json") else [why]
    rec = meta.get("annotation_source") if meta else None
    rec_size = meta.get("annotation_size_bytes") if meta else None
    rec_kind = meta.get("annotation_kind") if meta else None
    if explicit:
        if not os.path.isfile(explicit):
            raise SystemExit(f"{explicit}: no such file")
        path = os.path.abspath(explicit)
        ann = Annotation(path, annotation_kind(path), os.path.getsize(path), "explicit")
        if rec and isinstance(rec_size, int) and rec_size != ann.size_bytes:
            notes.append(f"{explicit} ({ann.size_bytes} bytes) is not the annotation the "
                         f"run recorded ({rec}, {rec_size} bytes)")
        return ann, meta, notes
    if meta is None:
        return None, None, notes or [why]
    if not rec:
        return None, meta, [f"{os.path.join(results, 'run_metadata.json')} records no annotation"]
    sized = isinstance(rec_size, int)
    if not os.path.isabs(rec) and not sized:
        return None, meta, [f"run_metadata.json records a relative path ({rec}) and no size: "
                            "it cannot be checked"]
    if not os.path.isfile(rec):
        return None, meta, [f"the run's annotation {rec} (run_metadata.json) does not exist "
                            "(moved or deleted)"]
    size = os.path.getsize(rec)
    if sized and size != rec_size:
        return None, meta, [f"the run's annotation {rec} is {size} bytes, not the "
                            f"{rec_size} recorded in run_metadata.json (replaced)"]
    kind = annotation_kind(rec)
    if rec_kind in ("index", "gtf") and rec_kind != kind:
        return None, meta, [f"the run's annotation {rec} is now a {kind}, not the {rec_kind} "
                            "recorded in run_metadata.json (replaced)"]
    return Annotation(os.path.abspath(rec), kind, size, "run_metadata"), meta, []


RECOVERABLE_REASON = "domain_beyond_protein_length"


def recovery_state(proteins, alignments, results: str,
                   allow_internal: bool = False, transcripts=None) -> dict:
    """Whether the queries map refused with domain_beyond_protein_length are
    recovered (recover_beyond_length): always with --proteins and
    --alignments, or with --proteins, --transcripts and
    --allow-internal-recovery. Otherwise it is off and says so when the run
    has such queries. The dict goes to validation_metadata.json (`recovery`),
    with the query counts."""
    if proteins and (alignments or (allow_internal and transcripts)):
        # the counts are filled in by recover_beyond_length
        return {"active": True, "inactive_because": None, "refused_beyond_length": 0,
                "recovered": 0, "not_recovered_no_structure": 0}
    need = " and ".join(o for o, v in (("--proteins", proteins), ("--alignments", alignments))
                        if not v)
    n = sum(1 for r in read_summary(results)
            if map_refused(r) and r.get("map_incomplete_reason", r.get("status"))
            == RECOVERABLE_REASON)
    if n:
        hint = " (pass --alignments or --allow-internal-recovery)" if (proteins and transcripts and not alignments) else ""
        print(f"[validate] recovery: off (no {need}); {n} queries map refused "
              f"({RECOVERABLE_REASON}) are not placed{hint}", file=sys.stderr)
    return {"active": False, "inactive_because": f"no {need}",
            "refused_beyond_length": n, "recovered": 0, "not_recovered_no_structure": 0}


def recover_beyond_length(results: str, queries: list[Query], annotation: str | None,
                          out_dir: str, work_name: str = "recover_structure",
                          label: str = "", query_ids: dict[str, str] | None = None,
                          counts: dict | None = None, threads: int = 1) -> list[Query]:
    """Queries of `results` map refused with domain_beyond_protein_length, as
    Query objects carrying their transcript's structure (no row in the domain),
    for check_transcripts to place through the --alignments record (recovery:
    automatic with --proteins and --alignments, see recovery_state). map's
    files are only read. The structure is the first query of the transcript in
    the run (read_run keeps the whole structure there); a transcript with no
    accepted query is mapped from the annotation without residues
    (out_dir/validate_work/<work_name>), whatever --output the run used: by protein id, or
    by `query_ids`[transcript] when given (other placements: the placement's
    own id, since its protein id names the queried placement). `counts`, when given, gets
    the number of refused queries (refused_beyond_length), of those recovered
    and of those left out for want of a structure (not_recovered_no_structure:
    a transcript with no accepted query and no annotation, or one the
    annotation does not have), for validation_metadata.json."""
    refused = []
    for r in read_summary(results):
        reason = r.get("map_incomplete_reason", r.get("status"))
        if map_refused(r) and reason == RECOVERABLE_REASON \
                and r["aa_start"] not in ("", "NA") and r["transcript_id"] not in ("", "NA"):
            refused.append(r)
    if counts is not None:
        counts.update(refused_beyond_length=len(refused), recovered=0,
                      not_recovered_no_structure=0)
    if not refused:
        return []
    tmpl: dict[str, Query] = {}
    for q in queries:
        tmpl.setdefault(q.transcript_id, q)
    missing = sorted({r["transcript_id"] for r in refused} - set(tmpl))
    if missing:
        binary = find_binary()
        if annotation is None or binary is None:
            # Recovery is automatic: without the annotation (or the binary)
            # these queries are not recovered, as before recovery existed;
            # validate goes on with the rest.
            why = "the run's annotation is not known (pass --index or --gtf)" \
                if annotation is None else "the fastCDS binary is not reachable (FASTCDS_BIN)"
            n_q = sum(1 for r in refused if r["transcript_id"] in set(missing))
            warn(f"recovery{label}: {n_q} queries map refused ({RECOVERABLE_REASON}), on "
                 f"{len(missing)} transcripts with no accepted query in the run, are not "
                 f"recovered: {why}")
            missing = []
    if missing:
        work = os.path.join(out_dir, WORK_DIR, work_name)
        os.makedirs(work, exist_ok=True)
        ids = {}
        for r in refused:
            if r["transcript_id"] in missing:
                if query_ids is not None:
                    ids[query_ids.get(r["transcript_id"], r["transcript_id"])] = None
                else:
                    ids[r["protein_id"] if r["protein_id"] != "NA" else r["transcript_id"]] = None
        with open(os.path.join(work, "queries.bed"), "w") as out:
            out.write("\n".join(ids) + "\n")
        cmd = [binary, "map", *map_annotation_args(annotation), "--bed",
               os.path.join(work, "queries.bed"), "--out-dir", work,
               "--output", "isoform"]
        if threads > 1:
            cmd += ["--threads", str(threads)]
        proc = subprocess.run(cmd, capture_output=True, text=True)
        if proc.returncode != 0:
            raise SystemExit(f"recovery{label}: reading the structure failed:\n{proc.stderr}")
        for q in read_run(work, True)[0]:
            tmpl.setdefault(q.transcript_id, q)
    out: list[Query] = []
    no_structure = 0
    for r in refused:
        t = tmpl.get(r["transcript_id"])
        if t is None:
            no_structure += 1
            continue
        out.append(dataclasses.replace(
            t, input_id=r["input_id"], aa_start=int(r["aa_start"]), aa_end=int(r["aa_end"]),
            rows=[dataclasses.replace(x, in_domain=False, dom_g_start=0, dom_g_end=0)
                  for x in t.rows],
            exons=list(t.exons), recovered=True))
    msg = (f"[validate] recovery{label}: {len(refused)} queries map refused "
           f"({RECOVERABLE_REASON}); {len(out)} with their transcript's structure")
    if missing:
        msg += f" ({len(missing)} transcripts read from the annotation)"
    if no_structure:
        msg += f"; {no_structure} without structure (skipped)"
    print(msg, file=sys.stderr)
    if counts is not None:
        counts.update(recovered=len(out), not_recovered_no_structure=no_structure)
    return out


# --------------------------------------------------------------------------- #
# Other placements of a transcript (other contigs)
# --------------------------------------------------------------------------- #

INDEX_MAGIC = 0x50324538     # "P2E8" (include/common.hpp)
# Fixed part of an index interval after its contig name: start and end
# (uint32), strand (char), phase (uint8), feature type (int enum), exon number
# (uint32). See GTFParser::save_index.
_INTERVAL_FIXED = 18
_GTF_TID = re.compile(r'transcript_id "([^"]+)"')


def annotation_transcripts(path: str) -> dict[str, tuple[str, str]]:
    """{transcript id as `map` reports it: (contig, id as in the annotation)}
    for every transcript of a fastCDS index or GTF."""
    out: dict[str, tuple[str, str]] = {}
    if annotation_kind(path) == "gtf":
        with open(path, "rb") as fh:
            opener = gzip.open if fh.read(2) == GZIP_MAGIC else open
        with opener(path, "rt") as fh:
            for line in fh:
                f = line.split("\t", 8)
                if len(f) < 9 or f[2] not in ("exon", "CDS"):
                    continue
                m = _GTF_TID.search(f[8])
                if m:
                    out.setdefault(strip_version(m.group(1)), (f[0], m.group(1)))
        return out
    u16 = struct.Struct("<H").unpack_from
    u32 = struct.Struct("<I").unpack_from
    with open(path, "rb") as fh, mmap.mmap(fh.fileno(), 0, access=mmap.ACCESS_READ) as buf:
        if u32(buf, 0)[0] != INDEX_MAGIC:
            raise ValueError("not a fastCDS index")

        def text(off: int) -> tuple[str, int]:
            n = u16(buf, off)[0]
            return buf[off + 2:off + 2 + n].decode(), off + 2 + n

        def first_contig(off: int) -> tuple[str, int]:
            n = u32(buf, off)[0]
            off += 4
            contig = ""
            for j in range(n):
                k = u16(buf, off)[0]
                if j == 0:
                    contig = buf[off + 2:off + 2 + k].decode()
                off += 2 + k + _INTERVAL_FIXED
            return contig, off

        version = u32(buf, 4)[0]
        if version == 6:
            # v6 compact layout: chrom table + deduplicated transcripts table
            # (no interval scan needed to list transcript -> contig!).
            off = 10
            n_chroms = u32(buf, off)[0]
            off += 4
            chroms = []
            for _ in range(n_chroms):
                c, off = text(off)
                chroms.append(c)
            n_tx = u32(buf, off)[0]
            off += 4
            for _ in range(n_tx):
                tid, off = text(off)
                for _ in range(3):                # protein_id, gene_id, gene_name
                    off += 2 + u16(buf, off)[0]
                cid = u32(buf, off)[0]
                off += 4 + 1 + 1 + 1 + 4 + 4 + 4  # chrom_id, strand, f1, f2, cds_nt, ex_cnt, cds_cnt
                if tid and cid < len(chroms):
                    out[strip_version(tid)] = (chroms[cid], tid)
            return out

        # v3-v5 layout: magic, version, has-tags flag; since index v5 also the
        # CDS incompleteness vocabulary byte
        off = 10 if version >= 5 else 9
        n = u32(buf, off)[0]
        off += 4
        for _ in range(n):                    # section 1: proteins
            for _ in range(4):                # protein, transcript, gene name, gene id
                off += 2 + u16(buf, off)[0]
            off += 4                          # CDS length
            _, off = first_contig(off)
        n = u32(buf, off)[0]
        off += 4
        for _ in range(n):                    # section 2: transcripts
            tid, off = text(off)
            for _ in range(3):                # protein, gene name, gene id
                off += 2 + u16(buf, off)[0]
            off += 2                          # per-transcript flags (MANE, CDS ends; canonical)
            contig, off = first_contig(off)
            if tid and contig:
                out[strip_version(tid)] = (contig, tid)
        if off != len(buf):
            raise ValueError("unexpected index layout")
    return out


def find_placements(queries: list[Query], placed: dict[str, tuple[str, str]]
                    ) -> dict[str, list[tuple[str, str, str]]]:
    """{run transcript: [(placement, contig, id as in the annotation), ...]}
    for the run's transcripts that the annotation also places elsewhere,
    besides the queried placement."""
    run = list(dict.fromkeys(q.transcript_id for q in queries))
    wanted = {placement_key(t) for t in run}
    groups: dict[str, list[tuple[str, str, str]]] = {}
    for tid, (contig, raw) in placed.items():
        key = placement_key(tid)
        if key in wanted:
            groups.setdefault(key, []).append((tid, contig, raw))
    out = {}
    for t in run:
        others = sorted(c for c in groups.get(placement_key(t), ()) if c[0] != t)
        if others:
            out[t] = others
    return out


def map_placements(queries: list[Query], placements: dict[str, list[tuple[str, str, str]]],
                   annotation: str, out_dir: str, threads: int = 1) -> list[Query] | None:
    """Map every query of a transcript with other placements onto each of
    them (same residues, same input_id) in out_dir/validate_work/placements,
    and read it back."""
    binary = find_binary()
    if binary is None:
        warn("cannot find the fastCDS binary (set FASTCDS_BIN); placements not checked")
        return None
    work = os.path.join(out_dir, WORK_DIR, PLACEMENTS_WORK)
    os.makedirs(work, exist_ok=True)
    bed = os.path.join(work, "queries.bed")
    lines = []
    for q in queries:
        for _, _, raw in placements.get(q.transcript_id, ()):
            lines.append(raw if q.aa_start is None else
                         f"{raw}\t{q.aa_start}\t{q.aa_end}\t{q.input_id}")
    with open(bed, "w") as out:
        out.write("\n".join(dict.fromkeys(lines)) + "\n")
    cmd = [binary, "map", *map_annotation_args(annotation), "--bed", bed,
           "--out-dir", work, "--output", "isoform"]
    if threads > 1:
        cmd += ["--threads", str(threads)]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0 or not os.path.exists(os.path.join(work, SUMMARY)):
        warn("mapping the other placements failed; placements not checked\n"
             + proc.stderr.strip()[-500:])
        return None
    return read_run(work, True)[0]


# --------------------------------------------------------------------------- #
# Protein comparison
# --------------------------------------------------------------------------- #

@dataclass
class Comparison:
    # ok | substitution | indel. `indel` is protein-level: the two
    # sequences differ in length, whatever the cause; not the genome/mRNA
    # indels of validation_transcripts / validation_differences.
    status: str
    diffs: list[tuple[int, str, str]]
    notes: set[str]
    window: tuple[int, int] | None   # residues of the reference affected


def _differences(obs: str, ref: str, first: int, nt: str | None = None
                 ) -> tuple[list[tuple[int, str, str]], set[str]]:
    """Residue differences, minus the ones translation alone can't settle:
    X on either side, Sec/Pyl read through their specific stop codon (TGA for
    Sec, TAG for Pyl when `nt` is provided), and a non-ATG start codon that
    the protein records as M."""
    diffs, notes = [], set()
    for i, (o, r) in enumerate(zip(obs, ref)):
        if o == r:
            continue
        pos = first + i
        codon = nt[3 * i:3 * i + 3] if nt is not None and 3 * i + 3 <= len(nt) else None
        if o == "X" or r == "X":
            notes.add("ambiguous_residue")
        elif r == "U" and o == "*" and (codon is None or codon == "TGA"):
            notes.add("selenocysteine")
        elif r == "O" and o == "*" and (codon is None or codon == "TAG"):
            notes.add("pyrrolysine")
        elif pos == 1 and r == "M":
            notes.add("non_ATG_start")
        else:
            diffs.append((pos, r, o))
    return diffs, notes


def compare(obs: str, ref: str, first: int = 1, nt: str | None = None) -> Comparison:
    """Compare a translation with the reference residues it should encode.

    `first` is the residue number of obs[0] / ref[0] in the full protein.
    """
    diffs, notes = _differences(obs, ref, first, nt=nt)
    if len(obs) == len(ref):
        if not diffs:
            return Comparison("ok", [], notes, None)
        # Same length: every difference is a substitution, however many and
        # wherever they are; the residues alone do not say why they differ
        # (validate's transcript tables give the nucleotide evidence). A stop
        # codon among them is a note (a nonsense allele, like ACTN3 R577X).
        if any(o == "*" for _, _, o in diffs):
            notes.add("premature_stop")
        return Comparison("substitution", diffs, notes, (diffs[0][0], diffs[-1][0]))

    # Different lengths (`indel`, whatever the cause: a genome/mRNA indel in
    # or out of frame, or a protein that differs from its mRNA): trim the
    # shared prefix and suffix; what's left is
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


def _ranges(positions) -> str:
    """1,2,3,7 -> '1-3,7'; never truncated. NA when empty."""
    out: list[list[int]] = []
    for p in sorted(set(positions)):
        if out and p == out[-1][1] + 1:
            out[-1][1] = p
        else:
            out.append([p, p])
    return ",".join(f"{a}-{b}" if a != b else str(a) for a, b in out) or "NA"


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
    mito = (q.chrom in MITO_CONTIGS or contig in MITO_CONTIGS
            or q.chrom in _EXTRA_MITO_CONTIGS or contig in _EXTRA_MITO_CONTIGS)
    return _ACTIVE_MITO_TABLE if mito else _ACTIVE_TABLE


def _check_protein(q: Query, ref: str, genome: Genome, contig: str
                   ) -> tuple[Comparison, int]:
    table = _table(q, contig)
    nt = _cds_bases(genome, contig, q.strand, _protein_pieces(q.rows))
    lead = _lead(q.cds_start_phase)
    seq = "N" * lead + nt
    obs = _translate_cds(nt, lead, len(ref), table)
    cmp = compare(obs, ref, nt=seq)
    # Recognize 1-2 nt poly(A)-completed stop codons (T+AA or TA+A -> TAA;
    # common in mammalian mtDNA and nuclear cases like NM_001424184.1).
    tail = seq[len(seq) - len(seq) % 3:]
    if cmp.status == "ok" and tail in ("T", "TA") and table.get(tail + "A" * (3 - len(tail))) == "*":
        cmp.notes.add("polyA_stop_codon")
    if cmp.status != "ok":
        # Runs from fastCDS < 2.4 ignored the first-CDS frame. If another
        # codon grid fits, say which.
        for alt in (0, 1, 2):
            if alt != lead and compare(_translate_cds(nt, alt, len(ref), table),
                                       ref, nt="N" * alt + nt).status == "ok":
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
    return compare(obs, expected, q.aa_start, nt=nt)


def _notes(notes: set[str]) -> str:
    return ",".join(sorted(notes)) or "NA"


class ProteinCheck:
    """The --proteins checks, one query at a time (check_queries).

    step(q) gives (protein row, domain row) as dicts, either None: the protein
    row with the first query of each (protein_id, transcript_id), one per
    placement (the placements of a transcript on other contigs share the
    protein id);
    the domain row with each query that has a range and is not recovered
    (recovered, see recover_beyond_length: map placed no domain there). A recovered query
    gives its transcript's protein row when it is the transcript's first
    query. Results are cached per (protein_id, transcript_id)."""

    def __init__(self, genome: Genome, proteins: dict[str, str],
                 id_map: dict[str, str] | None = None, max_positions: int = 20,
                 placement_counts: dict[str, tuple[int, int, int]] | None = None,
                 statuses: dict[str, str] | None = None):
        self.genome, self.proteins, self.id_map = genome, proteins, id_map
        self.max_positions, self.placement_counts, self.statuses = max_positions, placement_counts, statuses
        self.seen: dict[tuple[str, str], tuple[str, Comparison | None]] = {}

    def step(self, q: Query) -> tuple[dict | None, dict | None]:
        genome, proteins, id_map = self.genome, self.proteins, self.id_map
        max_positions, placement_counts, statuses, seen = (self.max_positions, self.placement_counts,
                                                      self.statuses, self.seen)
        ref_id = (id_map or {}).get(q.protein_id, q.protein_id)
        ref = proteins.get(ref_id)
        contig = genome.resolve(q.chrom)
        key = (q.protein_id, q.transcript_id)
        prow = drow = None

        if key not in seen:
            row = {"protein_id": q.protein_id, "transcript_id": q.transcript_id,
                   "gene_name": q.gene_name, "chrom": q.chrom, "strand": q.strand,
                   "fasta_protein_id": ref_id,
                   "protein_length_aa": len(ref) if ref else "NA"}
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
                seen[key] = (status, None)
                row.update(translated_length_aa="NA", genome_vs_protein=status,
                           n_residue_diffs="NA", diff_window_start="NA",
                           diff_window_end="NA", diff_positions="NA", notes="NA")
            else:
                seen[key] = (cmp.status, cmp)
                row.update(translated_length_aa=obs_len, genome_vs_protein=cmp.status,
                           n_residue_diffs="NA" if cmp.status == "indel" else len(cmp.diffs),
                           diff_window_start=cmp.window[0] if cmp.window else "NA",
                           diff_window_end=cmp.window[1] if cmp.window else "NA",
                           diff_positions=_fmt_diffs(cmp.diffs, max_positions),
                           notes=_notes(cmp.notes))
            row.update(zip(("n_placements", "n_placements_matching_protein", "n_placements_unchecked"),
                           _counts(placement_counts, q.transcript_id)))
            if statuses is not None:
                statuses[q.transcript_id] = seen[key][0]
            prow = row

        if q.aa_start is None or q.recovered:
            return prow, None
        pstatus, pcmp = seen[key]
        # The protein's own result is in the transcript row, by
        # (protein_id, transcript_id): one protein can sit on several transcripts.
        row = {"input_id": q.input_id, "protein_id": q.protein_id,
               "transcript_id": q.transcript_id, "aa_start": q.aa_start, "aa_end": q.aa_end,
               "n_residue_diffs": "NA", "diff_positions": "NA", "notes": "NA"}
        if pcmp is None:
            row["map_vs_protein"] = pstatus
        elif q.aa_end > len(ref):
            row["map_vs_protein"] = "beyond_reference"
        else:
            cmp = _check_domain(q, ref, genome, contig)
            row.update(map_vs_protein=cmp.status,
                       n_residue_diffs="NA" if cmp.status == "indel" else len(cmp.diffs),
                       diff_positions=_fmt_diffs(cmp.diffs, max_positions),
                       notes=_notes(cmp.notes))
        drow = row
        return prow, drow


def check_proteins(queries: list[Query], genome: Genome, proteins: dict[str, str],
                   id_map: dict[str, str] | None = None, max_positions: int = 20,
                   protein_rows=None, domain_rows=None,
                   placement_counts: dict[str, tuple[int, int, int]] | None = None,
                   statuses: dict[str, str] | None = None):
    """ProteinCheck over `queries`: protein rows (PROTEIN_HEADER) and domain
    rows (DOMAIN_HEADER), appended to the given sinks (lists by default)."""
    protein_rows = [] if protein_rows is None else protein_rows
    domain_rows = [] if domain_rows is None else domain_rows
    chk = ProteinCheck(genome, proteins, id_map, max_positions, placement_counts, statuses)
    for q in queries:
        prow, drow = chk.step(q)
        if prow is not None:
            protein_rows.append(_row(PROTEIN_HEADER, prow))
        if drow is not None:
            domain_rows.append(_row(DOMAIN_HEADER, drow))
    return protein_rows, domain_rows


# --------------------------------------------------------------------------- #
# Transcript alignment
# --------------------------------------------------------------------------- #

ANCHOR = 20        # bases that must agree to resume the alignment
MAX_SHIFT = 5000   # largest indel we look for
# Scores for aligning the stretch between two anchors (affine gaps): match,
# mismatch, gap open, gap extend. A mismatch costs more than two matches, as
# in megablast, so a block of unrelated bases is explained by an insertion
# and/or deletion around the bases that do agree instead of being paired off
# one to one. These values reproduce NCBI's alignments of the RefSeq
# transcripts best.
SCORING = (1, -3, -10, -1)
MAX_DP_CELLS = 1_000_000   # larger stretches: pair what can be paired, the rest is an indel


@dataclass
class Event:
    kind: str          # sub | ins (transcript-only bases) | del (genome-only bases)
    g: int             # position in the genome-side sequence
    t: int             # position in the transcript
    n: int             # bases involved
    ambiguous: bool = False   # indel inside a repeat: position not unique
    lo: int = -1       # leftmost / rightmost equivalent g of an indel (_annotate_shifts)
    hi: int = -1


def _resync(G: str, T: str, gi: int, tj: int) -> tuple[int, int] | None:
    """Smallest (a, b) such that G[gi+a:] and T[tj+b:] agree on ANCHOR bases,
    by total shift a + b; equal shifts (substitutions) win ties, followed by
    frame-preserving (3n) indels."""
    best = None
    best_sum = 0
    lenG, lenT = len(G), len(T)
    tfind = T.find
    a = 0
    while a <= MAX_SHIFT and gi + a + ANCHOR <= lenG:
        if best is not None and a > best_sum:
            break
        reach = MAX_SHIFT if best is None else best_sum - a
        end = tj + reach + ANCHOR
        if end > lenT:
            end = lenT
        pos = tfind(G[gi + a:gi + a + ANCHOR], tj, end)
        if pos >= 0:
            b = pos - tj
            s = a + b
            if best is None or s < best_sum:
                best, best_sum = (a, b), s
            elif s == best_sum:
                # Prefer pure substitution (a == b), then in-frame indel (3n).
                if a == b:
                    best = (a, b)
                elif best[0] != best[1] and (a - b) % 3 == 0 and (best[0] - best[1]) % 3 != 0:
                    best = (a, b)
        a += 1
    return best


def _window_ops(gs: str, ts: str, scoring=SCORING, t_end_free: bool = False) -> str:
    """Global alignment of a genome stretch and a transcript stretch with
    affine gap costs (Gotoh). One letter per column: M (aligned, the bases
    may differ), D (genome only), I (transcript only). Among equally good
    alignments, gaps go as far 3' as possible (the traceback, which runs
    from the 3' end, takes a gap whenever it ties): a mismatch next to an
    indel then comes before it, as in NCBI's alignments and HGVS.

    t_end_free: the transcript's end is free, so the alignment covers all of
    gs and the start of ts, up to the end column that scores best (the
    first one on ties); the rest of ts is left out of the ops."""
    match, mismatch, gopen, gext = scoring
    gopen_ext = gopen + gext
    n, m = len(gs), len(ts)
    W = m + 1
    NEG = float("-inf")
    tb_m = bytearray((n + 1) * W)
    tb_d = bytearray((n + 1) * W)
    tb_i = bytearray((n + 1) * W)
    M = [NEG] * W
    D = [NEG] * W
    I = [NEG] * W
    M[0] = 0
    for j in range(1, W):
        I[j] = gopen + gext * j
        tb_i[j] = 2 if j > 1 else 0
    ts_enum = tuple(enumerate(ts, 1))
    for i, gb in enumerate(gs, 1):
        row = i * W
        pM, pD, pI = M, D, I
        M = [NEG] * W
        D = [NEG] * W
        I = [NEG] * W
        D[0] = gopen + gext * i
        tb_d[row] = 1 if i > 1 else 0
        m_prev = M[0]
        d_prev = D[0]
        i_prev = I[0]
        for j, tb in ts_enum:
            jm1 = j - 1
            idx = row + j
            a, b, c = pM[jm1], pD[jm1], pI[jm1]
            if b >= a and b >= c:
                best, src = b, 1
            elif c >= a:
                best, src = c, 2
            else:
                best, src = a, 0
            m_cur = best + (match if gb == tb else mismatch)
            M[j] = m_cur
            tb_m[idx] = src

            a, b, c = pD[j] + gext, pM[j] + gopen_ext, pI[j] + gopen_ext
            if a >= b and a >= c:
                d_cur, src_d = a, 1
            elif c >= b:
                d_cur, src_d = c, 2
            else:
                d_cur, src_d = b, 0
            D[j] = d_cur
            tb_d[idx] = src_d

            a, b, c = i_prev + gext, m_prev + gopen_ext, d_prev + gopen_ext
            if a >= b and a >= c:
                i_cur, src_i = a, 2
            elif c >= b:
                i_cur, src_i = c, 1
            else:
                i_cur, src_i = b, 0
            I[j] = i_cur
            tb_i[idx] = src_i
            m_prev, d_prev, i_prev = m_cur, d_cur, i_cur
    if t_end_free:
        m = max(range(W), key=lambda j: max(M[j], D[j], I[j]))   # first best column
    end = (M[m], D[m], I[m])
    state = 1 if end[1] >= end[0] and end[1] >= end[2] else (2 if end[2] >= end[0] else 0)
    ops = []
    i, j = n, m
    while i or j:
        k = i * W + j
        if state == 0:
            ops.append("M")
            state = tb_m[k]
            i -= 1
            j -= 1
        elif state == 1:
            ops.append("D")
            state = tb_d[k]
            i -= 1
        else:
            ops.append("I")
            state = tb_i[k]
            j -= 1
    return "".join(reversed(ops))


def _ops_score(ops: str, gs: str, ts: str, scoring=SCORING) -> int:
    """Score of the alignment ops of gs against the start of ts."""
    match, mismatch, gopen, gext = scoring
    score, i, j, prev = 0, 0, 0, ""
    for op in ops:
        if op == "M":
            score += match if gs[i] == ts[j] else mismatch
            i += 1
            j += 1
        else:
            score += gext + (gopen if op != prev else 0)
            i += op == "D"
            j += op == "I"
        prev = op
    return score


def _extend_tail(G: str, T: str, gi: int, tj: int, scoring,
                 blocks: list[tuple[int, int, int]], events: list[Event]) -> None:
    """The alignment stopped at G[gi] / T[tj] with no ANCHOR bases left in
    common (a difference near the 3' end of G). The rest of G is aligned with
    the start of the rest of T (_window_ops, the end of T free) and kept only
    if that scores above 0, the score of leaving both unaligned: substitutions
    and indels then explain the bases they can, and bases nothing supports
    stay unaligned (unplaced, cds_unaligned_nt). Genome-only bases at the end
    of G are not evidence of a deletion: they stay unaligned too.

    Only the start of the rest of T can take part in an alignment that scores
    above 0: each aligned column scores at most `match` and each inserted
    base costs at least -`gap extend`, so with g genome bases fewer than
    g * match / -gap_extend transcript bases can be inserted."""
    match, _, _, gext = scoring
    gs = G[gi:]
    reach = len(gs) + int(len(gs) * match // -gext) if gext < 0 else len(T) - tj
    ts = T[tj:tj + reach]
    if len(gs) * len(ts) > MAX_DP_CELLS:
        return
    ops = _window_ops(gs, ts, scoring, t_end_free=True)
    if _ops_score(ops, gs, ts, scoring) <= 0:
        return
    _apply_ops(ops.rstrip("D"), gi, tj, G, T, blocks, events)


def _apply_ops(ops: str, gi: int, tj: int, G: str, T: str,
               blocks: list[tuple[int, int, int]], events: list[Event]) -> None:
    """Blocks and events of an aligned stretch starting at G[gi] / T[tj].
    Aligned columns whose bases differ become substitutions, one event per
    run; aligned columns that agree are not events."""
    k, n = 0, len(ops)
    while k < n:
        op = ops[k]
        r = k
        while r < n and ops[r] == op:
            r += 1
        run = r - k
        if op == "M":
            blocks.append((gi, tj, run))
            start = None
            for x in range(run + 1):
                diff = x < run and G[gi + x] != T[tj + x]
                if diff and start is None:
                    start = x
                elif not diff and start is not None:
                    events.append(Event("sub", gi + start, tj + start, x - start))
                    start = None
            gi += run
            tj += run
        elif op == "D":
            events.append(Event("del", gi, tj, run))
            gi += run
        else:
            events.append(Event("ins", gi, tj, run))
            tj += run
        k = r


def _annotate_shifts(G: str, T: str, events: list[Event]) -> None:
    """Equivalent placements of each indel. An indel can slide one base when
    the base it passes is the same on both sides; it never crosses another
    event. Sets e.lo / e.hi (g of the leftmost / rightmost placement) and
    e.ambiguous (more than one placement: the indel sits in a repeat)."""
    evs = sorted(events, key=lambda e: (e.g, e.t))
    # genome-side and transcript-side half-open spans of every event
    spans = [(e.g, e.g + (0 if e.kind == "ins" else e.n),
              e.t, e.t + (0 if e.kind == "del" else e.n)) for e in evs]
    g_before, t_before = [0], [0]
    for s in spans:
        g_before.append(max(g_before[-1], s[1]))
        t_before.append(max(t_before[-1], s[3]))
    g_after, t_after = [len(G)], [len(T)]
    for s in reversed(spans):
        g_after.append(min(g_after[-1], s[0]))
        t_after.append(min(t_after[-1], s[2]))
    g_after.reverse()
    t_after.reverse()
    for k, e in enumerate(evs):
        if e.kind == "sub":
            e.lo = e.hi = e.g
            continue
        g_min, t_min = g_before[k], t_before[k]
        g_max, t_max = g_after[k + 1], t_after[k + 1]
        n = e.n
        g, t = e.g, e.t
        if e.kind == "del":
            while g > g_min and t > t_min and G[g - 1] == T[t - 1] == G[g + n - 1]:
                g -= 1
                t -= 1
            e.lo = g
            g, t = e.g, e.t
            while g + n < g_max and t < t_max and G[g + n] == T[t] == G[g]:
                g += 1
                t += 1
            e.hi = g
        else:
            while g > g_min and t > t_min and G[g - 1] == T[t - 1] == T[t + n - 1]:
                g -= 1
                t -= 1
            e.lo = g
            g, t = e.g, e.t
            while g < g_max and t + n < t_max and G[g] == T[t + n] == T[t]:
                g += 1
                t += 1
            e.hi = g
        e.ambiguous = e.lo != e.hi


def align(G: str, T: str, gi: int = 0, tj: int = 0, scoring=None
          ) -> tuple[list[tuple[int, int, int]], list[Event]]:
    """Align two nearly identical sequences: runs of identity broken by a
    few substitutions and indels. Returns aligned blocks (g, t, length) and
    events.

    Identity is extended as far as it goes, so a lone indel lands at the
    3'-most position of a repeat (the HGVS convention). Where the sequences
    stop agreeing, _resync finds the next ANCHOR bases they share and the
    stretch in between is aligned with affine gap costs (_window_ops), so a
    block of unrelated bases is described by the substitutions and indels
    that explain it best. Indels that could sit elsewhere in a repeat are
    marked ambiguous, with the range of equivalent placements.

    The start is an anchor too: an identity run from (gi, tj) shorter than
    ANCHOR that does not reach an end can be chance (1-2 bases of an mRNA 5'
    end the annotation does not cover matching the first annotated bases).
    If _resync from the start finds mRNA-only bases there, the alignment
    starts after them (an insertion at the start, which align_transcript
    counts in mrna_unaligned_terminal_nt, as an --alignments soft clip) when that
    scores better than keeping the run: an unaligned mRNA end is free,
    so the k matches of the run must outweigh the gap they avoid (k * match <
    -(gap open + n * gap extend)). Otherwise (a substitution or an indel near
    the start, genome-only bases, a repeat) the run is kept, as before.

    The 3' end likewise: when the sequences share no ANCHOR bases after a
    difference (one near the end of G, or a divergent tail), _extend_tail
    aligns the rest of G if that scores above 0."""
    scoring = scoring or SCORING
    blocks: list[tuple[int, int, int]] = []
    events: list[Event] = []
    nG, nT = len(G), len(T)
    k = 0
    while gi + k < nG and tj + k < nT and k < ANCHOR and G[gi + k] == T[tj + k]:
        k += 1
    if k < ANCHOR and gi + k < nG and tj + k < nT:
        step = _resync(G, T, gi, tj)
        match, _, gopen, gext = scoring
        if step is not None and step[0] == 0 and k * match < -(gopen + gext * step[1]):
            events.append(Event("ins", gi, tj, step[1]))
            tj += step[1]
    while gi < nG and tj < nT:
        g0, t0 = gi, tj
        # Skip long identical runs at C speed before single-base finish.
        while gi + 256 <= nG and tj + 256 <= nT and G[gi:gi + 256] == T[tj:tj + 256]:
            gi += 256
            tj += 256
        while gi + 32 <= nG and tj + 32 <= nT and G[gi:gi + 32] == T[tj:tj + 32]:
            gi += 32
            tj += 32
        while gi < nG and tj < nT and G[gi] == T[tj]:
            gi += 1
            tj += 1
        if gi > g0:
            blocks.append((g0, t0, gi - g0))
        if gi >= nG or tj >= nT:
            break
        step = _resync(G, T, gi, tj)
        if step is None:
            _extend_tail(G, T, gi, tj, scoring, blocks, events)
            break
        a, b = step
        if a and b and a * b <= MAX_DP_CELLS:
            ops = _window_ops(G[gi:gi + a], T[tj:tj + b], scoring)
        else:
            # A plain indel (nothing to align), or a stretch too large for
            # the DP: pair what can be paired, the rest is an indel.
            m = min(a, b)
            ops = "M" * m + "D" * (a - m) + "I" * (b - m)
        _apply_ops(ops, gi, tj, G, T, blocks, events)
        gi += a
        tj += b
    _annotate_shifts(G, T, events)
    return blocks, events


# --------------------------------------------------------------------------- #
# Precomputed alignments (--alignments)
# --------------------------------------------------------------------------- #

@dataclass
class Alignment:
    """One record of an --alignments file: a transcript placed on a contig."""
    contig: str
    pos: int                       # first genome base covered (1-based)
    end: int                       # last genome base covered
    reverse: bool                  # transcript on the - strand
    cigar: list[tuple[str, int]]
    query_length: int              # transcript length implied by the CIGAR
    seq_ok: bool | None = None     # SEQ equals the --transcripts sequence (None: not checked)


CIGAR_OPS = "MIDNSHP=X"
_CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")
_SEQ_CODES = "=ACMGRSVTWYHKDBN"
_SEQ_PAIRS = [a + b for a in _SEQ_CODES for b in _SEQ_CODES]


_BAM_I32 = struct.Struct("<i").unpack
_BAM_REC_HDR = struct.Struct("<iiBBHHHi").unpack_from
_BYTES_DIGITS = frozenset(b"0123456789")


def _strip_version_bytes(raw: bytes) -> bytes:
    dot = raw.find(b".")
    if dot < 0:
        return raw
    end = dot + 1
    n = len(raw)
    while end < n and 48 <= raw[end] <= 57:
        end += 1
    if end == dot + 1:
        return raw
    return raw[:dot] + raw[end:]


def _bam_records(fh, keep, with_seq: bool = True, skip_flags: int = 0,
                 wanted_bytes: set[bytes] | None = None):
    """(name, flag, contig, pos, cigar, seq) of every BAM record whose name
    keep() accepts. The stream is read from the start, after the magic;
    BGZF is plain gzip, so neither an index nor a library is needed."""
    fh_read = fh.read

    def read(n: int) -> bytes:
        b = fh_read(n)
        if len(b) != n:
            raise SystemExit("truncated BAM file")
        return b

    l_text, = _BAM_I32(read(4))
    read(l_text)
    n_ref, = _BAM_I32(read(4))
    refs = []
    for _ in range(n_ref):
        l_name, = _BAM_I32(read(4))
        refs.append(read(l_name).rstrip(b"\0").decode())
        read(4)
    unpack_hdr = _BAM_REC_HDR
    unpack_from = struct.unpack_from
    cigar_ops = CIGAR_OPS
    seq_pairs_get = _SEQ_PAIRS.__getitem__
    while True:
        head = fh_read(4)
        if len(head) < 4:
            return
        size, = _BAM_I32(head)
        rec = read(size)
        ref_id, pos, l_name, _, _, n_cig, flag, l_seq = unpack_hdr(rec)
        if skip_flags and (flag & skip_flags):
            continue
        raw_name = rec[32:32 + l_name - 1]
        if wanted_bytes is not None:
            if _strip_version_bytes(raw_name) not in wanted_bytes:
                continue
            name = raw_name.decode()
        else:
            name = raw_name.decode()
            if not keep(name):
                continue
        off = 32 + l_name
        cigar = [(cigar_ops[v & 15], v >> 4)
                 for v in unpack_from(f"<{n_cig}I", rec, off)]
        seq = "*"
        if with_seq and l_seq:
            off += 4 * n_cig
            seq = "".join(map(seq_pairs_get,
                              rec[off:off + (l_seq + 1) // 2]))[:l_seq]
        yield name, flag, refs[ref_id] if ref_id >= 0 else "*", pos + 1, cigar, seq


def _sam_records(fh, keep):
    for line in fh:
        if line.startswith("@") or not line.strip():
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 10 or not keep(f[0]):
            continue
        cigar = [(op, int(n)) for n, op in _CIGAR_RE.findall(f[5])]
        yield f[0], int(f[1]), f[2], int(f[3]), cigar, f[9]


def alignment_records(path: str, keep=lambda name: True, with_seq: bool = True,
                      skip_flags: int = 0, wanted_bytes: set[bytes] | None = None):
    """Records of a BAM, SAM or gzipped SAM file (detected from the content)."""
    with open(path, "rb") as fh:
        magic = fh.read(4)
    if magic == b"CRAM":
        raise SystemExit(f"{path}: CRAM is not supported; convert it with "
                         "`samtools view -b`")
    if magic[:2] == b"\x1f\x8b":
        with gzip.open(path, "rb") as raw_fh:
            fh = io.BufferedReader(raw_fh, buffer_size=1 << 20)
            if fh.read(4) == b"BAM\x01":
                yield from _bam_records(fh, keep, with_seq, skip_flags=skip_flags,
                                        wanted_bytes=wanted_bytes)
                return
        with gzip.open(path, "rt") as fh:
            yield from _sam_records(fh, keep)
        return
    with open(path) as fh:
        yield from _sam_records(fh, keep)


def read_alignments(paths: list[str], wanted: set[str],
                    transcripts: dict[str, str] | None
                    ) -> tuple[dict[str, list[Alignment]], dict[str, str]]:
    """Records of the --alignments files for the wanted transcripts (ids
    without version), keyed like the FASTA. When --transcripts is given,
    each record's SEQ is checked against it (a record of another sequence
    version must not be used); otherwise the sequences come from SEQ."""
    out: dict[str, list[Alignment]] = {}
    seqs: dict[str, str] = {}
    wanted_bytes = {w.encode() for w in wanted}
    for path in paths:
        for name, flag, contig, pos, cigar, seq in alignment_records(
                path, lambda x: strip_version(x) in wanted,
                skip_flags=0x804, wanted_bytes=wanted_bytes):
            if flag & 0x804 or not cigar or contig == "*":   # unmapped, supplementary
                continue
            key = strip_version(name)
            reverse = bool(flag & 16)
            oriented = None
            if seq != "*" and not any(op == "H" for op, _ in cigar):
                s = seq.upper().replace("U", "T")
                oriented = revcomp(s) if reverse else s
            ref = transcripts.get(key) if transcripts is not None else None
            ok = None
            if oriented is not None:
                if ref is not None:
                    ok = oriented == ref
                else:
                    seqs.setdefault(key, oriented)
            out.setdefault(key, []).append(Alignment(
                contig, pos, pos + sum(n for op, n in cigar if op in "MDN=X") - 1,
                reverse, cigar, sum(n for op, n in cigar if op in "MIS=XH"), ok))
    return out, seqs


def pick_alignment(q: Query, records: list[Alignment] | None, genome: Genome,
                   contig: str) -> Alignment | str:
    """The record of this transcript on the run's contig that overlaps its
    annotated exons most, or why there is none."""
    if not records:
        return "not_in_file"
    here = [a for a in records if a.contig == q.chrom or genome.resolve(a.contig) == contig]
    if not here:
        return "other_contig"
    pieces = q.exons or [(r.g_start, r.g_end, "CDS") for r in q.rows]
    s, e = min(p[0] for p in pieces), max(p[1] for p in pieces)
    best = max(here, key=lambda a: min(e, a.end) - max(s, a.pos))
    if min(e, best.end) < max(s, best.pos):
        return "no_overlap"
    return best


def _runs_from_gpos(gpos: list[int]) -> list[tuple[int, int, int, bool]]:
    """Fallback run extractor when _from_alignment is called without precomputed runs."""
    n = len(gpos)
    if n == 0:
        return []
    is_minus = n > 1 and gpos[1] < gpos[0]
    step = -1 if is_minus else 1
    runs: list[tuple[int, int, int, bool]] = []
    i = 0
    while i < n:
        j = i + 1
        while j < n and gpos[j] == gpos[j - 1] + step:
            j += 1
        if is_minus:
            runs.append((gpos[j - 1], gpos[i], i, True))
        else:
            runs.append((gpos[i], gpos[j - 1], i, False))
        i = j
    if is_minus:
        runs.reverse()
    return runs


def _from_alignment(aln: Alignment, G: str, gpos: list[int], T: str,
                    runs: list[tuple[int, int, int, bool]] | None = None
                    ) -> tuple[list[tuple[int, int, int]], list[Event]] | str:
    """Blocks and events of an --alignments record in the coordinates of the
    spliced annotated sequence G (transcript orientation), or why the record
    cannot stand in for validate's own alignment.

    Operates at block/interval granularity in O(#exons + #CIGAR_ops) rather
    than iterating base-by-base."""
    if aln.query_length != len(T):
        return "length_differs"
    if aln.seq_ok is False:
        return "sequence_differs"
    if not gpos:
        return "low_coverage"
    if runs is None:
        runs = _runs_from_gpos(gpos)

    L = len(T)
    n_runs = len(runs)
    ri = 0
    raw_blocks: list[tuple[int, int, int]] = []
    total_aligned = 0
    p, q = aln.pos, 0
    aln_rev = aln.reverse
    for op, n in aln.cigar:
        if op in "M=X":
            end = p + n - 1
            while ri < n_runs and runs[ri][1] < p:
                ri += 1
            matched = 0
            k = ri
            while k < n_runs and runs[k][0] <= end:
                rs, re_, g0_run, is_minus = runs[k]
                ov_s = p if p > rs else rs
                ov_e = end if end < re_ else re_
                ov_len = ov_e - ov_s + 1
                matched += ov_len
                if aln_rev != is_minus:
                    if ov_len > 1:
                        return "not_colinear"
                    g_s = g0_run + (re_ - ov_s if is_minus else ov_s - rs)
                    q_off = q + (ov_s - p)
                    t_s = (L - 1 - q_off) if aln_rev else q_off
                    raw_blocks.append((g_s, t_s, 1))
                elif not aln_rev:
                    raw_blocks.append((g0_run + (ov_s - rs), q + (ov_s - p), ov_len))
                else:
                    raw_blocks.append((g0_run + (re_ - ov_e), L - 1 - (q + (ov_e - p)), ov_len))
                if re_ <= end:
                    k += 1
                else:
                    break
            ri = k
            if matched != n:
                return "exon_mismatch"
            total_aligned += matched
            p += n
            q += n
        elif op in "ISH":
            q += n
        elif op in "DN":
            p += n

    if total_aligned < 0.8 * min(len(G), L):
        return "low_coverage"
    if not raw_blocks:
        return "low_coverage"
    raw_blocks.sort()

    # Merge contiguous (g, t) blocks, verify colinearity, and record indels.
    blocks: list[tuple[int, int, int]] = []
    events: list[Event] = []
    g0, t0, n0 = raw_blocks[0]
    if g0:
        events.append(Event("del", 0, t0, g0))
    bg, bt, bn = g0, t0, n0
    for g, t, length in raw_blocks[1:]:
        prev_g_end = bg + bn
        prev_t_end = bt + bn
        if g < prev_g_end or t < prev_t_end:
            return "not_colinear"
        dg = g - prev_g_end
        dt = t - prev_t_end
        if dg == 0 and dt == 0:
            bn += length
        else:
            blocks.append((bg, bt, bn))
            if dg:
                events.append(Event("del", prev_g_end, prev_t_end, dg))
            if dt:
                events.append(Event("ins", g, prev_t_end, dt))
            bg, bt, bn = g, t, length
    blocks.append((bg, bt, bn))

    # Detect substitutions per block, skipping identical blocks at C speed.
    for bg, bt, bn in blocks:
        if G[bg:bg + bn] == T[bt:bt + bn]:
            continue
        gs = G[bg:bg + bn]
        ts = T[bt:bt + bn]
        sub_start = None
        for idx in range(bn):
            if gs[idx] != ts[idx]:
                if sub_start is None:
                    sub_start = idx
            elif sub_start is not None:
                events.append(Event("sub", bg + sub_start, bt + sub_start, idx - sub_start))
                sub_start = None
        if sub_start is not None:
            events.append(Event("sub", bg + sub_start, bt + sub_start, bn - sub_start))
    events.sort(key=lambda e: (e.g, e.t))
    return blocks, events


@dataclass
class TxAlignment:
    status: str               # identical | aligned | unalignable | no_transcript | contig_not_in_genome
    events: list[Event] = field(default_factory=list)   # genome vs mRNA differences
    cds_first: int = 0        # first / last annotated CDS base on the genome side
    cds_last: int = 0
    cds_t: int = -1           # first CDS base in the transcript
    # Annotated CDS with the genome/mRNA differences applied, one entry per
    # coding base: (genomic position or -1 when the genome lacks the base,
    # transcript index, genome-side base). Only kept when the CDS is affected.
    cds_bases: list[tuple[int, int, str]] | None = None
    # index in cds_bases of the first annotated coding base a genome/mRNA difference
    # moves (first_coordinate_shift_aa, annotated numbering, no renumbering)
    first_moved: int | None = None
    differences: list[list] = field(default_factory=list)  # rows of validation_differences.tsv
    # file (an --alignments record), internal, or internal:<why no record was used>
    source: str = "internal"
    # mrna_unaligned_terminal_nt: mRNA bases before the first and after the
    # last aligned base (5' and 3' ends), unaligned 3' A bases (poly(A))
    # excluded: a soft / hard clip or terminal insertion of the record, an mRNA
    # end the annotated exons do not cover (a placement cut by the end of a
    # patch or alt locus), or where validate's own alignment stops before the end of
    # the exons.
    outside_nt: int = 0
    # Does residue 1 of the source protein start, in the mRNA, where the
    # annotated CDS numbering puts it? False: the corrected coordinates are
    # discarded, or renumbered (protein_start, t2g). None = not checked (no
    # --proteins, or the mRNA does not encode the protein).
    numbering_ok: bool | None = None
    # Aligned blocks (genome-side index, transcript index, length) of the
    # spliced annotated sequence; kept to renumber a shifted CDS.
    blocks: list[tuple[int, int, int]] = field(default_factory=list)
    # numbering_ok False: 0-based mRNA index of residue 1 of the source protein
    # when the whole protein is encoded at exactly one position (else None).
    protein_start: int | None = None
    # 0-based mRNA index where the mRNA encodes the whole source protein, as
    # check_numbering found it (the annotated start when numbering_ok is True,
    # else the first position _protein_starts finds); None: the mRNA does not
    # encode it whole in one frame, or it was not checked. mrna_vs_protein
    # translates the mRNA there.
    protein_encoded_at: int | None = None
    # Per mRNA base, (genomic coordinate or -1, genome-side base or '-'): set
    # only to renumber a shifted CDS through an --alignments record.
    t2g: list[tuple[int, str]] | None = None
    # The same per-base placement when the numbering is right (numbering_ok
    # True), computed only to read recovered residues past the annotated CDS.
    t2g_beyond: list[tuple[int, str]] | None = None
    # Short `gap` spaces the --alignments record skips as introns (N): left
    # out of the aligned sequence (_pieces), here and in _mrna_to_genome.
    record_introns: frozenset = frozenset()
    # The annotated stop codon reads as a stop in the mRNA, in the frame of the
    # annotated start (its three bases aligned to consecutive mRNA bases): an
    # unaligned 3' end past it is 3' UTR even without a verified protein frame.
    stop_ok: bool = False
    # Annotated coding bases with no mRNA base and no event that explains it
    # (not a genome-only base): the alignment stops before them (a BAM record
    # ending inside the CDS, validate's own alignment failing to re-anchor or
    # to align the rest with a score above 0).
    # They are left unplaced in cds_bases. None: not assessed (no alignment).
    cds_unaligned_nt: int | None = None


def _stop_in_mrna(G: str, g2t: list[int], T: str, cds_first: int, cds_last: int,
                  cds_t: int, lead: int, table: dict[str, str]) -> bool:
    """Is the annotated stop codon a stop in the mRNA? Its three bases (after
    the last coding base, or the last three when the annotation includes the
    stop) aligned to consecutive mRNA bases that read a stop codon in the frame
    of the annotated start (cds_t - lead). An mRNA frameshift before it, a
    substitution in it or an unaligned base fails the check."""
    frame0 = cds_t - lead
    for s in (cds_last + 1, cds_last - 2):
        if s < cds_first or s + 3 > len(G):
            continue
        t = g2t[s]
        if t < 0 or g2t[s + 1] != t + 1 or g2t[s + 2] != t + 2:
            continue
        if (t - frame0) % 3 == 0 and table.get(T[t:t + 3]) == "*":
            return True
    return False


def _outside_exons(T: str, blocks: list[tuple[int, int, int]]) -> int:
    if not blocks:
        return len(T)
    t_lo = min(t0 for _, t0, _ in blocks)
    t_hi = max(t0 + n for _, t0, n in blocks)
    return t_lo + len(T[t_hi:].rstrip("A"))


def _pieces(q: Query, introns: frozenset = frozenset()) -> list[tuple[int, int, str]]:
    """Exonic pieces to align (UTR, CDS, and the short `gap` spaces aligned
    with them), minus the `gap` spaces in `introns`."""
    pieces = q.exons
    if introns:
        pieces = [p for p in pieces if not (p[2] == "gap" and (p[0], p[1]) in introns)]
    return sorted(pieces, reverse=(q.strand == "-"))


def _record_introns(aln: "Alignment", q: Query) -> frozenset:
    """The short `gap` spaces (SHORT_GAP_NT) that the --alignments record skips
    as an intron: an N operation spanning exactly that space. They are not
    aligned as genome bases (they would read as a deletion)."""
    gaps = {(s, e) for s, e, kind in q.exons if kind == "gap"}
    if not gaps:
        return frozenset()
    skipped, p = set(), aln.pos
    for op, n in aln.cigar:
        if op == "N" and (p, p + n - 1) in gaps:
            skipped.add((p, p + n - 1))
        if op in "M=XDN":
            p += n
    return frozenset(skipped)


def _spliced(q: Query, genome: Genome, contig: str, pieces
             ) -> tuple[str, list[int], int, int]:
    """Spliced sequence in transcript orientation, the genomic coordinate of
    each base, and the first/last CDS base."""
    seq: list[str] = []
    pos: list[int] = []
    first = last = None
    for s, e, kind in pieces:
        # A programmed -1 frameshift (PEG10) makes two CDS pieces share the
        # base the ribosome reads twice; the mRNA has it once, and so does
        # this sequence (the coding walk still reads it twice).
        if pos and q.strand == "+" and s <= pos[-1]:
            s = pos[-1] + 1
        elif pos and q.strand == "-" and e >= pos[-1]:
            e = pos[-1] - 1
        if s > e:
            continue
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


def _cds_pieces(q: Query) -> list[tuple[int, int, str]]:
    """The annotated CDS lines of q, in transcript order (protein checks)."""
    return sorted(((r.g_start, r.g_end, "CDS") for r in q.rows), reverse=(q.strand == "-"))


def _coding_positions(q: Query) -> list[int]:
    """Genomic coordinate of every annotated coding base, in translation
    order. Programmed frameshifts show up as skipped or repeated bases."""
    out: list[int] = []
    for s, e, _ in _cds_pieces(q):
        out.extend(range(s, e + 1) if q.strand == "+" else range(e, s - 1, -1))
    return out


def _spliced_runs(pieces, strand: str) -> list[tuple[int, int, int, bool]]:
    """Contiguous genomic intervals (gen_start, gen_end, g_idx_start, is_minus)
    matching _spliced(), sorted ascending by gen_start."""
    is_minus = strand == "-"
    runs: list[tuple[int, int, int, bool]] = []
    g_off = 0
    last_pos: int | None = None
    for s, e, _ in pieces:
        if last_pos is not None:
            if not is_minus and s <= last_pos:
                s = last_pos + 1
            elif is_minus and e >= last_pos:
                e = last_pos - 1
        if s > e:
            continue
        runs.append((s, e, g_off, is_minus))
        g_off += e - s + 1
        last_pos = s if is_minus else e
    if is_minus:
        runs.reverse()
    return runs


def align_transcript(q: Query, genome: Genome, contig: str, T: str,
                     aln: Alignment | str | None = None,
                     scoring=None) -> TxAlignment:
    """Align the mRNA to the annotated exons (UTRs included; q.exons, from
    isoform_structure.tsv). With `aln`, an --alignments record, its alignment
    is used as given; a string says why there is no usable record, and
    validate aligns the transcript itself."""
    if not q.exons:
        raise ValueError(f"{q.transcript_id}: no exon structure (read the run's "
                         "isoform_structure.tsv)")
    introns = _record_introns(aln, q) if isinstance(aln, Alignment) else frozenset()
    pieces = _pieces(q, introns)
    G, gpos, cds_first, cds_last = _spliced(q, genome, contig, pieces)
    fixed = None
    source = "internal"
    if isinstance(aln, Alignment):
        fixed = _from_alignment(aln, G, gpos, T, runs=_spliced_runs(pieces, q.strand))
        if isinstance(fixed, str) and introns:
            # The record is not usable: the 30-nt heuristic, as without it.
            introns = frozenset()
            pieces = _pieces(q)
            G, gpos, cds_first, cds_last = _spliced(q, genome, contig, pieces)
            fixed = _from_alignment(aln, G, gpos, T, runs=_spliced_runs(pieces, q.strand))
        if isinstance(fixed, str):
            source, fixed = "internal:" + fixed, None
        else:
            source = "file"
    elif isinstance(aln, str):
        source = "internal:" + aln

    if fixed is not None:
        blocks, events = fixed
        # Fast path for concordant BAM alignments: skip g2t / g_index / diff work.
        if (not events and len(blocks) == 1
                and blocks[0] == (0, 0, len(G)) and len(G) == len(T)):
            return TxAlignment("identical", [], cds_first, cds_last, cds_first,
                               source=source, record_introns=introns, cds_unaligned_nt=0)
        start_offset = None
    else:
        if G == T:
            return TxAlignment("identical", [], cds_first, cds_last, cds_first,
                               source=source, cds_unaligned_nt=0)
        gi = tj = 0
        blocks, events = align(G, T, gi, tj, scoring)
        # mRNA bases before the first / after the last aligned base are
        # mrna_unaligned_terminal_nt, not an insertion (as with an --alignments record).
        events = [e for e in events
                  if not (e.kind == "ins" and (e.t == 0 or e.t + e.n == len(T)))]
        if sum(n for _, _, n in blocks) < 0.8 * min(len(G), len(T)):
            return TxAlignment("unalignable", source=source)
        gap_pos = {p for s, e, kind in pieces if kind == "gap"
                   for p in range(s, e + 1)}
        if gap_pos:
            _snap_deletions_to_gaps(G, blocks, events,
                                    {i for i, p in enumerate(gpos) if p in gap_pos}, T)
        start_offset = tj - gi
    _annotate_shifts(G, T, events)

    g2t = [-1] * len(G)
    for g0, t0, n in blocks:
        g2t[g0:g0 + n] = range(t0, t0 + n)
    if g2t[cds_first] >= 0:
        cds_t = g2t[cds_first]
    elif start_offset is not None:
        cds_t = start_offset
    else:   # first coding base absent from the mRNA: count back from the next one
        cds_t = next((g2t[g] - (g - cds_first) for g in range(cds_first, len(G))
                      if g2t[g] >= 0), cds_first)
    tx = TxAlignment("aligned", events, cds_first, cds_last, cds_t, source=source)
    tx.record_introns = introns
    tx.blocks = blocks
    g_index = {p: i for i, p in enumerate(gpos)}
    coding = _coding_positions(q)
    dropped = {e.g + k for e in events if e.kind == "del" for k in range(e.n)}
    # Coding bases without an mRNA base that no genome-only event explains:
    # nothing says where the mRNA has them, so they get no coordinate.
    unplaced = {g for g in (g_index.get(p) for p in coding)
                if g is not None and g2t[g] < 0 and g not in dropped}
    tx.cds_unaligned_nt = sum(1 for p in coding if g_index.get(p) in unplaced)
    tx.outside_nt = _outside_exons(T, blocks)
    if tx.outside_nt > 0:
        tx.stop_ok = _stop_in_mrna(G, g2t, T, cds_first, cds_last, cds_t,
                                   _lead(q.cds_start_phase), _table(q, contig))
    tx.differences = _located_differences(q, G, gpos, T, events, cds_first, cds_last, cds_t)
    if not unplaced and not any(_event_in_cds(e, cds_first, cds_last, cds_t, _lead(q.cds_start_phase))
                                for e in events):
        return tx                       # coding bases untouched

    # Walk the annotated CDS and apply the genome/mRNA differences: bases the
    # mRNA has and the genome lacks are inserted (no genomic coordinate) and
    # genome-only bases are dropped. A base the annotation itself skips
    # (programmed frameshift) is in both sequences, so it stays skipped. A
    # coding base the alignment leaves without an mRNA base and no event
    # explains is unplaced (-1, -1), as a base an --alignments record does not
    # place: its residue is counted as without coordinate.
    g_of = g_index
    insert_at = {e.g: e for e in events if e.kind == "ins"}
    gap_pos = {p for s, e, kind in _pieces(q, introns) if kind == "gap"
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
                    bases.append((gpos[gg], g2t[gg], G[gg]) if g2t[gg] >= 0 else (-1, -1, "-"))
        mrna_only_before(g)
        prev_g = g
        if g in dropped:
            moved()
            continue
        if g in unplaced:
            moved()
            bases.append((-1, -1, "-"))
            continue
        bases.append((p, g2t[g], G[g]))
    tx.cds_bases = bases
    return tx


def _snap_deletions_to_gaps(G: str, blocks: list[tuple[int, int, int]],
                            events: list[Event], gap_g: set[int], T: str | None = None) -> None:
    """A genome-only stretch can often sit at several places that give the
    same mRNA (repeats, motifs like CTGCAG). align() picks the 3'-most. When
    the annotation left a gap of the same length nearby and removing the gap
    instead yields the same sequence, put the deletion on the gap, so the
    alignment agrees with the annotated structure and no coordinate moves.
    Then, with the mRNA T, _tie_deletions_to_gaps settles the placements
    that differ in sequence but align equally well."""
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
    if T is not None:
        _tie_deletions_to_gaps(G, T, blocks, events, runs)


def _tie_deletions_to_gaps(G: str, T: str, blocks: list[tuple[int, int, int]],
                           events: list[Event], runs: list[list[int]]) -> None:
    """A genome-only stretch that the rule above left off an annotated gap
    of its length, within the same 50 bases, goes onto the gap when the mRNA
    aligns there with no more mismatches than where align() put it: the
    alignment evidence is a tie and the annotation decides it (SYN2's 26-nt
    gap on GRCh37: six placements with 5 mismatches each). The annotation
    never outweighs a better alignment. Not moved: a deletion already on a
    gap of its length, onto a gap that holds another deletion, or across
    another indel (the stretch between the two placements must be aligned
    base to base). Substitutions in that stretch are recomputed."""
    starts = {r[0]: len(r) for r in runs}
    for ev in [e for e in events if e.kind == "del"]:
        if starts.get(ev.g) == ev.n:
            continue                      # already on an annotated gap of its length
        taken = {e.g for e in events if e.kind == "del"}
        for run in runs:
            s, n = run[0], len(run)
            if n != ev.n or s == ev.g or abs(s - ev.g) > 50 or s in taken:
                continue
            lo, hi = min(s, ev.g), max(s, ev.g) + n
            if any(e is not ev and e.kind in ("ins", "del") and lo - 1 <= e.g <= hi
                   for e in events):
                break
            g2t = [-1] * len(G)
            for g0, t0, m in blocks:
                g2t[g0:g0 + m] = range(t0, t0 + m)
            t_lo = ev.t - (ev.g - lo)
            cur_g = [g for g in range(lo, hi) if not ev.g <= g < ev.g + n]
            alt_g = [g for g in range(lo, hi) if not s <= g < s + n]
            if t_lo < 0 or t_lo + len(cur_g) > len(T) or \
                    any(g2t[g] != t_lo + k for k, g in enumerate(cur_g)):
                break
            Tw = T[t_lo:t_lo + len(cur_g)]
            mismatches = lambda gs: sum(G[g] != Tw[k] for k, g in enumerate(gs))
            if mismatches(alt_g) > mismatches(cur_g):
                break
            for g in range(lo, hi):
                g2t[g] = -1
            for k, g in enumerate(alt_g):
                g2t[g] = t_lo + k
            new_blocks: list[tuple[int, int, int]] = []
            for g, t in enumerate(g2t):
                if t < 0:
                    continue
                g0, t0, m = new_blocks[-1] if new_blocks else (-1, -1, 0)
                if g0 + m == g and t0 + m == t:
                    new_blocks[-1] = (g0, t0, m + 1)
                else:
                    new_blocks.append((g, t, 1))
            blocks[:] = new_blocks
            events[:] = [e for e in events if not (e.kind == "sub" and lo <= e.g < hi)]
            ev.g, ev.t = s, t_lo + (s - lo)
            start = None
            for k, g in enumerate(alt_g + [None]):
                diff = g is not None and G[g] != Tw[k]
                if diff and start is None:
                    start = k
                elif not diff and start is not None:
                    events.append(Event("sub", alt_g[start], t_lo + start, k - start))
                    start = None
            events.sort(key=lambda e: (e.g, e.t))
            break


def _event_in_cds(e: Event, cds_first: int, cds_last: int, cds_t: int, lead: int) -> bool:
    """Whether a genome/mRNA difference is in the annotated CDS. By its genome
    position, except an insertion placed before the first coding base: its
    bases lie, in the mRNA, before the CDS, so it is coding only if it reaches
    the annotated CDS there (the missing bases of a partial first codon
    included); otherwise it is 5' UTR."""
    if e.kind == "ins" and e.g == cds_first:
        return e.t + e.n > cds_t - lead
    return cds_first <= e.g <= cds_last


def _cds_unaligned(tx: TxAlignment, T: str, frame: tuple[int, int] | None) -> int | None:
    """cds_unaligned_nt: bases of the reference CDS the alignment does not
    compare, or None when that cannot be told.
    - Protein frame (verified numbering, or renumbered): the protein's coding
      bases in the mRNA before the first / after the last aligned base,
      counted on the mRNA from the alignment span. Unaligned coding bases
      inside the span are insertions, already events.
    - Annotated frame: the annotated coding bases without an mRNA base and no
      genome-only event that explains them (tx.cds_unaligned_nt), counted on
      the genome. An unaligned mRNA end may be coding (the protein
      can start before the annotated CDS): None (unknown), unless it is a 3'
      end past an annotated stop that reads as a stop in the mRNA (3' UTR).
    """
    if tx.status == "identical":
        span = (0, len(T))        # the mRNA is the spliced annotation
    elif tx.blocks:
        span = (min(t0 for _, t0, _ in tx.blocks), max(t0 + n for _, t0, n in tx.blocks))
    else:
        span = None
    if frame:
        ps, pe = frame
        if span is None:
            return pe - ps
        lo, hi = span
        return max(0, min(lo, pe) - ps) + max(0, pe - max(hi, ps))
    if tx.outside_nt > 0 and span is not None:
        lo, hi = span
        if lo > 0 or (T[hi:].rstrip("A") and not tx.stop_ok):
            return None
    return tx.cds_unaligned_nt


def _annotated_split(e: Event, cds_first: int, cds_last: int, cds_t: int,
                     lead: int) -> tuple[int, str]:
    """(coding nt, region) of an event in the annotated frame (no verified
    protein frame). An insertion just before the first coding base that
    supplies the missing bases of a partial first codon is mixed: only those
    bases are coding."""
    if e.g > cds_last:
        return 0, "3'UTR"
    if not _event_in_cds(e, cds_first, cds_last, cds_t, lead):
        return 0, "5'UTR"
    if e.kind == "ins" and e.g == cds_first:
        coding = min(e.n, e.t + e.n - (cds_t - lead))
        return coding, "CDS" if coding == e.n else "5'UTR+CDS"
    return e.n, "CDS"


def _protein_frame(q: Query, tx: TxAlignment, ref: str | None,
                   allow_internal: bool = False) -> tuple[int, int] | None:
    """The protein's CDS in the mRNA, [start, end) (stop codon excluded, as
    in the CDS lines of the GTF), when the numbering is verified (start =
    cds_t - lead) or shifted to one position that the renumbering uses (an
    --alignments record, or internal alignment with --allow-internal-recovery);
    None otherwise: the annotated frame is kept."""
    if ref is None or tx.status not in ("identical", "aligned") or tx.cds_t < 0:
        return None
    if tx.numbering_ok is True:
        start = tx.cds_t - _lead(q.cds_start_phase)
    elif tx.numbering_ok is False and tx.protein_start is not None \
            and (tx.source == "file" or allow_internal):
        start = tx.protein_start
    else:
        return None
    return start, start + 3 * len(ref)


def _frame_split(kind: str, t: int, n: int, frame: tuple[int, int]) -> tuple[int, str]:
    """(coding nt, region) of an event in the protein frame: an event with
    coding and UTR bases is one event, region 5'UTR+CDS or CDS+3'UTR, and
    only its coding bases count. A deletion is coding when it lies between
    two coding bases of the mRNA."""
    ps, pe = frame
    if kind == "del":
        if ps < t < pe:
            return n, "CDS"
        return 0, "5'UTR" if t <= ps else "3'UTR"
    coding = max(0, min(t + n, pe) - max(t, ps))
    if coding == n:
        return coding, "CDS"
    if coding == 0:
        return 0, "5'UTR" if t < ps else "3'UTR"
    return coding, "5'UTR+CDS" if t < ps else "CDS+3'UTR"


def _reframe_row(row: list, frame: tuple[int, int]) -> list:
    """validation_differences row in the protein frame: region and residue
    (the protein's numbering, that of the queries and of the renumbered
    domains; first coding residue the event touches)."""
    r = dict(zip(DIFFERENCE_HEADER, row))
    kind = {"transcript_insertion": "ins", "transcript_deletion": "del"}.get(r["kind"], "sub")
    t = int(r["transcript_position"]) - 1
    n = len(r["genome_allele"] if kind == "del" else r["transcript_allele"])
    coding, region = _frame_split(kind, t, n, frame)
    r["region"] = region
    r["residue"] = (max(t, frame[0]) - frame[0]) // 3 + 1 if coding else "NA"
    return [r[k] for k in DIFFERENCE_HEADER]


def _located_differences(q: Query, G: str, gpos: list[int], T: str, events: list[Event],
                         cds_first: int, cds_last: int, cds_t: int) -> list[list]:
    """One row per genome/mRNA difference, placed on the genome. Alleles are
    given on the + strand, like a VCF, so they can be joined with variant
    databases. An insertion in the mRNA is placed between its two flanking
    genome bases. For indels, equivalent_start/end span every placement that
    gives the same sequences (wider than the indel inside a repeat), so two
    alignments that place it differently can be recognised as the same."""
    minus = q.strand == "-"
    lead = _lead(q.cds_start_phase)
    last = len(gpos) - 1

    def fwd(seq: str) -> str:
        return (revcomp(seq) if minus else seq) or "-"

    def extent(lo: int, hi: int) -> tuple[int, int]:
        span = [gpos[i] for i in (max(lo, 0), min(hi, last)) if 0 <= i <= last]
        return min(span), max(span)

    rows = []
    for e in events:
        lo = e.lo if e.lo >= 0 else e.g
        hi = e.hi if e.hi >= 0 else e.g
        if e.kind == "ins":
            start, end = extent(e.g - 1, e.g)
            genome_allele, mrna_allele = "-", fwd(T[e.t:e.t + e.n])
            kind = "transcript_insertion"
            equivalent = extent(lo - 1, hi)
        else:
            span = gpos[e.g:e.g + e.n]
            start, end = min(span), max(span)
            genome_allele = fwd(G[e.g:e.g + e.n])
            mrna_allele = fwd(T[e.t:e.t + e.n]) if e.kind == "sub" else "-"
            kind = "substitution" if e.kind == "sub" else "transcript_deletion"
            equivalent = ("NA", "NA") if e.kind == "sub" else extent(lo, hi + e.n - 1)
        # Annotated frame; check_transcripts moves the row to the protein's
        # frame when the numbering is verified (_reframe_row).
        coding, region = _annotated_split(e, cds_first, cds_last, cds_t, lead)
        # first coding residue the event touches (an insertion reaching the
        # CDS from before it touches residue 1)
        residue = max(1, (e.t - cds_t + lead) // 3 + 1) if coding else "NA"
        rows.append(_row(DIFFERENCE_HEADER, {
            "transcript_id": q.transcript_id, "gene_name": q.gene_name, "chrom": q.chrom,
            "strand": q.strand, "region": region, "kind": kind, "genomic_start": start,
            "genomic_end": end, "genome_allele": genome_allele,
            "transcript_allele": mrna_allele, "transcript_position": e.t + 1,
            "residue": residue, "ambiguous_repeat": str(e.ambiguous).lower(),
            "equivalent_start": equivalent[0], "equivalent_end": equivalent[1]}))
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


def _protein_matches(obs: str, ref: str, nt: str | None = None) -> bool:
    """obs (a translation) encodes ref residue by residue: the first residue may
    differ (non-AUG starts), X on either side and Sec/Pyl read through TGA/TAG
    pass."""
    if len(obs) < len(ref):
        return False
    for i, (x, y) in enumerate(zip(obs, ref)):
        if i == 0 or x == y or "X" in (x, y):
            continue
        if x == "*":
            codon = nt[3 * i:3 * i + 3] if nt is not None and 3 * i + 3 <= len(nt) else None
            if y == "U" and (codon is None or codon == "TGA"):
                continue
            if y == "O" and (codon is None or codon == "TAG"):
                continue
        return False
    return True


def _protein_starts(T: str, ref: str, table: dict[str, str]) -> list[int]:
    """Every 0-based mRNA index where residue 1 of `ref` starts and the whole
    protein is encoded from there (found by translation, in the 3 frames;
    each hit of residues 2-41 is checked over the full length)."""
    if len(ref) < 2:
        return []
    seed = ref[1:min(len(ref), 41)]
    out = []
    for fr in range(3):
        tr = translate(T[fr:], table)
        k = tr.find(seed)
        while k >= 0:
            o = fr + 3 * (k - 1)
            if o >= 0:
                sub = T[o:o + 3 * len(ref)]
                if _protein_matches(translate(sub, table), ref, nt=sub):
                    out.append(o)
            k = tr.find(seed, k + 1)
    return sorted(out)


def _protein_start(T: str, ref: str, table: dict[str, str]) -> int | None:
    """0-based index in the mRNA of the first base of residue 1 of `ref`, found
    by translation, or None when the mRNA does not encode the whole protein."""
    starts = _protein_starts(T, ref, table)
    return starts[0] if starts else None


def check_numbering(q: Query, tx: TxAlignment, T: str, ref: str | None,
                    table: dict[str, str]) -> None:
    """Set tx.numbering_ok: whether the residue numbers of the annotated CDS are
    those of the source protein (its residue 1 starts, in the mRNA, at the first
    annotated coding base minus the partial first codon). Called once per
    transcript; reads the alignment and never changes it."""
    if ref is None or tx.status not in ("identical", "aligned") or tx.cds_t < 0:
        return
    e = tx.cds_t - _lead(q.cds_start_phase)
    if e >= 0:
        sub = T[e:e + 3 * len(ref)]
        if _protein_matches(translate(sub, table), ref, nt=sub):
            tx.numbering_ok = True
            tx.protein_encoded_at = e
            return
    # Wrong only when the mRNA demonstrably encodes the whole protein elsewhere;
    # if it encodes it nowhere (mRNA differences, programmed frameshifts), the
    # numbering stays unchecked (None) and nothing is discarded. The position
    # is kept for renumbering only when it is the only one.
    starts = _protein_starts(T, ref, table)
    if starts:
        tx.numbering_ok = False
        tx.protein_start = starts[0] if len(starts) == 1 else None
        tx.protein_encoded_at = starts[0]


def _mrna_to_genome(q: Query, genome: Genome, contig: str, tx: TxAlignment,
                    T: str) -> list[tuple[int, str]]:
    """Per mRNA base, its genomic coordinate and genome-side base through the
    alignment's blocks over the annotated exons, or (-1, '-') where the
    alignment gives it none (soft clip, insertion, unaligned end)."""
    G, gpos, _, _ = _spliced(q, genome, contig, _pieces(q, tx.record_introns))
    out = [(-1, "-")] * len(T)
    blocks = tx.blocks if tx.status == "aligned" else [(0, 0, min(len(G), len(T)))]
    for g0, t0, n in blocks:
        out[t0:t0 + n] = zip(gpos[g0:g0 + n], G[g0:g0 + n])
    return out


def _completeness(requested: int, mapped: int, outside: int, absent: int,
                  source: str) -> tuple[str, str]:
    """completeness (complete | partial | unmapped) of the requested bases in the
    coordinates validate reports and, when some have none, why (joined with '+'):
      gtf_incomplete      the annotated CDS does not number those residues (past
                          its end, or its partial first codon)
      bam_unaligned       the --alignments record leaves those bases unplaced
      internal_unaligned  validate's own alignment leaves them unplaced
      unknown             none of the above explains it
    (adjust_domain sets unmapped with gtf_incomplete / unknown itself when the
    annotated CDS numbers the residues differently and is not renumbered;
    check_transcripts sets no_transcript / contig_not_in_genome when the
    transcript could not be checked.)"""
    if mapped >= requested:
        return "complete", "-"
    reasons = []
    if outside > 0:
        reasons.append("gtf_incomplete")
    if absent > 0:
        reasons.append("bam_unaligned" if source == "file" else "internal_unaligned")
    return ("unmapped" if mapped <= 0 else "partial"), "+".join(reasons) or "unknown"


NOT_COMPARED = "not_compared"


def _vs_protein(obs: str, ref: str, first: int) -> str:
    """corrected_vs_protein of a domain: compare() of what the genome encodes
    at its coordinates (obs, residue `first` on) with the source protein, or
    not_compared when no residue can be compared: every codon has a base
    without a coordinate (or an N) and translates to X, or the residue is X
    in the protein. X residues never count as a match."""
    exp = ref[first - 1:first - 1 + len(obs)]
    if obs.endswith("*") and len(obs) == len(exp) + 1:
        obs = obs[:-1]
    if not any(o != "X" and e != "X" for o, e in zip(obs, exp)):
        return NOT_COMPARED
    return compare(obs, exp, first).status


def adjust_domain(q: Query, tx: TxAlignment, T: str, contig: str | None,
                  ref: str | None = None, genome: Genome | None = None,
                  beyond: tuple[int, list[tuple[int, str]]] | None = None) -> dict:
    """Corrected coordinates of one domain through the transcript alignment.
    With the source protein, also checks what the genome encodes at the
    corrected coordinates (bases the genome lacks count as unknown), and
    reports not_compared when no residue can be checked. `genome` lets the
    check run when the alignment leaves map's coordinates as they are.
    `beyond` = (o, per-mRNA-base placement): a residue with no whole codon in
    the annotated CDS is read at mRNA [o + 3(k-1), o + 3k) with the
    coordinates of that placement (only for recovered queries, see
    recover_domain); residues inside the annotated CDS are read as always."""
    original = _original_blocks(q)
    row = {"original_blocks": original, "corrected_blocks": original,
           "coordinate_status": "unchanged", "genome_nt_diffs": 0, "absent_in_genome_nt": 0,
           "ambiguous_repeat": False, "aa_changes": [], "unresolved": [], "vs_protein": "NA"}
    requested = 3 * (q.aa_end - q.aa_start + 1)
    every_residue = list(range(q.aa_start, q.aa_end + 1))
    if tx.numbering_ok is False and tx.t2g is not None:
        # Renumbered: the annotated CDS numbers the residues differently from
        # the source protein, which the mRNA encodes whole at exactly one
        # position (check_numbering), and an --alignments record places the
        # mRNA. Residue k is read at mRNA [start + 3(k-1), start + 3k), each
        # base with the coordinate that record gives it (-1: unplaced, counted
        # as absent). The annotation is not extended and map's coordinates
        # stay in original_blocks.
        o = tx.protein_start
        span = [(tx.t2g[t][0], t, tx.t2g[t][1])
                for t in range(o + 3 * (q.aa_start - 1), min(len(T), o + 3 * q.aa_end))]
        codons = [span[3 * i:3 * i + 3] for i in range(q.aa_end - q.aa_start + 1)]
    elif tx.numbering_ok is False:
        # Shifted numbering that cannot be renumbered (several compatible
        # positions, or no --alignments record): the positions of these
        # residue numbers belong to other residues, so none is reported as
        # corrected; map's stay in original_blocks. With an --alignments record
        # the mRNA placement is given, so the difference is the annotation's;
        # with validate's own alignment the alignment itself may be the cause.
        row.update(corrected_blocks=[], coordinate_status="no_coordinates", genome_nt_diffs="NA",
                   absent_in_genome_nt="NA", ambiguous_repeat="NA",
                   completeness="unmapped",
                   incomplete_reason="gtf_incomplete" if tx.source == "file" else "unknown",
                   vs_protein=NOT_COMPARED if ref is not None else "NA",
                   unresolved=every_residue)
        return row
    elif tx.cds_bases is None and beyond is None:
        # No genome/mRNA difference in the CDS: map's coordinates stand. With
        # the protein, check what the genome encodes there (as for any other
        # unmoved domain). The requested bases are counted as coding positions
        # (map's pieces, with multiplicity): a genome base two CDS lines share
        # (a -1 programmed frameshift, PEG10) is read twice, and is one
        # position in original_blocks only.
        n = sum(b - a + 1 for a, b in _domain_pieces(q.rows))
        row["completeness"], row["incomplete_reason"] = _completeness(
            requested, n, requested - n, 0, tx.source)
        # map's projection: the requested bases [o, o + n), o = the bases of a
        # partial first codon the annotation lacks; the rest runs past its end.
        o = _lead(q.cds_start_phase) if q.aa_start == 1 else 0
        row["unresolved"] = [k for i, k in enumerate(every_residue)
                             if 3 * i < o or 3 * i + 2 >= o + n]
        if ref is not None and genome is not None and contig is not None:
            nt = _cds_bases(genome, contig, q.strand, _domain_pieces(q.rows))
            if q.aa_start == 1:
                nt = "N" * _lead(q.cds_start_phase) + nt
            row["vs_protein"] = _vs_protein(translate(nt, _table(q, contig)), ref, q.aa_start)
        return row
    else:
        lead = _lead(q.cds_start_phase)
        bases = tx.cds_bases or []
        span = bases[max(0, 3 * (q.aa_start - 1) - lead):3 * q.aa_end - lead]
        padded = [(-1, -1, "N")] * lead + bases
        codons = [padded[3 * (k - 1):3 * k] for k in range(q.aa_start, q.aa_end + 1)]
        if beyond is not None:
            # Past the annotated CDS (no whole codon in cds_bases): the codon
            # the protein uses in the mRNA, placed by the --alignments record
            # (-1: a base it leaves unplaced; past the mRNA: a short codon).
            o, placed = beyond
            codons = [c if len(c) == 3 else
                      [(placed[t][0], t, placed[t][1])
                       for t in range(o + 3 * (k - 1), min(len(T), o + 3 * k))]
                      for k, c in zip(every_residue, codons)]
            span = [b for c in codons for b in c]
    absent = sum(1 for p, _, _ in span if p < 0)
    row["completeness"], row["incomplete_reason"] = _completeness(
        requested, len(span) - absent, requested - len(span), absent, tx.source)
    corrected = _blocks([p for p, _, _ in span if p >= 0])
    subs = sum(1 for p, t, b in span if p >= 0 and t >= 0 and T[t] != b)
    ts = [t for _, t, _ in span if t >= 0]
    row.update(corrected_blocks=corrected, genome_nt_diffs=subs,
               absent_in_genome_nt=sum(1 for p, _, _ in span if p < 0),
               ambiguous_repeat=bool(ts) and any(
                   e.ambiguous and min(ts) <= e.t <= max(ts)
                   for e in tx.events if e.kind != "sub"))

    # Residues the genome encodes differently from the mRNA at the corrected
    # position. A codon with a base without genomic coordinate (absent from
    # the genome, left unplaced by the alignment, the missing bases of a
    # partial first codon) or past the annotated CDS / the mRNA is unresolved,
    # not a change; an X left in the changes comes from the sequences (N).
    table = _table(q, contig)
    changes = []
    encoded = []
    unresolved = []
    for k, codon in zip(every_residue, codons):
        if len(codon) < 3:
            unresolved.extend(range(k, q.aa_end + 1))
            break
        mrna = "".join(T[t] if t >= 0 else "N" for _, t, _ in codon)
        gen = "".join(b if p >= 0 else "N" for p, _, b in codon)
        a, b = table.get(mrna, "X"), table.get(gen, "X")
        encoded.append(b)
        if any(p < 0 for p, _, _ in codon):
            unresolved.append(k)
        elif all(t >= 0 for _, t, _ in codon) and a != b:
            changes.append((k, a, b))
    row["aa_changes"] = changes
    row["unresolved"] = unresolved
    if ref is not None:
        row["vs_protein"] = _vs_protein("".join(encoded), ref, q.aa_start)
    # coordinate_status says only what happened to the coordinates; how the
    # sequence the genome encodes there compares with the protein is
    # corrected_vs_protein (sequence agreement, not positional certainty),
    # mRNA/genome differences are substituted_nt and missing bases are
    # completeness.
    if not corrected:
        # The alignment places none of the requested bases.
        row["coordinate_status"] = "no_coordinates"
    elif corrected != original:
        row["coordinate_status"] = "adjusted"
    return row


# vs_protein values shown in orange: the genome at the coordinates does not encode
# the protein's residues (indel) or nothing was compared (not_compared).
# A sequence description, not a verdict on the coordinates.
UNCONFIRMED = ("indel", NOT_COMPARED)


def _bed_rgb(coordinate_status: str, vs_protein: str) -> str:
    """BED colour, as before v10: red, adjusted and corrected_vs_protein ok or
    substitution (or no protein given); orange, indel or not_compared
    (adjusted, recovered or not); blue, recovered and ok
    or substitution; grey, unchanged."""
    if vs_protein in UNCONFIRMED:
        return "230,145,56"
    if coordinate_status == "recovered":
        return "38,139,210"
    return "220,50,47" if coordinate_status == "adjusted" else "120,120,120"


def recover_domain(q: Query, tx: TxAlignment, T: str, contig: str | None,
                   ref: str | None, genome: Genome,
                   allow_internal: bool = False) -> dict:
    """adjust_domain for a query map refused with domain_beyond_protein_length
    (q.recovered; no row in the domain, so nothing of map's to keep). Placed
    only through an --alignments record (or internal alignment when
    allow_internal=True) and with the protein, whose length the range is
    checked against."""
    every = list(range(q.aa_start, q.aa_end + 1))
    none = {"corrected_blocks": [], "coordinate_status": "no_coordinates",
            "genome_nt_diffs": "NA", "absent_in_genome_nt": "NA", "ambiguous_repeat": "NA",
            "aa_changes": [], "unresolved": every, "completeness": "unmapped",
            "vs_protein": NOT_COMPARED if ref is not None else "NA"}
    if ref is None:
        return {**none, "incomplete_reason": "no_reference"}
    if tx.source != "file" and not allow_internal:
        return {**none, "incomplete_reason": "requires_alignments"}
    if q.aa_start > len(ref):
        return {**none, "incomplete_reason": "beyond_protein"}
    inside = q if q.aa_end <= len(ref) else dataclasses.replace(q, aa_end=len(ref))
    beyond = None
    if tx.numbering_ok is True and tx.cds_t >= 0 and contig is not None:
        if tx.t2g_beyond is None:
            tx.t2g_beyond = _mrna_to_genome(q, genome, contig, tx, T)
        beyond = (tx.cds_t - _lead(q.cds_start_phase), tx.t2g_beyond)
    r = adjust_domain(inside, tx, T, contig, ref, genome, beyond)
    if inside is not q:
        r["unresolved"] = list(r["unresolved"]) + list(range(len(ref) + 1, q.aa_end + 1))
        if r["completeness"] == "complete":
            r["completeness"], r["incomplete_reason"] = "partial", "beyond_protein"
        else:
            r["incomplete_reason"] += "+beyond_protein"
    if r["corrected_blocks"]:
        r["coordinate_status"] = "recovered"
    else:
        r.update(coordinate_status="no_coordinates", genome_nt_diffs="NA",
                 absent_in_genome_nt="NA", ambiguous_repeat="NA")
    return r


def resolve_transcript_id(tid: str, available) -> str:
    """The id itself, or for a RefSeq placement (NM_x_1) not in `available`, NM_x."""
    return tid if tid in available else base_transcript_id(tid)


_PRECOMPUTE_CTX: tuple | None = None


def _precompute_tx_batch(batch: list[Query]) -> list[tuple[str, TxAlignment]]:
    genome, transcripts, tx_map, proteins, protein_map, alignments, scoring, allow_internal = _PRECOMPUTE_CTX
    out: list[tuple[str, TxAlignment]] = []
    for q in batch:
        tid = resolve_transcript_id((tx_map or {}).get(q.transcript_id, q.transcript_id), transcripts)
        contig = genome.resolve(q.chrom)
        T = transcripts.get(tid, "")
        if contig is None:
            tx = TxAlignment("contig_not_in_genome", source="NA")
        elif not T:
            tx = TxAlignment("no_transcript", source="NA")
        elif not q.rows:
            tx = TxAlignment("unalignable", source="NA")
        elif not q.exons:
            raise ValueError(f"{q.transcript_id}: no exon structure; the transcript "
                             "checks need the run's isoform_structure.tsv")
        else:
            aln = None
            if alignments is not None:
                aln = pick_alignment(q, alignments.get(tid) or alignments.get(
                    base_transcript_id(tid)), genome, contig)
            try:
                tx = align_transcript(q, genome, contig, T, aln, scoring)
            except (IndexError, ValueError):
                tx = TxAlignment("unalignable", source="NA")
            if proteins is not None:
                check_numbering(q, tx, T, proteins.get(
                    (protein_map or {}).get(q.protein_id, q.protein_id)), _table(q, contig))
                if tx.numbering_ok is False and tx.protein_start is not None \
                        and (tx.source == "file" or allow_internal):
                    tx.t2g = _mrna_to_genome(q, genome, contig, tx, T)
        out.append((q.transcript_id, tx))
    return out


class TranscriptCheck:
    """The --transcripts / --alignments checks, one query at a time
    (check_queries). With `alignments`, each transcript's record on the
    run's contig replaces validate's alignment."""

    def __init__(self, genome: Genome, transcripts: dict[str, str],
                 tx_map: dict[str, str] | None, proteins: dict[str, str] | None,
                 protein_map: dict[str, str] | None, max_positions: int,
                 alignments: dict[str, list[Alignment]] | None = None, scoring=None,
                 sources: Counter | None = None,
                 placement_counts: dict[str, tuple[int, int, int]] | None = None,
                 statuses: dict[str, str] | None = None,
                 allow_internal_recovery: bool = False):
        self.genome, self.transcripts, self.tx_map = genome, transcripts, tx_map
        self.proteins, self.protein_map, self.max_positions = proteins, protein_map, max_positions
        self.alignments, self.scoring, self.sources = alignments, scoring, sources
        self.placement_counts, self.statuses = placement_counts, statuses
        self.allow_internal_recovery = allow_internal_recovery
        self.done: dict[str, TxAlignment] = {}
        self._precomputed: dict[str, TxAlignment] = {}

    def precompute(self, queries: list[Query], threads: int) -> None:
        """Align unique transcripts in parallel across `threads` worker
        processes (POSIX fork) before the sequential output pass."""
        if threads <= 1 or os.name != "posix":
            return
        unique: list[Query] = []
        seen: set[str] = set()
        for q in queries:
            if q.transcript_id not in seen and q.transcript_id not in self.done:
                seen.add(q.transcript_id)
                unique.append(q)
        if len(unique) < 64:
            return
        import multiprocessing
        global _PRECOMPUTE_CTX
        n_workers = min(threads, len(unique))
        chunk_sz = max(1, (len(unique) + n_workers * 4 - 1) // (n_workers * 4))
        batches = [unique[i:i + chunk_sz] for i in range(0, len(unique), chunk_sz)]
        _PRECOMPUTE_CTX = (self.genome, self.transcripts, self.tx_map, self.proteins,
                           self.protein_map, self.alignments, self.scoring,
                           self.allow_internal_recovery)
        try:
            ctx = multiprocessing.get_context("fork")
            with ctx.Pool(processes=n_workers) as pool:
                for res_batch in pool.map(_precompute_tx_batch, batches):
                    for tid, tx in res_batch:
                        self._precomputed[tid] = tx
        finally:
            _PRECOMPUTE_CTX = None

    def _where(self, q: Query):
        tid = resolve_transcript_id((self.tx_map or {}).get(q.transcript_id, q.transcript_id),
                                    self.transcripts)
        return tid, self.genome.resolve(q.chrom), self.transcripts.get(tid, "")

    def row(self, q: Query) -> dict:
        """The transcript row of q's transcript, already aligned by step()."""
        tid, contig, T = self._where(q)
        row = _transcript_row(q, tid, self.done[q.transcript_id], T, self.genome, contig,
                              self.proteins, self.protein_map,
                              allow_internal=self.allow_internal_recovery)
        row.update(zip(("n_placements", "n_placements_matching_cds", "n_placements_unchecked"),
                       _counts(self.placement_counts, q.transcript_id)))
        return row

    def step(self, q: Query) -> tuple[dict | None, dict | None, str, list]:
        genome, transcripts, done = self.genome, self.transcripts, self.done
        proteins, protein_map, alignments = self.proteins, self.protein_map, self.alignments
        scoring, sources, max_positions = self.scoring, self.sources, self.max_positions
        tid, contig, T = self._where(q)
        tx_row = None
        diff_rows: list = []
        if q.transcript_id not in done:
            tx = self._precomputed.pop(q.transcript_id, None)
            if tx is None:
                if contig is None:
                    tx = TxAlignment("contig_not_in_genome", source="NA")
                elif not T:
                    tx = TxAlignment("no_transcript", source="NA")
                elif not q.rows:
                    tx = TxAlignment("unalignable", source="NA")
                elif not q.exons:
                    raise ValueError(f"{q.transcript_id}: no exon structure; the transcript "
                                     "checks need the run's isoform_structure.tsv")
                else:
                    aln = None
                    if alignments is not None:
                        aln = pick_alignment(q, alignments.get(tid) or alignments.get(
                            base_transcript_id(tid)), genome, contig)
                    try:
                        tx = align_transcript(q, genome, contig, T, aln, scoring)
                    except (IndexError, ValueError):
                        tx = TxAlignment("unalignable", source="NA")
                    if proteins is not None:
                        check_numbering(q, tx, T, proteins.get(
                            (protein_map or {}).get(q.protein_id, q.protein_id)), _table(q, contig))
                        if tx.numbering_ok is False and tx.protein_start is not None \
                                and (tx.source == "file" or self.allow_internal_recovery):
                            tx.t2g = _mrna_to_genome(q, genome, contig, tx, T)
            done[q.transcript_id] = tx
            if sources is not None:
                sources[tx.source] += 1
            frame = _protein_frame(q, tx, proteins.get((protein_map or {}).get(
                q.protein_id, q.protein_id)) if proteins is not None else None,
                allow_internal=self.allow_internal_recovery)
            for d in tx.differences:
                diff_rows.append(_reframe_row(d, frame) if frame else d)
            tx.differences = []
            tx_row = self.row(q)
            if self.statuses is not None:
                self.statuses[q.transcript_id] = tx_row["genome_vs_mrna"]
        tx = done[q.transcript_id]

        if q.aa_start is None:
            return tx_row, None, None, diff_rows
        base = {"input_id": q.input_id, "protein_id": q.protein_id,
                "transcript_id": q.transcript_id, "chrom": q.chrom, "strand": q.strand,
                "aa_start": q.aa_start, "aa_end": q.aa_end}
        ref = (proteins.get((protein_map or {}).get(q.protein_id, q.protein_id))
               if proteins is not None else None)
        if tx.status not in ("identical", "aligned"):
            original = _original_blocks(q)
            why = "internal_unaligned" if tx.status == "unalignable" else tx.status
            vs = NOT_COMPARED if ref is not None else "NA"
            return tx_row, {
                **base, "coordinate_status": "no_coordinates",
                "validate_completeness": "unmapped",
                "validate_incomplete_reason": why,
                "original_blocks": "NA" if q.recovered else _fmt_blocks(original),
                "corrected_genomic_start": "NA", "corrected_genomic_end": "NA",
                "corrected_blocks": "NA", "corrected_vs_protein": vs,
                "substituted_nt": "NA",
                "absent_in_genome_nt": "NA", "ambiguous_repeat": "NA",
                "mrna_vs_genome_aa_changes": "NA",
                "unresolved_aa_positions": _ranges(range(q.aa_start, q.aa_end + 1))}, \
                None, diff_rows
        if q.recovered:
            r = recover_domain(q, tx, T, contig, ref, genome,
                               allow_internal=self.allow_internal_recovery)
        else:
            r = adjust_domain(q, tx, T, contig, ref, genome)
        cb = r["corrected_blocks"]
        adj = {
            **base, "coordinate_status": r["coordinate_status"],
            "validate_completeness": r["completeness"],
            "validate_incomplete_reason": r["incomplete_reason"],
            "original_blocks": "NA" if q.recovered else _fmt_blocks(r["original_blocks"]),
            "corrected_genomic_start": cb[0][0] if cb else "NA",
            "corrected_genomic_end": cb[-1][1] if cb else "NA",
            "corrected_blocks": _fmt_blocks(cb), "corrected_vs_protein": r["vs_protein"],
            "substituted_nt": r["genome_nt_diffs"],
            "absent_in_genome_nt": r["absent_in_genome_nt"],
            "ambiguous_repeat": str(r["ambiguous_repeat"]).lower()
            if isinstance(r["ambiguous_repeat"], bool) else r["ambiguous_repeat"],
            "mrna_vs_genome_aa_changes": _fmt_diffs(r["aa_changes"], max_positions),
            "unresolved_aa_positions": _ranges(r["unresolved"])}
        line = _bed12(q, r["corrected_blocks"], _bed_rgb(r["coordinate_status"],
                                                         r["vs_protein"]))
        return tx_row, adj, line, diff_rows


def check_transcripts(queries: list[Query], genome: Genome, transcripts: dict[str, str],
                      tx_map: dict[str, str] | None,
                      proteins: dict[str, str] | None, protein_map: dict[str, str] | None,
                      max_positions: int, tx_rows=None, dom_rows=None, bed=None,
                      diff_rows=None, alignments: dict[str, list[Alignment]] | None = None,
                      scoring=None, sources: Counter | None = None,
                      placement_counts: dict[str, tuple[int, int, int]] | None = None,
                      statuses: dict[str, str] | None = None):
    """TranscriptCheck over `queries`: transcript rows (TRANSCRIPT_HEADER),
    adjusted rows (ADJUSTED_HEADER), BED12 lines and difference rows,
    appended to the given sinks (lists by default)."""
    tx_rows = [] if tx_rows is None else tx_rows
    dom_rows = [] if dom_rows is None else dom_rows
    bed = [] if bed is None else bed
    diff_rows = [] if diff_rows is None else diff_rows
    chk = TranscriptCheck(genome, transcripts, tx_map, proteins, protein_map,
                          max_positions, alignments, scoring, sources, placement_counts, statuses)
    for q in queries:
        trow, adj, line, diffs = chk.step(q)
        for d in diffs:
            diff_rows.append(d)
        if trow is not None:
            tx_rows.append(_row(TRANSCRIPT_HEADER, trow))
        if adj is not None:
            dom_rows.append(_row(ADJUSTED_HEADER, adj))
        if line is not None:
            bed.append(line)
    return tx_rows, dom_rows, bed


def _original_blocks(q: Query) -> list[tuple[int, int]]:
    """map's coordinates of the domain, as blocks."""
    return _blocks([c for s, e in _domain_pieces(q.rows) for c in range(s, e + 1)])


def _bed12(q: Query, blocks: list[tuple[int, int]], rgb: str) -> str:
    if not blocks:
        return ""
    start, end = blocks[0][0] - 1, blocks[-1][1]
    sizes = ",".join(str(b - a + 1) for a, b in blocks)
    starts = ",".join(str(a - 1 - start) for a, _ in blocks)
    return "\t".join(map(str, [q.chrom, start, end, q.input_id, 0, q.strand,
                               start, end, rgb, len(blocks), sizes, starts]))


def _transcript_row(q: Query, tid: str, tx: TxAlignment, T: str,
                    genome: Genome, contig: str | None,
                    proteins: dict[str, str] | None,
                    protein_map: dict[str, str] | None,
                    allow_internal: bool = False) -> dict:
    """validation_transcripts.tsv columns of one transcript, but the
    n_placements* counts."""
    row = {"transcript_id": q.transcript_id, "protein_id": q.protein_id,
           "gene_name": q.gene_name, "chrom": q.chrom, "strand": q.strand,
           "fasta_transcript_id": tid}
    if tx.status not in ("identical", "aligned"):
        return {**row, "genome_vs_mrna": tx.status, "mrna_vs_protein": "NA",
                "alignment_source": tx.source,
                **{k: "NA" for k in ("cds_substituted_nt", "cds_indels",
                                     "cds_transcript_only_nt", "cds_genome_only_nt",
                                     "cds_unaligned_nt",
                                     "utr_events", "cds_ambiguous_repeat",
                                     "first_coordinate_shift_aa", "mrna_unaligned_terminal_nt")}}
    lead_ = _lead(q.cds_start_phase)
    ref_ = (proteins.get((protein_map or {}).get(q.protein_id, q.protein_id))
            if proteins is not None else None)
    frame = _protein_frame(q, tx, ref_, allow_internal=allow_internal)
    if frame:
        split = [(e, _frame_split(e.kind, e.t, e.n, frame)[0]) for e in tx.events]
        in_cds = [e for e, c in split if c > 0]
        in_utr = [e for e, c in split if c == 0]
        coding_nt = {id(e): c for e, c in split}
    else:
        split = [(e, _annotated_split(e, tx.cds_first, tx.cds_last, tx.cds_t, lead_)[0])
                 for e in tx.events]
        in_cds = [e for e, c in split if c > 0]
        in_utr = [e for e, c in split if c == 0]
        coding_nt = {id(e): c for e, c in split}
    cds_subs = sum(coding_nt[id(e)] for e in in_cds if e.kind == "sub")
    cds_indels = [e for e in in_cds if e.kind != "sub"]
    unaligned = _cds_unaligned(tx, T, frame)
    if cds_indels:
        status = "cds_indel"
    elif cds_subs:
        status = "cds_substitution"
    elif unaligned is None or unaligned:
        status = "cds_unaligned"
    elif not tx.events and tx.outside_nt <= 0:
        status = "identical"
    else:
        status = "utr_only"
    lead = _lead(q.cds_start_phase)
    first_shift = ((tx.first_moved + lead) // 3 + 1
                   if tx.first_moved is not None else "NA")
    vs_protein = "NA"
    if proteins is not None:
        ref = proteins.get((protein_map or {}).get(q.protein_id, q.protein_id))
        table = _table(q, contig)
        if ref is not None and tx.protein_encoded_at is not None:
            s = tx.protein_encoded_at
            sub = T[s:s + 3 * len(ref)]
            obs = _translate_cds(sub, 0, len(ref), table)
            vs_protein = compare(obs, ref, nt=sub).status
        elif ref is not None:
            if tx.cds_unaligned_nt and tx.cds_t >= 0:
                coding = T[tx.cds_t:tx.cds_t + 3 * len(ref) - lead]
            elif tx.cds_bases is not None:
                coding = "".join(T[t] if t >= 0 else "N" for _, t, _ in tx.cds_bases)
            else:
                coding = _cds_bases(genome, contig, q.strand, _protein_pieces(q.rows))
            obs = _translate_cds(coding, lead, len(ref), table)
            vs_protein = compare(obs, ref, nt="N" * lead + coding).status
    return {**row, "genome_vs_mrna": status, "mrna_vs_protein": vs_protein,
            "alignment_source": tx.source,
            "cds_substituted_nt": cds_subs, "cds_indels": len(cds_indels),
            "cds_transcript_only_nt": sum(coding_nt[id(e)] for e in cds_indels if e.kind == "ins"),
            "cds_genome_only_nt": sum(e.n for e in cds_indels if e.kind == "del"),
            "cds_unaligned_nt": "NA" if unaligned is None else unaligned,
            "utr_events": len(in_utr),
            "cds_ambiguous_repeat": str(any(e.ambiguous for e in in_cds)).lower(),
            "first_coordinate_shift_aa": first_shift,
            "mrna_unaligned_terminal_nt": "NA" if tx.outside_nt < 0 else tx.outside_nt}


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

# Rows of the separate checks (check_proteins, check_transcripts), merged by
# check_queries into the written tables below.
PROTEIN_HEADER = [
    "protein_id", "transcript_id", "gene_name", "chrom", "strand", "fasta_protein_id",
    "genome_vs_protein", "protein_length_aa", "translated_length_aa", "n_residue_diffs",
    "diff_window_start", "diff_window_end", "diff_positions", "notes",
    "n_placements", "n_placements_matching_protein", "n_placements_unchecked",
]
DOMAIN_HEADER = [
    "input_id", "protein_id", "transcript_id", "aa_start", "aa_end", "map_vs_protein",
    "n_residue_diffs", "diff_positions", "notes",
]
TRANSCRIPT_HEADER = [
    "transcript_id", "protein_id", "gene_name", "chrom", "strand", "fasta_transcript_id",
    "genome_vs_mrna", "mrna_vs_protein", "alignment_source",
    "cds_substituted_nt", "cds_indels", "cds_transcript_only_nt", "cds_genome_only_nt",
    "cds_unaligned_nt", "utr_events", "cds_ambiguous_repeat", "first_coordinate_shift_aa",
    "mrna_unaligned_terminal_nt", "n_placements", "n_placements_matching_cds", "n_placements_unchecked",
]
DIFFERENCE_HEADER = [
    "transcript_id", "gene_name", "chrom", "strand", "region", "kind", "genomic_start",
    "genomic_end", "genome_allele", "transcript_allele", "transcript_position", "residue",
    "ambiguous_repeat", "equivalent_start", "equivalent_end",
]
ADJUSTED_HEADER = [
    "input_id", "protein_id", "transcript_id", "chrom", "strand", "aa_start", "aa_end",
    "coordinate_status", "validate_completeness", "validate_incomplete_reason",
    "original_blocks", "corrected_genomic_start", "corrected_genomic_end", "corrected_blocks",
    "corrected_vs_protein",
    "substituted_nt", "absent_in_genome_nt", "ambiguous_repeat",
    "mrna_vs_genome_aa_changes", "unresolved_aa_positions",
]


# The written tables. validation_summary.tsv: one row per query with a range
# (the domain rows of --proteins and of --transcripts / --alignments);
# validation_transcripts.tsv: one row per placed transcript (the protein and
# transcript rows). Every column is always present: NA when the input that
# gives it was not passed. The placements tables have the same columns
# (validation_transcripts_placements.tsv adds placement_of).
SUMMARY_HEADER = [
    "input_id", "protein_id", "transcript_id", "chrom", "strand", "aa_start", "aa_end",
    "original_blocks",
    "map_vs_protein", "map_n_residue_diffs", "map_diff_positions", "map_notes",
    "coordinate_status", "validate_completeness", "validate_incomplete_reason",
    "corrected_genomic_start", "corrected_genomic_end", "corrected_blocks",
    "corrected_vs_protein",
    "substituted_nt", "absent_in_genome_nt", "ambiguous_repeat",
    "mrna_vs_genome_aa_changes", "unresolved_aa_positions",
]
VALIDATION_TRANSCRIPT_HEADER = [
    "transcript_id", "protein_id", "gene_name", "chrom", "strand",
    "fasta_transcript_id", "fasta_protein_id",
    "genome_vs_protein", "protein_length_aa", "translated_length_aa", "n_residue_diffs",
    "diff_window_start", "diff_window_end", "diff_positions", "notes",
    "genome_vs_mrna", "mrna_vs_protein", "alignment_source",
    "cds_substituted_nt", "cds_indels", "cds_transcript_only_nt", "cds_genome_only_nt",
    "cds_unaligned_nt", "utr_events", "cds_ambiguous_repeat", "first_coordinate_shift_aa",
    "mrna_unaligned_terminal_nt",
    "n_placements", "n_placements_matching_protein", "n_placements_unchecked_protein",
    "n_placements_matching_cds", "n_placements_unchecked_cds",
]
PLACEMENT_TRANSCRIPT_HEADER = (VALIDATION_TRANSCRIPT_HEADER[:1] + ["placement_of"]
                          + VALIDATION_TRANSCRIPT_HEADER[1:])
# Columns of the domain rows of --proteins that take the map_ prefix in
# validation_summary.tsv.
MAP_COLUMNS = {"map_vs_protein": "map_vs_protein", "map_n_residue_diffs": "n_residue_diffs",
               "map_diff_positions": "diff_positions", "map_notes": "notes"}
# Columns of the protein and transcript rows that differ in name in
# validation_transcripts.tsv: the placement counts of each.
PROTEIN_PLACEMENT_COLUMNS = {"n_placements_matching_protein": "n_placements_matching_protein",
                             "n_placements_unchecked_protein": "n_placements_unchecked"}
TRANSCRIPT_PLACEMENT_COLUMNS = {"n_placements_matching_cds": "n_placements_matching_cds",
                                "n_placements_unchecked_cds": "n_placements_unchecked"}


def _row(header: list[str], values: dict) -> list:
    """A table row in header order; every column must be given."""
    return [values[h] for h in header]


def _named(header: list[str], row: list) -> dict:
    """A row written with `header`, read back by column name."""
    return dict(zip(header, row))


def _summary_row(q: Query, drow: dict | None, adj: dict | None) -> dict:
    """validation_summary.tsv row of a query: its --proteins domain row and
    its --transcripts adjusted row, NA where one is missing."""
    row = {"input_id": q.input_id, "protein_id": q.protein_id,
           "transcript_id": q.transcript_id, "chrom": q.chrom, "strand": q.strand,
           "aa_start": q.aa_start, "aa_end": q.aa_end}
    if adj is not None:
        row.update((h, adj[h]) for h in SUMMARY_HEADER if h in adj)
    else:
        row.update(dict.fromkeys(SUMMARY_HEADER[8:], "NA"))
        if q.recovered:
            row["original_blocks"] = "NA"
        else:
            try:
                row["original_blocks"] = _fmt_blocks(_original_blocks(q))
            except (ValueError, IndexError):
                row["original_blocks"] = "NA"
    for h, k in MAP_COLUMNS.items():
        row[h] = drow[k] if drow is not None else "NA"
    return row


def _transcript_table_row(prow: dict | None, trow: dict | None) -> dict:
    """validation_transcripts.tsv row: the protein row and the transcript row
    of one placement, NA where one is missing."""
    first = prow if prow is not None else trow
    row = {h: first[h] for h in ("transcript_id", "protein_id", "gene_name", "chrom",
                                 "strand", "n_placements")}
    for part, cols in ((prow, PROTEIN_HEADER), (trow, TRANSCRIPT_HEADER)):
        for h in cols:
            if h in VALIDATION_TRANSCRIPT_HEADER and h not in row:
                row[h] = part[h] if part is not None else "NA"
    for part, cols in ((prow, PROTEIN_PLACEMENT_COLUMNS), (trow, TRANSCRIPT_PLACEMENT_COLUMNS)):
        for h, k in cols.items():
            row[h] = part[k] if part is not None else "NA"
    return row


def check_queries(queries: list[Query], pcheck: ProteinCheck | None,
                  tcheck: TranscriptCheck | None, tx_rows, summary_rows,
                  bed=None, diff_rows=None) -> None:
    """One pass over the queries, in order: the --proteins and the
    --transcripts checks of each query, merged and appended to the sinks as
    they are produced (nothing is held but the per-transcript caches of the
    checks).

    tx_rows (VALIDATION_TRANSCRIPT_HEADER): one row per placement, with the
    first query of each (protein_id, transcript_id) the checks see.
    summary_rows (SUMMARY_HEADER): one row per query with a range, in input
    order; input_id is a label and may repeat (the row is identified by
    input_id, protein_id, transcript_id, aa_start, aa_end and its order).
    bed, diff_rows: as check_transcripts."""
    for q in queries:
        prow = drow = trow = adj = line = None
        diffs: list = []
        if pcheck is not None:
            prow, drow = pcheck.step(q)
        if tcheck is not None:
            trow, adj, line, diffs = tcheck.step(q)
            if prow is not None and trow is None:
                # A transcript already written with another protein id.
                trow = tcheck.row(q)
        if diff_rows is not None:
            for d in diffs:
                diff_rows.append(d)
        if prow is not None or trow is not None:
            tx_rows.append(_row(VALIDATION_TRANSCRIPT_HEADER, _transcript_table_row(prow, trow)))
        if drow is not None or adj is not None:
            summary_rows.append(_row(SUMMARY_HEADER, _summary_row(q, drow, adj)))
        if line is not None and bed is not None:
            bed.append(line)


@dataclass
class PlacementChecks:
    placements: dict[str, list[tuple[str, str, str]]]   # find_placements
    where: dict[str, tuple[str, str]] = field(default_factory=dict)  # placement: (contig, strand)
    protein: dict[str, str] = field(default_factory=dict)   # placement: --proteins status
    transcript: dict[str, dict] = field(default_factory=dict)       # placement: transcript row
    rows: dict[str, dict] = field(default_factory=dict)  # placement: validation_transcripts row


def list_placements(queries: list[Query], annotation: str
                    ) -> dict[str, list[tuple[str, str, str]]] | None:
    """find_placements over the run's annotation; None if it cannot be read."""
    try:
        return find_placements(queries, annotation_transcripts(annotation))
    except (OSError, ValueError, struct.error) as exc:
        warn(f"cannot list the transcripts of {annotation} ({exc}); placements not checked")
        return None


def check_placements(queries: list[Query], found: dict[str, list[tuple[str, str, str]]],
                     annotation: str, out_dir: str, genome: Genome,
                     proteins: dict[str, str] | None, protein_map: dict[str, str] | None,
                     transcripts: dict[str, str] | None, tx_map: dict[str, str] | None,
                     alignments, scoring, max_positions: int,
                     recover: bool = False, summary_rows=None,
                     threads: int = 1,
                     allow_internal_recovery: bool = False) -> PlacementChecks | None:
    """Map the queries of the run's transcripts onto each of their other
    placements (list_placements) and check them as the run's own placements
    are checked."""
    res = PlacementChecks(found)
    if not res.placements:
        return res
    cq = map_placements(queries, res.placements, annotation, out_dir, threads=threads)
    if cq is None:
        return None
    rec: list[Query] = []
    if recover:
        rec = recover_beyond_length(
            os.path.join(out_dir, WORK_DIR, PLACEMENTS_WORK), cq, annotation, out_dir,
            "recover_placements_structure", " (other placements)",
            {c: raw for cs in res.placements.values() for c, _, raw in cs},
            threads=threads)
    res.where = {q.transcript_id: (q.chrom, q.strand) for q in cq + rec}
    owner = {c: t for t, cs in res.placements.items() for c, _, _ in cs}
    run_pid = {q.transcript_id: q.protein_id for q in queries}
    pmap = dict(protein_map or {})
    for q in cq + rec:
        pid = run_pid.get(owner.get(q.transcript_id, ""))
        if pid and q.protein_id != pid:
            pmap.setdefault(q.protein_id, pmap.get(pid, pid))
    protein_map = pmap or None
    pcheck = (ProteinCheck(genome, proteins, protein_map, max_positions)
              if proteins is not None else None)
    tcheck = None
    if transcripts is not None:
        cmap = dict(tx_map) if tx_map else None
        if cmap:                      # a placement has the FASTA id of its run transcript
            for t, cs in res.placements.items():
                for c, _, _ in cs:
                    if t in tx_map:
                        cmap.setdefault(c, tx_map[t])
        tcheck = TranscriptCheck(genome, transcripts, cmap, proteins, protein_map,
                                 max_positions, alignments, scoring,
                                 allow_internal_recovery=allow_internal_recovery)
        if threads > 1:
            tcheck.precompute(cq + rec, threads)
    rows: list[list] = []
    check_queries(cq + rec, pcheck, tcheck, rows,
                  [] if summary_rows is None else summary_rows)
    res.rows = {r["transcript_id"]: r
                for r in (_named(VALIDATION_TRANSCRIPT_HEADER, x) for x in rows)}
    if proteins is not None:
        res.protein = {t: r["genome_vs_protein"] for t, r in res.rows.items()}
    if transcripts is not None:
        res.transcript = dict(res.rows)
    return res


# Placement statuses that say nothing about its sequence: it could not be
# mapped, aligned or read.
UNCHECKED_PLACEMENT = {
    "protein": {"not_mapped", "no_reference", "contig_not_in_genome", "unreadable_cds"},
    "transcript": {"not_mapped", "unalignable", "no_transcript", "contig_not_in_genome"},
}


def placement_counts(res: PlacementChecks, kind: str) -> dict[str, tuple[int, int, int]]:
    """{run transcript: (n_placements, matching, unchecked)}, counting the
    transcript's placements besides the queried one. matching: protein, the
    placement's annotated CDS translates to the protein (ok); transcript, the
    placement's CDS is the mRNA's: identical or utr_only (the whole reference CDS
    compared without a difference; cds_unaligned does not count). unchecked: the statuses of
    UNCHECKED_PLACEMENT. Run transcripts without other placements are absent
    (0, 0, 0)."""
    out = {}
    for t, cs in res.placements.items():
        match = unchecked = 0
        for c, _, _ in cs:
            if kind == "protein":
                status = res.protein.get(c, "not_mapped")
                ok = status == "ok"
            else:
                row = res.transcript.get(c)
                status = row["genome_vs_mrna"] if row else "not_mapped"
                # identical / utr_only: the whole reference CDS compared, no
                # difference in it (a placement cut inside the CDS, or with an
                # mRNA end that may be coding, is cds_unaligned)
                ok = status in ("identical", "utr_only")
            match += ok
            unchecked += status in UNCHECKED_PLACEMENT[kind]
        out[t] = (len(cs), match, unchecked)
    return out


def _counts(counts: dict[str, tuple[int, int, int]] | None, transcript: str) -> tuple:
    """The three placement columns of a run transcript: NA when placements
    were not checked, (0, 0, 0) when it has no other placement."""
    if counts is None:
        return ("NA", "NA", "NA")
    return counts.get(transcript, (0, 0, 0))


def placement_rows(res: PlacementChecks, queries: list[Query], with_tx: bool,
                   with_prot: bool) -> list[list]:
    """Rows of validation_transcripts_placements.tsv: each other placement of
    a run transcript (placement_of), as its own validation_transcripts row. A
    placement map does not place the queries on is not_mapped, with the
    run's protein and gene and the placement's contig from the annotation."""
    first: dict[str, Query] = {}
    for q in queries:
        first.setdefault(q.transcript_id, q)
    rows = []
    for t, cs in res.placements.items():
        q = first[t]
        for c, contig, _ in cs:
            row = res.rows.get(c)
            if row is None:
                row = dict.fromkeys(VALIDATION_TRANSCRIPT_HEADER, "NA")
                where = res.where.get(c, (contig, "NA"))
                row.update(transcript_id=c, protein_id=q.protein_id, gene_name=q.gene_name,
                           chrom=where[0], strand=where[1])
                if with_prot:
                    row["genome_vs_protein"] = "not_mapped"
                if with_tx:
                    row["genome_vs_mrna"] = "not_mapped"
            rows.append(_row(PLACEMENT_TRANSCRIPT_HEADER, {**row, "placement_of": t}))
    return rows


def report_placements(rows: list[list], queries: list[Query], tx_status: dict[str, str],
                      prot_status: dict[str, str], with_tx: bool) -> None:
    rows = [_named(PLACEMENT_TRANSCRIPT_HEADER, r) for r in rows]
    gene = {}
    for q in queries:
        gene.setdefault(q.transcript_id, q.gene_name)

    def differs(t):     # the run's placement: coding sequence not the genome's
        return (tx_status.get(t, "NA") in ("cds_substitution", "cds_indel")
                or prot_status.get(t, "NA") in ("substitution", "indel"))

    def matches(r):     # the other placement: coding sequence is the genome's
        return (r["genome_vs_mrna"] in ("identical", "utr_only") if with_tx
                else r["genome_vs_protein"] == "ok")

    print(f"[validate] placements: {len({r['placement_of'] for r in rows})} transcripts of the "
          f"run are also annotated on other contigs ({len(rows)} other placements)",
          file=sys.stderr)
    better: dict[tuple[str, str], list[str]] = {}
    for r in rows:
        if differs(r["placement_of"]) and matches(r):
            better.setdefault((gene[r["placement_of"]], r["placement_of"]), []).append(r["chrom"])
    if better:
        eg = "; ".join(f"{g} {t} -> {','.join(cs)}" for (g, t), cs in list(better.items())[:5])
        print(f"[validate] placements: {len(better)} differ from the genome where the run "
              f"placed them but have another placement that matches it: {eg}",
              file=sys.stderr)
    missing = sum(1 for r in rows if "contig_not_in_genome"
                  in (r["genome_vs_mrna"], r["genome_vs_protein"]))
    if missing:
        warn(f"{missing} other placements are on contigs missing from the genome FASTA; "
             "they are reported as contig_not_in_genome")


class TableSink:
    """Writes rows as they are produced and counts status columns, so a
    million-domain run never holds its tables in memory. A status column is
    one name or several; NA (a check that was not run) is not counted."""

    def __init__(self, path: str, header: list[str] | None,
                 status_col: str | tuple[str, ...] | None = None):
        self.path = path
        self._fh = open(path, "w", newline="")
        self._w = csv.writer(self._fh, delimiter="\t", lineterminator="\n")
        if header:
            self._w.writerow(header)
        cols = (status_col,) if isinstance(status_col, str) else (status_col or ())
        self._cols = [(c, header.index(c)) for c in cols]
        self.by_col: dict[str, Counter] = {c: Counter() for c in cols}

    @property
    def counts(self) -> Counter:
        """Counts of the (first) status column."""
        return self.by_col[self._cols[0][0]] if self._cols else Counter()

    def append(self, row) -> None:
        if not row:
            return
        if isinstance(row, str):          # pre-formatted line (BED)
            self._fh.write(row + "\n")
            return
        self._w.writerow(row)
        for c, i in self._cols:
            if row[i] != "NA":
                self.by_col[c][row[i]] += 1

    def close(self) -> None:
        self._fh.close()

    def tally(self, col: str | None = None) -> str:
        counts = self.by_col[col] if col else self.counts
        return ", ".join(f"{k} {v}" for k, v in counts.most_common())


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(
        prog="fastCDS validate",
        description="Check a `fastCDS map` run against the genome plus the "
                    "source proteins and/or transcripts; with transcripts, "
                    "also correct the coordinates.",
        epilog="Tables: validation_summary.tsv, one row per query with a range "
               "(input_id is a label and may repeat: a row is input_id, protein_id, "
               "transcript_id, aa_start, aa_end, in input order); "
               "validation_transcripts.tsv, one row per placed transcript "
               "(transcript_id, protein_id); validation_differences.tsv, one row per "
               "genome/mRNA difference; validation_summary.bed, the corrected blocks; "
               "validation_summary_placements.tsv and validation_transcripts_placements.tsv, "
               "the same columns for the other placements of the run's transcripts "
               "(placement_of: the run's transcript). Every column is always "
               "present: NA when the input that gives it was not passed (map_* and "
               "the protein columns need --proteins; the correction and mRNA columns "
               "--transcripts / --alignments). The map runs validate makes itself "
               "(structure, placements, recovered queries) are in validate_work/. "
               "genome_vs_protein (validation_transcripts: the annotated CDS read from "
               "the genome) and map_vs_protein (validation_summary: the genome at "
               "map's coordinates of the domain; map_n_residue_diffs, "
               "map_diff_positions and map_notes go with it): ok, substitution (same length, any "
               "number of differing residues), indel (the "
               "translation and the protein differ in length, whatever the cause: a "
               "protein-level descriptor, not the nucleotide indels of "
               "validation_transcripts (cds_indels) or validation_differences "
               "(transcript_insertion / transcript_deletion), which say where the mRNA "
               "and the genome differ; an mRNA indel need not change the length, and a "
               "length change need not come from one), "
               "beyond_reference, no_reference, contig_not_in_genome, unreadable_cds. "
               "genome_vs_mrna (validation_transcripts), for the reference CDS (the "
               "protein's CDS in the mRNA when --proteins verifies the numbering or "
               "the shifted numbering is renumbered; the annotated CDS otherwise): "
               "cds_indel / cds_substitution (a difference in the CDS, whatever the "
               "coverage), cds_unaligned (no difference in the CDS compared, but it "
               "could not be shown to be compared whole: cds_unaligned_nt > 0 or NA), "
               "utr_only (the whole CDS compared without a difference; outside it, "
               "differences or unaligned terminal mRNA bases that are known not to be "
               "coding), identical (everything evaluated aligned without a difference: "
               "the whole mRNA, poly(A) tail excluded, so "
               "mrna_unaligned_terminal_nt is 0), unalignable, "
               "no_transcript, contig_not_in_genome. cds_unaligned_nt: bases of the "
               "reference CDS the alignment does not compare. Two frames: with the "
               "protein's frame, its coding bases before the first / after the last "
               "aligned mRNA base, counted on the mRNA (part of mrna_unaligned_terminal_nt, "
               "the rest is UTR); in the annotated frame, annotated coding bases "
               "without an mRNA base that no genome-only event explains, counted on "
               "the genome. 0: the whole reference CDS compared. NA: the transcript "
               "could not be aligned or checked, or, in the annotated frame, an "
               "unaligned mRNA end may be coding (a 5' end, which can hold the "
               "start of the protein; a 3' end unless the annotated stop codon reads "
               "as a stop in the mRNA, in the frame of the annotated start, before "
               "it), so how much of the CDS is missing cannot be told; "
               "mrna_vs_protein: whether the mRNA encodes the protein. Where the mRNA "
               "encodes the whole protein in one frame (at the annotated start, or at "
               "the position the numbering check finds), its translation there is "
               "compared, whatever the annotated CDS (truncated, or numbering the "
               "residues differently), the alignment or its coverage: ok. Otherwise (a "
               "difference from the protein, or a programmed frameshift the annotated "
               "CDS models) the mRNA's annotated CDS is compared: the mRNA from the "
               "annotated start when part of the CDS is not aligned, else its bases "
               "along the annotated CDS. A truncated or shifted annotation shows in "
               "genome_vs_protein and coordinate_status, not here. "
               "first_coordinate_shift_aa: the first residue, numbered on "
               "the annotated CDS as map numbers the queries, from which a genome/mRNA "
               "difference moves the coordinates of the annotated codons away from "
               "map's: an mRNA-only insertion entering the CDS, a deleted (genome-only) "
               "coding base, a coding base the alignment leaves unplaced, or bases of an "
               "annotated gap the mRNA has. Only that effect: it never includes the "
               "renumbering. When the annotated CDS numbers the residues differently "
               "from the protein (renumbered through an --alignments record, or "
               "discarded), the coordinates validate outputs differ from map's from "
               "residue 1 whatever this column says (see coordinate_status), and the "
               "column still describes the annotated codons. It is the first residue "
               "that moves, not every later one: a later indel can bring the "
               "coordinates back to map's. In a repeat it can be one residue before the "
               "indel. NA: no difference moves an annotated codon (none in the CDS, "
               "or the GTF already models the indels), or the transcript was not "
               "aligned. validation_differences region and residue, and the cds_* "
               "counts and genome_vs_mrna (cds_indel / cds_substitution): where each "
               "difference lies in the mRNA relative to the protein's CDS there, when "
               "--proteins verifies the numbering (the mRNA encodes the protein from the "
               "annotated start) or the shifted numbering is renumbered (an --alignments "
               "record); otherwise relative to the annotated CDS. The stop codon is "
               "outside the CDS, as in the CDS lines of the GTF (a difference there is "
               "3'UTR). residue: the first coding residue the event touches, in the "
               "protein's numbering (that of the queries) when its frame is used. One row "
               "per event: an event with coding and UTR bases has region 5'UTR+CDS or "
               "CDS+3'UTR and counts only its coding nt (cds_transcript_only_nt, "
               "cds_substituted_nt), once in cds_indels and not in utr_events. mRNA bases "
               "before the first or after the last aligned base are not differences: "
               "mrna_unaligned_terminal_nt counts them, at the 5' and 3' ends: a soft or "
               "hard clip or a terminal insertion of the --alignments record, an mRNA end "
               "the annotated exons do not cover, or the end of the mRNA after the point "
               "where validate's own alignment stops before the end of the exons. "
               "Unaligned A bases at the 3' end (a poly(A) tail) are not counted; "
               "unaligned bases inside the alignment are insertions "
               "(validation_differences), not counted here. NA when the transcript was "
               "not aligned. Unlike "
               "cds_unaligned_nt (bases of the reference CDS not compared), it counts "
               "every unaligned terminal mRNA base, coding or not: with the protein's "
               "frame cds_unaligned_nt is part of it and the rest is UTR. "
               "Still in the annotated numbering, by "
               "definition: first_coordinate_shift_aa. "
               "fasta_protein_id / fasta_transcript_id: the ids looked up "
               "in the FASTA files. coordinate_status (validation_summary): unchanged "
               "(corrected_blocks = map's coordinates), adjusted (moved through the "
               "alignment), recovered (with --proteins and --alignments, or with "
               "--proteins, --transcripts and --allow-internal-recovery: a query map "
               "refused with domain_beyond_protein_length, placed through the alignment; "
               "original_blocks NA; with a verified "
               "numbering, residues past the annotated CDS are read in the mRNA through "
               "the alignment), no_coordinates (no requested base placed: the alignment "
               "places none, the transcript could not be aligned or checked, or, with "
               "--proteins, the annotated CDS numbers the residues differently from the "
               "protein, which the mRNA encodes elsewhere, and the domain cannot be "
               "renumbered; corrected_blocks and the columns measured on them are NA, "
               "original_blocks keeps map's coordinates). It says nothing else: "
               "corrected_vs_protein tells whether the genome there encodes the "
               "protein, substituted_nt whether the mRNA and the genome differ there, "
               "validate_completeness / validate_incomplete_reason whether bases are "
               "missing and why. BED colour: red, adjusted and corrected_vs_protein ok "
               "or substitution (or no --proteins); blue, recovered and ok or "
               "substitution; orange, corrected_vs_protein "
               "indel (sequence discrepancy) or not_compared (no "
               "comparison made); grey otherwise. "
               "Renumbering: with --proteins and an --alignments record, when the "
               "annotated CDS numbers the residues differently from the protein and "
               "the mRNA encodes the whole protein at exactly one position, each "
               "residue is read at its place in the mRNA from that position and takes "
               "the coordinates the record gives those bases; bases the record leaves "
               "unplaced count as absent (bam_unaligned). The usual statuses and "
               "validate_completeness apply; original_blocks keeps map's coordinates. By "
               "default only with alignment_source file: with several compatible positions, "
               "or validate's own alignment (no --alignments, or internal:<reason> when "
               "the file has no usable record), the domain is not renumbered unless "
               "--allow-internal-recovery is passed, since internal alignment can misplace "
               "low-identity ends, repeats and gaps. "
               "mrna_vs_genome_aa_changes: residues the genome encodes differently "
               "from the mRNA at the corrected coordinates (mRNA residue, position, "
               "genome residue; at most --max-positions); an X there comes from an "
               "ambiguous base (N) in a sequence. unresolved_aa_positions: residues "
               "with at least one base without a genomic coordinate (absent from the "
               "genome, left unplaced by the alignment, the missing bases of a partial "
               "first codon, past the annotated CDS or the mRNA, or no coordinate at "
               "all), as ranges (1965-1970), never truncated; NA when none. "
               "corrected_genomic_start / _end: first and last base of corrected_blocks; "
               "substituted_nt: domain bases where the mRNA and the genome differ. "
               "corrected_vs_protein (with --proteins): what the genome encodes at "
               "corrected_blocks against the protein: ok (every compared residue "
               "matches; on a partial domain, only the residues with all 3 bases "
               "placed are compared), substitution, indel (as for "
               "proteins), not_compared (no residue could be compared: no corrected "
               "coordinate, or every codon lacks a base or reads X), NA (no --proteins, "
               "or the protein is not in the file). It describes sequence agreement, "
               "not whether the coordinates are right: differing residues are usually "
               "mRNA/genome differences (mrna_vs_genome_aa_changes), and in tandem "
               "repeats a domain can translate correctly on another copy of the repeat "
               "unit. "
               "validate_completeness (validation_summary*.tsv): complete | partial | unmapped, the "
               "share of the requested bases with a coordinate in corrected_blocks, "
               "independent of status (ok/corrected do not imply complete); unmapped "
               "also when the annotated CDS numbers the residues differently from the "
               "--proteins sequence and the domain is not renumbered: validate then "
               "gives no reliable corrected coordinate, "
               "which does not mean the GTF lacks every position (map's are in "
               "original_blocks; any overlap with the right region is not checked "
               "residue by residue, so it is not reported as partial). "
               "validate_incomplete_reason, when not complete: gtf_incomplete (residues the "
               "annotated CDS does not number, or numbers differently and is not "
               "renumbered), bam_unaligned "
               "(bases the --alignments record leaves unplaced, including coding bases "
               "past the end of the record), internal_unaligned (bases validate's own "
               "alignment leaves unplaced, including coding bases after a difference it "
               "can neither re-anchor after nor align to the end with a score above 0; "
               "no event explains them, so they get no coordinate "
               "and their residues are in unresolved_aa_positions), no_transcript (the "
               "transcript is not in --transcripts / --alignments), "
               "contig_not_in_genome (its contig is not in --genome), unknown; for the "
               "recovered queries also no_reference (the protein is not in --proteins), "
               "requires_alignments (no usable --alignments record; validate's own "
               "alignment is not used to recover unless --allow-internal-recovery is "
               "passed) and beyond_protein (residues past the "
               "end of the protein: all, unmapped; or the tail of the range, unresolved, "
               "the rest placed); several are joined with '+'. "
               "alignment_source: file (an --alignments record), internal, or "
               "internal:<reason> when --alignments had no usable record "
               "(not_in_file, other_contig, no_overlap, sequence_differs, "
               "length_differs, exon_mismatch, low_coverage, not_colinear). "
               "n_placements (validation_transcripts): the placements of the "
               "transcript (patch, alt locus, PAR) besides the queried one; 0 when "
               "it has none, NA when placements were not checked (--no-placements, "
               "annotation unknown). n_placements_matching_protein: placements "
               "whose annotated CDS translates to the protein (ok). "
               "n_placements_matching_cds: placements whose CDS is the mRNA's: "
               "identical or utr_only, i.e. the whole reference CDS compared without "
               "a difference (a placement cut inside the CDS, or with an mRNA end "
               "that may be coding, is cds_unaligned and does not count). "
               "n_placements_unchecked_protein / n_placements_unchecked_cds: "
               "placements whose protein / mRNA could not be "
               "checked (not_mapped, no_reference, contig_not_in_genome, "
               "unreadable_cds / not_mapped, unalignable, no_transcript, "
               "contig_not_in_genome); matching + not matching + unchecked = n_placements. "
               "The protein columns are NA without --proteins, the cds ones without "
               "--transcripts / --alignments. Each other placement is a row of "
               "validation_transcripts_placements.tsv (not_mapped: map does not place the "
               "query on it); its domains are in validation_summary_placements.tsv.")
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
    p.add_argument("--alignments", nargs="+", metavar="BAM_OR_SAM",
                   help="Transcript-to-genome alignments to use instead of validate's "
                        "own, e.g. NCBI's RefSeq_transcripts_alignments/"
                        "*_knownrefseq_alns.bam and *_modelrefseq_alns.bam of the same "
                        "annotation release, or any spliced aligner's BAM/SAM "
                        "(minimap2 -ax splice --eqx). For each transcript the record on "
                        "the run's contig is used; transcripts without one are aligned "
                        "by validate. A space between exons shorter than 30 nt is aligned "
                        "with the exons (genome bases the mRNA may lack), unless the "
                        "record skips exactly that space with N: then it is an intron, "
                        "not a deletion. Without --transcripts, the mRNA sequences are "
                        "taken from the records.")
    p.add_argument("--align-scoring", default=",".join(map(str, SCORING)),
                   metavar="M,X,O,E",
                   help="validate's own alignment of a discordant stretch: match, "
                        "mismatch, gap open and gap extend scores "
                        "(default %(default)s).")
    p.add_argument("--id-map", help="TSV: run protein_id -> protein FASTA id.")
    p.add_argument("--transcript-id-map",
                   help="TSV: run transcript_id -> transcript FASTA id.")
    p.add_argument("--chrom-alias",
                   help="Contig name map: NCBI *_assembly_report.txt or two columns.")
    p.add_argument("--index", help="fastCDS index (or GTF) used for the run. Used to "
                                   "find the other placements of the run's "
                                   "transcripts (other contigs), to read the structure of recovered queries "
                                   "(those of transcripts with no accepted query), "
                                   "and to regenerate the transcript structure when the "
                                   "run has no isoform_structure.tsv. Default: the "
                                   "annotation recorded in the run's run_metadata.json, "
                                   "if it is still at that absolute path with the "
                                   "recorded size (a relative path without a size, from "
                                   "runs before 2.5.0, is not used). Its type is read "
                                   "from the file, not from its name.")
    p.add_argument("--gtf", help="Alternative to --index (a plain GTF).")
    p.add_argument("--recover-beyond-length", action="store_true", help=argparse.SUPPRESS)
    p.add_argument("--no-placements", action="store_true",
                   help="Do not check the other placements of the run's transcripts "
                        "(patches, alt loci, PAR). By default they are checked "
                        "when the run's annotation is known.")
    p.add_argument("--out-dir", help="Where to write the tables. Default: --results.")
    p.add_argument("--max-positions", type=int, default=20,
                   help="Differences listed per row (default 20).")
    p.add_argument("--threads", type=int, default=1,
                   help="Worker processes for transcript alignment and auxiliary "
                        "fastCDS map calls (default 1).")
    p.add_argument("--genetic-code", type=int, default=1,
                   help="NCBI genetic code ID for nuclear transcripts (default 1: Standard).")
    p.add_argument("--mito-genetic-code", type=int, default=2,
                   help="NCBI genetic code ID for mitochondrial contigs "
                        "(default 2: Vertebrate Mitochondrial).")
    p.add_argument("--mito-contig", action="append", default=[],
                   help="Additional contig name(s) that use --mito-genetic-code (repeatable).")
    p.add_argument("--allow-internal-recovery", action="store_true",
                   help="Allow recovering domain_beyond_protein_length queries and "
                        "renumbering shifted-start transcripts using validate's own "
                        "internal alignment when --alignments is not given (requires "
                        "a unique full-protein ORF match in the mRNA).")
    args = p.parse_args(argv)
    if not (args.proteins or args.transcripts or args.alignments):
        p.error("give --proteins and/or --transcripts / --alignments")
    if args.recover_beyond_length:
        p.error("--recover-beyond-length was removed in 2.5.0: recovery is automatic "
                "with --proteins and --alignments")
    if args.threads < 1:
        p.error("--threads must be >= 1")
    try:
        scoring = tuple(float(x) for x in args.align_scoring.split(","))
        if len(scoring) != 4:
            raise ValueError
    except ValueError:
        p.error("--align-scoring takes four numbers: match,mismatch,gap_open,gap_extend")
    try:
        nuc_table = get_codon_table(args.genetic_code)
        mito_table = get_codon_table(args.mito_genetic_code)
    except ValueError as exc:
        p.error(str(exc))

    global _ACTIVE_TABLE, _ACTIVE_MITO_TABLE, _EXTRA_MITO_CONTIGS
    prev_nuc, prev_mito, prev_extra = _ACTIVE_TABLE, _ACTIVE_MITO_TABLE, _EXTRA_MITO_CONTIGS
    _ACTIVE_TABLE = nuc_table
    _ACTIVE_MITO_TABLE = mito_table
    _EXTRA_MITO_CONTIGS = set(args.mito_contig or ())
    try:
        return _run_validate(args, p, scoring, argv)
    finally:
        _ACTIVE_TABLE = prev_nuc
        _ACTIVE_MITO_TABLE = prev_mito
        _EXTRA_MITO_CONTIGS = prev_extra


def _run_validate(args, p, scoring, argv) -> int:
    threads = args.threads
    allow_internal = bool(args.allow_internal_recovery)
    out_dir = args.out_dir or args.results
    os.makedirs(out_dir, exist_ok=True)
    if args.index and args.gtf:
        p.error("pass --index or --gtf, not both")
    ann, run_meta, notes = resolve_annotation(args.index or args.gtf, args.results)
    annotation = ann.path if ann else None
    for note in notes:
        if ann is not None:
            warn(note)
        else:
            print(f"[validate] the run's annotation is not known: {note}", file=sys.stderr)

    run_dir = args.results
    want_tx = bool(args.transcripts or args.alignments)
    seg = segment_file(run_dir, want_tx)
    structure_source = f"run:{os.path.basename(seg)}" if seg else None
    if seg is None or (want_tx and not seg.endswith(SEGMENT_FILES[0])):
        if annotation is None:
            need = SEGMENT_FILES[0] if want_tx else " or ".join(SEGMENT_FILES)
            why = f" ({notes[0]})" if notes else ""
            raise SystemExit(f"{run_dir} has no {need} and the run's annotation is not "
                             f"known{why}; pass --index (or --gtf) so the structure can be "
                             "regenerated")
        run_dir = regenerate_structure(args.results, annotation, out_dir, threads=threads)
        structure_source = f"{WORK_DIR}/structure"
    queries, has_utr = read_run(run_dir, want_tx)
    if want_tx and not has_utr:
        raise SystemExit(f"{run_dir}: no isoform_structure.tsv to align the transcripts to")
    recovery = recovery_state(args.proteins, args.alignments, args.results,
                              allow_internal=allow_internal, transcripts=args.transcripts)
    recovered: list[Query] = []
    if recovery["active"]:
        recovered = recover_beyond_length(args.results, queries, annotation, out_dir,
                                          counts=recovery, threads=threads)
    if not queries and not recovered:
        raise SystemExit("the run has no mapped queries to check")
    all_queries = queries + recovered

    aliases = read_chrom_aliases(args.chrom_alias) if args.chrom_alias else None
    genome = Genome(args.genome, aliases)
    check_contigs(all_queries, genome)
    print(f"[validate] {len(queries)} mapped queries, {len(genome.index)} contigs",
          file=sys.stderr)

    found = None
    if args.no_placements:
        pass
    elif annotation is None:
        print("[validate] placements: not checked (the run's annotation is not known; "
              "pass --index or --gtf)", file=sys.stderr)
    else:
        found = list_placements(all_queries, annotation)
    placement_ids = {c for cs in (found or {}).values() for c, _, _ in cs}

    proteins = protein_map = None
    if args.proteins:
        protein_map = read_id_map(args.id_map) if args.id_map else None
        needed = {(protein_map or {}).get(q.protein_id, q.protein_id) for q in all_queries}
        seqs, sample = read_fasta(args.proteins, needed)
        proteins = {k: v.rstrip("*") for k, v in seqs.items()}
        check_ids("protein", needed, set(proteins), sample, "--id-map")

    transcripts = tx_map = alignments = None
    if want_tx:
        tx_map = read_id_map(args.transcript_id_map) if args.transcript_id_map else None
        ids = {(tx_map or {}).get(q.transcript_id, q.transcript_id) for q in all_queries}
        wanted = ids | {base_transcript_id(i) for i in ids} | placement_ids
        transcripts, sample = {}, []
        if args.transcripts:
            transcripts, sample = read_fasta(args.transcripts, wanted)
            transcripts = {k: v.replace("U", "T") for k, v in transcripts.items()}
        alignments = None
        if args.alignments:
            alignments, from_records = read_alignments(
                args.alignments, wanted, transcripts if args.transcripts else None)
            for k, v in from_records.items():
                transcripts.setdefault(k, v)
            with_record = sum(resolve_transcript_id(i, alignments) in alignments for i in ids)
            print(f"[validate] alignments: {sum(map(len, alignments.values()))} records; "
                  f"{with_record} of {len(ids)} transcripts have one", file=sys.stderr)
            if not alignments:
                warn("no record of the --alignments files names a transcript of the run; "
                     "validate aligns them all itself")
            sample = sample or sorted(alignments)[:500]
        needed = {resolve_transcript_id(i, transcripts) for i in ids}
        label = "transcript" if args.transcripts else "transcript (from --alignments)"
        check_ids(label, needed, set(transcripts), sample, "--transcript-id-map")

    placement_checks = None
    placement_summary = None
    if found is not None:
        placement_summary = TableSink(os.path.join(out_dir, SUMMARY_PLACEMENTS_FILE),
                                      SUMMARY_HEADER, ("map_vs_protein", "coordinate_status"))
        placement_checks = check_placements(
            all_queries, found, annotation, out_dir, genome, proteins, protein_map,
            transcripts, tx_map, alignments, scoring, args.max_positions,
            recovery["active"], placement_summary,
            threads=threads, allow_internal_recovery=allow_internal)
        placement_summary.close()
        if placement_checks is None:
            os.remove(placement_summary.path)
    tx_status: dict[str, str] = {}
    prot_status: dict[str, str] = {}

    pcheck = tcheck = None
    sources: Counter = Counter()
    if args.proteins:
        pcheck = ProteinCheck(genome, proteins, protein_map, args.max_positions,
                              placement_counts(placement_checks, "protein")
                              if placement_checks is not None else None,
                              prot_status)
    if want_tx:
        tcheck = TranscriptCheck(genome, transcripts, tx_map, proteins, protein_map,
                                 args.max_positions, alignments, scoring, sources,
                                 placement_counts(placement_checks, "transcript")
                                 if placement_checks is not None else None, tx_status,
                                 allow_internal_recovery=allow_internal)
        if threads > 1:
            tcheck.precompute(all_queries, threads)
    trows = TableSink(os.path.join(out_dir, TRANSCRIPTS_FILE), VALIDATION_TRANSCRIPT_HEADER,
                      ("genome_vs_protein", "genome_vs_mrna"))
    srows = TableSink(os.path.join(out_dir, SUMMARY_FILE), SUMMARY_HEADER,
                      ("map_vs_protein", "coordinate_status"))
    bed = diffs = None
    if want_tx:
        bed = TableSink(os.path.join(out_dir, SUMMARY_BED), None)
        diffs = TableSink(os.path.join(out_dir, DIFFERENCES_FILE), DIFFERENCE_HEADER, "kind")
    check_queries(all_queries, pcheck, tcheck, trows, srows, bed, diffs)
    for sink in (trows, srows, bed, diffs):
        if sink is not None:
            sink.close()

    if args.proteins:
        pcounts = trows.by_col["genome_vs_protein"]
        print(f"[validate] proteins: {trows.tally('genome_vs_protein')}", file=sys.stderr)
        if srows.by_col["map_vs_protein"]:
            print(f"[validate] domains:  {srows.tally('map_vs_protein')}", file=sys.stderr)
        bad = sum(pcounts[s] for s in ("indel", "substitution"))
        check_share("proteins", bad, sum(pcounts.values()),
                    "check that the genome, GTF and proteins are the same "
                    "assembly and release")

    if want_tx:
        statuses = trows.by_col["genome_vs_mrna"]
        print(f"[validate] transcripts: {trows.tally('genome_vs_mrna')}", file=sys.stderr)
        if alignments is not None:
            print("[validate] alignment source: "
                  + ", ".join(f"{k} {v}" for k, v in sources.most_common()), file=sys.stderr)
        if srows.by_col["coordinate_status"]:
            print(f"[validate] domain coordinates: {srows.tally('coordinate_status')}",
                  file=sys.stderr)
        checked = sum(statuses[s] for s in ("identical", "utr_only", "cds_unaligned",
                                            "cds_substitution", "cds_indel"))
        check_share("transcripts", statuses["cds_indel"] + statuses["cds_substitution"]
                    + statuses["unalignable"], checked + statuses["unalignable"],
                    "check that the genome, GTF and transcripts match")
        refseq = sum(1 for t in transcripts if id_kind(t) == "RefSeq transcript")
        if checked >= 1000 and statuses["identical"] == checked and refseq > checked / 2:
            warn("every RefSeq transcript is identical to the genome. Real RefSeq "
                 "mRNAs differ in a few hundred cases; is the FASTA genome-derived "
                 "(*_rna_from_genomic.fna)?")

    if placement_checks is not None:
        rows = placement_rows(placement_checks, all_queries, want_tx, bool(args.proteins))
        sink = TableSink(os.path.join(out_dir, TRANSCRIPTS_PLACEMENTS_FILE),
                         PLACEMENT_TRANSCRIPT_HEADER)
        for r in rows:
            sink.append(r)
        sink.close()
        if rows:
            report_placements(rows, all_queries, tx_status, prot_status, want_tx)
        else:
            print("[validate] placements: no transcript of the run is annotated on "
                  "another contig", file=sys.stderr)

    write_validation_metadata(
        os.path.join(out_dir, METADATA_FILE), results=args.results, run_meta=run_meta,
        ann=ann, notes=notes, structure_source=structure_source, args=args,
        placements_checked=placement_checks is not None, n_queries=len(queries),
        n_recovered=len(recovered), recovery=recovery, out_dir=out_dir,
        cli=list(sys.argv[1:] if argv is None else argv))
    print(f"[validate] tables written to {out_dir}", file=sys.stderr)
    return 0


if __name__ != "__main__" and __name__ in sys.modules:
    import types as _types

    class _CallableValidateModule(_types.ModuleType):
        """Make ``fastCDS.validate`` usable both as the submodule
        (``import fastCDS.validate`` / ``from fastCDS import validate``)
        and as the Python API callable ``fastCDS.validate(...)``."""

        def __call__(self, *args, **kwargs):
            from ._validate_api import validate as _api_validate
            return _api_validate(*args, **kwargs)

    sys.modules[__name__].__class__ = _CallableValidateModule


if __name__ == "__main__":
    sys.exit(main())
