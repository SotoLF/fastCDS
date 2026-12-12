"""Python API wrapper around `fastCDS.validate` (CLI parity for notebooks & scripts).

Usage
-----
>>> import fastCDS as fc
>>> mapper = fc.Mapper("human.idx", threads=4)
>>> res = mapper.map_batch(queries, output="coding")
>>> val = mapper.validate(res, genome="GRCh38.fa", proteins="pep.fa.gz")
>>> val.transcripts.head()
>>> val.summary.head()

Or standalone on an existing CLI or Python `map` output directory:

>>> val = fc.validate("map_out/", genome="GRCh38.fa",
...                   proteins="pep.fa.gz", transcripts="rna.fna.gz",
...                   alignments="knownrefseq_alns.bam", index="human.idx")
"""
from __future__ import annotations

import contextlib
import io
import json
import os
import shutil
import tempfile
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Iterable

import pandas as pd

from ._result import MappingResult, _read_bed
from . import validate as _val_mod


_VAL_INT_COLS = {
    "aa_start", "aa_end",
    "protein_length_aa", "translated_length_aa",
    "n_residue_diffs", "map_n_residue_diffs",
    "first_coordinate_shift_aa",
    "cds_unaligned_nt", "mrna_unaligned_terminal_nt",
    "n_placements", "n_placements_matching_protein",
    "n_placements_unchecked_protein", "n_placements_matching_cds",
    "n_placements_unchecked_cds",
    "corrected_genomic_start", "corrected_genomic_end",
    "substituted_nt", "absent_in_genome_nt",
    "mrna_start", "mrna_end", "genome_start", "genome_end",
    "cds_nt_start", "cds_nt_end", "protein_aa_start", "protein_aa_end",
    "length_nt",
}


def _read_val_tsv(path: str) -> pd.DataFrame:
    if not os.path.exists(path) or os.path.getsize(path) == 0:
        return pd.DataFrame()
    df = pd.read_csv(
        path,
        sep="\t",
        comment="#",
        na_values=["NA"],
        keep_default_na=True,
        dtype=str,
        low_memory=False,
    )
    for col in df.columns:
        if col in _VAL_INT_COLS:
            df[col] = pd.to_numeric(df[col], errors="coerce").astype("Int64")
    return df


@dataclass
class ValidationResult:
    """In-memory representation of a `fastCDS validate` output directory."""

    summary: pd.DataFrame = field(default_factory=pd.DataFrame)
    transcripts: pd.DataFrame = field(default_factory=pd.DataFrame)
    differences: pd.DataFrame = field(default_factory=pd.DataFrame)
    summary_placements: pd.DataFrame = field(default_factory=pd.DataFrame)
    transcripts_placements: pd.DataFrame = field(default_factory=pd.DataFrame)
    summary_bed: pd.DataFrame = field(default_factory=pd.DataFrame)
    metadata: dict[str, Any] = field(default_factory=dict)
    out_dir: str | None = None

    @property
    def n_queries(self) -> int:
        return len(self.summary)

    @property
    def n_transcripts(self) -> int:
        return len(self.transcripts)

    @property
    def n_ok_proteins(self) -> int:
        if self.transcripts.empty or "genome_vs_protein" not in self.transcripts.columns:
            return 0
        return int((self.transcripts["genome_vs_protein"] == "ok").sum())

    @property
    def n_flagged_proteins(self) -> int:
        if self.transcripts.empty or "genome_vs_protein" not in self.transcripts.columns:
            return 0
        return int(self.transcripts["genome_vs_protein"].isin(["substitution", "indel"]).sum())

    @property
    def n_adjusted(self) -> int:
        if self.summary.empty or "coordinate_status" not in self.summary.columns:
            return 0
        return int((self.summary["coordinate_status"] == "adjusted").sum())

    @property
    def n_recovered(self) -> int:
        if self.summary.empty or "coordinate_status" not in self.summary.columns:
            return 0
        return int((self.summary["coordinate_status"] == "recovered").sum())

    def __repr__(self) -> str:
        parts = [
            f"queries={self.n_queries}",
            f"transcripts={self.n_transcripts}",
        ]
        if not self.transcripts.empty and "genome_vs_protein" in self.transcripts.columns:
            parts.append(f"ok_proteins={self.n_ok_proteins}")
            if self.n_flagged_proteins:
                parts.append(f"flagged_proteins={self.n_flagged_proteins}")
        if self.n_adjusted:
            parts.append(f"adjusted={self.n_adjusted}")
        if self.n_recovered:
            parts.append(f"recovered={self.n_recovered}")
        return f"ValidationResult({', '.join(parts)})"


def read_validation_dir(path: str | os.PathLike[str]) -> ValidationResult:
    """Read a `fastCDS validate` output directory into a ValidationResult."""
    d = os.fspath(path)
    j = lambda name: os.path.join(d, name)
    meta: dict[str, Any] = {}
    meta_path = j("validation_metadata.json")
    if os.path.exists(meta_path):
        with open(meta_path, encoding="utf-8") as fh:
            meta = json.load(fh)
    return ValidationResult(
        summary=_read_val_tsv(j("validation_summary.tsv")),
        transcripts=_read_val_tsv(j("validation_transcripts.tsv")),
        differences=_read_val_tsv(j("validation_differences.tsv")),
        summary_placements=_read_val_tsv(j("validation_summary_placements.tsv")),
        transcripts_placements=_read_val_tsv(j("validation_transcripts_placements.tsv")),
        summary_bed=_read_bed(j("validation_summary.bed"), ncols=12),
        metadata=meta,
        out_dir=d,
    )


def validate(
    results: MappingResult | str | os.PathLike[str],
    genome: str | os.PathLike[str],
    *,
    proteins: str | os.PathLike[str] | None = None,
    transcripts: str | os.PathLike[str] | None = None,
    alignments: str | os.PathLike[str] | Iterable[str | os.PathLike[str]] | None = None,
    index: str | os.PathLike[str] | None = None,
    gtf: str | os.PathLike[str] | None = None,
    id_map: str | os.PathLike[str] | None = None,
    transcript_id_map: str | os.PathLike[str] | None = None,
    chrom_alias: str | os.PathLike[str] | None = None,
    align_scoring: str | None = None,
    no_placements: bool = False,
    threads: int = 1,
    max_positions: int = 20,
    genetic_code: int = 1,
    mito_genetic_code: int = 2,
    mito_contig: str | Iterable[str] | None = None,
    allow_internal_recovery: bool = False,
    keep_outputs: bool | str | os.PathLike[str] = False,
    binary: str | os.PathLike[str] | None = None,
    verbose: bool = False,
) -> ValidationResult:
    """Validate and optionally correct fastCDS `map` coordinates.

    Parameters
    ----------
    results : MappingResult | str | PathLike
        Either a ``MappingResult`` from ``Mapper.map`` / ``map_batch`` or the
        path to an existing ``fastCDS map`` output directory.
    genome : str | PathLike
        Uncompressed genome FASTA (a ``.fai`` index is used if present).
    proteins : str | PathLike, optional
        Reference protein FASTA (plain or ``.gz``) for genome-vs-protein checks.
    transcripts : str | PathLike, optional
        Reference mRNA FASTA (plain or ``.gz``) for mRNA-vs-genome alignment.
    alignments : str | PathLike | iterable, optional
        One or more BAM/SAM files of transcript-to-genome alignments.
    index : str | PathLike, optional
        fastCDS ``.idx`` file (used for placement checks / structure regeneration).
    gtf : str | PathLike, optional
        Plain/gzipped GTF/GFF3 annotation (alternative to ``index``).
    no_placements : bool
        Skip checking alternative contig placements (patches / alt loci / PAR).
    threads : int
        Worker threads for parallel internal alignments.
    allow_internal_recovery : bool
        Allow recovering ``domain_beyond_protein_length`` queries via internal alignment.
    keep_outputs : bool | str | PathLike
        ``False`` (default): write to a temporary directory and clean up after reading.
        ``True``: keep the temporary output directory (see ``result.out_dir``).
        path: write outputs to this directory and keep them.
    binary : str | PathLike, optional
        Path to the compiled ``fastCDS`` binary (auto-discovered if omitted).
    verbose : bool
        If True, stream ``[validate]`` status lines to stderr.
    """
    from ._client import _discover_binary

    if not any([proteins, transcripts, alignments]):
        raise ValueError(
            "validate() requires at least one of proteins=, transcripts=, or alignments="
        )

    tmp_in: str | None = None
    if isinstance(results, MappingResult):
        if results.out_dir and os.path.isdir(results.out_dir):
            results_dir = results.out_dir
        else:
            tmp_in = tempfile.mkdtemp(prefix="p2g_val_in_")
            results.write(tmp_in)
            results_dir = tmp_in
    else:
        results_dir = os.fspath(results)
        if not os.path.isdir(results_dir):
            raise FileNotFoundError(f"Mapping results directory not found: {results_dir}")

    made_out = keep_outputs is False or keep_outputs is True
    if made_out:
        out_dir = tempfile.mkdtemp(prefix="p2g_val_out_")
    else:
        out_dir = os.fspath(keep_outputs)
        os.makedirs(out_dir, exist_ok=True)

    argv: list[str] = [
        "--results", results_dir,
        "--genome", os.fspath(genome),
        "--out-dir", out_dir,
        "--threads", str(int(threads)),
        "--max-positions", str(int(max_positions)),
        "--genetic-code", str(int(genetic_code)),
        "--mito-genetic-code", str(int(mito_genetic_code)),
    ]
    if proteins is not None:
        argv += ["--proteins", os.fspath(proteins)]
    if transcripts is not None:
        argv += ["--transcripts", os.fspath(transcripts)]
    if alignments is not None:
        if isinstance(alignments, (str, os.PathLike)):
            aln_list = [os.fspath(alignments)]
        else:
            aln_list = [os.fspath(a) for a in alignments]
        if aln_list:
            argv += ["--alignments", *aln_list]
    if index is not None:
        argv += ["--index", os.fspath(index)]
    if gtf is not None:
        argv += ["--gtf", os.fspath(gtf)]
    if id_map is not None:
        argv += ["--id-map", os.fspath(id_map)]
    if transcript_id_map is not None:
        argv += ["--transcript-id-map", os.fspath(transcript_id_map)]
    if chrom_alias is not None:
        argv += ["--chrom-alias", os.fspath(chrom_alias)]
    if align_scoring is not None:
        argv += ["--align-scoring", str(align_scoring)]
    if no_placements:
        argv += ["--no-placements"]
    if allow_internal_recovery:
        argv += ["--allow-internal-recovery"]
    if mito_contig is not None:
        contigs = [mito_contig] if isinstance(mito_contig, str) else list(mito_contig)
        for c in contigs:
            argv += ["--mito-contig", str(c)]

    prev_bin = os.environ.get("FASTCDS_BIN")
    resolved_bin = os.fspath(binary) if binary is not None else None
    if resolved_bin is None:
        try:
            resolved_bin = _discover_binary()
        except FileNotFoundError:
            resolved_bin = None

    ok = False
    err_buf = io.StringIO()
    try:
        if resolved_bin is not None:
            os.environ["FASTCDS_BIN"] = resolved_bin
        if verbose:
            rc = _val_mod.main(argv)
        else:
            with contextlib.redirect_stderr(err_buf):
                rc = _val_mod.main(argv)
        if rc not in (0, None):
            raise RuntimeError(f"fastCDS validate exited with code {rc}\n{err_buf.getvalue().strip()}")
        res = read_validation_dir(out_dir)
        if keep_outputs is False:
            res.out_dir = None
        ok = True
        return res
    except SystemExit as exc:
        code = exc.code
        if code in (0, None):
            res = read_validation_dir(out_dir)
            if keep_outputs is False:
                res.out_dir = None
            ok = True
            return res
        msg = str(code) if not isinstance(code, int) else f"exit code {code}"
        captured = err_buf.getvalue().strip()
        detail = f"{msg}\n{captured}".strip() if captured else msg
        raise RuntimeError(f"fastCDS validate failed: {detail}") from None
    finally:
        if prev_bin is None:
            os.environ.pop("FASTCDS_BIN", None)
        else:
            os.environ["FASTCDS_BIN"] = prev_bin
        if tmp_in is not None:
            shutil.rmtree(tmp_in, ignore_errors=True)
        if made_out and (keep_outputs is False or not ok):
            shutil.rmtree(out_dir, ignore_errors=True)
