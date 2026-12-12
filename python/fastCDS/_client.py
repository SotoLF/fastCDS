"""Thin client around the fastCDS C++ binary.

The binary remains the source of truth for all mapping logic. This module
just:

  1. assembles a BED file from Python-side queries,
  2. invokes the binary with the right flags,
  3. reads the produced TSV / BED / BED12 files back into pandas DataFrames.

By design, nothing is reimplemented in Python — if you change the C++ behavior,
the Python wrapper picks it up automatically because it only ever reads the
files the binary writes.

Binary discovery order (so `Mapper(index=...)` "just works"):

  1. The `binary=` constructor argument, if given.
  2. The `FASTCDS_BIN` env var.
  3. `<repo>/build/fastCDS`, relative to this file (development).
  4. The `bin/fastCDS` shell wrapper, relative to this file.
  5. PATH lookup of `fastCDS-core`, then `fastCDS`.

If none of the above resolves to an executable file, a clear FileNotFoundError
is raised with the discovery chain that was tried.
"""

from __future__ import annotations

import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any, Iterable

import pandas as pd

from ._result import MappingResult, read_results_dir


_VALID_OUTPUTS = {"coding", "introns", "span", "isoform", "all"}


def _discover_binary() -> str:
    """Find the C++ binary (shared logic in ``fastCDS._binary``)."""
    from ._binary import find_binary
    return find_binary()


def build_index(gtf, out=None, *, binary: str | None = None,
                force: bool = False) -> Path:
    """Build a binary index from a local GTF — Python mirror of ``fastCDS index``.

    Parameters
    ----------
    gtf : str | os.PathLike
        Path to the (uncompressed) GTF file to index.
    out : str | os.PathLike | None
        Output ``.idx`` path. Defaults to ``<gtf>`` with a ``.idx`` suffix.
    binary : str | None
        Path to the fastCDS binary. Auto-discovered if omitted.
    force : bool
        Rebuild even if ``out`` already exists. Default False (cached).

    Returns
    -------
    Path : path to the built (or cached) index.

    Examples
    --------
    >>> import fastCDS as fc
    >>> idx = fc.build_index("combined.gtf", out="human.idx")
    """
    gtf = Path(gtf)
    if not gtf.exists():
        raise FileNotFoundError(f"GTF not found: {gtf}")
    out = Path(out) if out else gtf.with_suffix(".idx")
    if out.exists() and not force:
        return out
    binary = binary or _discover_binary()
    proc = subprocess.run(
        [binary, "index", "--gtf", str(gtf), "--out", str(out)],
        stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
    )
    if proc.returncode != 0:
        raise RuntimeError(
            f"`fastCDS index` exited {proc.returncode}\n{proc.stderr}")
    return out


def _nan_to_none(x: Any) -> Any:
    """Treat pandas NaN as missing. When a DataFrame is converted via
    ``to_dict(orient="records")``, absent values surface as float NaN — which
    is truthy in Python and does not equal None, so the rest of this module
    would otherwise mis-handle it (silently stringifying "nan" as an id, or
    blowing up in ``int(NaN)``)."""
    if x is None or (isinstance(x, float) and x != x):
        return None
    try:                       # pd.NA / NaT (nullable columns)
        import pandas as _pd
        if x is _pd.NA or x is _pd.NaT:
            return None
    except Exception:
        pass
    return x


# Largest aa coordinate the binary accepts (3 x end must fit 32 bits); larger
# values are refused there as invalid_aa_range.
_MAX_AA = 0xFFFFFFFF // 3


def _aa_value(v: Any, name: str, q: dict[str, Any]) -> int:
    """A query coordinate as a whole number >= 0, or ValueError. Accepts ints
    (numpy too), integral floats (an int column with NaN becomes float) and
    digit strings; rejects booleans, fractions, negatives, other text and
    values too large for the binary."""
    import numbers
    if isinstance(v, bool) or (hasattr(v, "dtype") and getattr(v.dtype, "kind", "") == "b"):
        raise ValueError(f"{name} must be a whole number, not a boolean: {q!r}")
    if isinstance(v, str):
        if not v.strip().isdigit():
            raise ValueError(f"{name} must be a whole number >= 0, got {v!r}: {q!r}")
        x = int(v.strip())
    elif isinstance(v, numbers.Integral):
        x = int(v)
    elif isinstance(v, numbers.Real) and float(v).is_integer():
        x = int(v)
    else:
        raise ValueError(f"{name} must be a whole number >= 0, got {v!r}: {q!r}")
    if x < 0:
        raise ValueError(f"{name} must be >= 0, got {x}: {q!r}")
    if x > _MAX_AA:
        raise ValueError(f"{name} is too large ({x} > {_MAX_AA}): {q!r}")
    return x


def _query_to_bed_row(q: dict[str, Any]) -> str:
    """Turn one query dict into a tab-separated BED line, or raise ValueError
    for an invalid query (the binary would refuse it as invalid_aa_range or
    could not read it back).

    Accepts both `protein_id` (the canonical name in our schema) and `id`
    (because users naturally type that). Either ENSP or ENST. Structure-only
    queries: no aa_start / aa_end, or both 0. Otherwise 1 <= aa_start <= aa_end.
    """
    pid = (_nan_to_none(q.get("protein_id"))
           or _nan_to_none(q.get("id"))
           or _nan_to_none(q.get("transcript_id")))
    if not pid:
        raise ValueError(
            f"query is missing protein_id / id / transcript_id: {q!r}")
    pid = str(pid)
    if any(c.isspace() for c in pid):
        raise ValueError(f"protein / transcript id contains whitespace: {pid!r}")
    aa_start = _nan_to_none(q.get("aa_start"))
    aa_end = _nan_to_none(q.get("aa_end"))
    domain_id = _nan_to_none(q.get("domain_id"))

    if (aa_start is None) != (aa_end is None):
        # one omitted and the other 0 is the structure only, as before
        given = aa_start if aa_end is None else aa_end
        if _aa_value(given, "aa_start" if aa_end is None else "aa_end", q) != 0:
            raise ValueError(
                f"either both aa_start and aa_end must be set, or neither: {q!r}")
        aa_start = aa_end = None
    s = e = 0
    if aa_start is not None:
        s, e = _aa_value(aa_start, "aa_start", q), _aa_value(aa_end, "aa_end", q)
        if (s == 0) != (e == 0):
            raise ValueError(
                f"aa_start and aa_end must both be >= 1 (or both 0 for the structure only): {q!r}")
        if s > e:
            raise ValueError(f"aa_start > aa_end: {q!r}")

    parts = [pid, str(s), str(e)]
    # Always 3 numeric columns when a domain_id is present. The line is
    # tab-separated, so spaces inside the domain_id are kept; tabs and line
    # breaks would split the row.
    if domain_id is not None and str(domain_id).strip():
        domain_id = str(domain_id)
        if any(c in domain_id for c in "\t\n\r"):
            raise ValueError(f"domain_id contains a tab or line break: {domain_id!r}")
        parts.append(domain_id.strip())
    return "\t".join(parts)


class Mapper:
    """Repeatedly map domain queries against a fastCDS index.

    The index file is reloaded by the C++ binary on every invocation, so
    repeated `.map()` calls each pay the index-load cost (~1.5 s on the
    human GENCODE index). Prefer `.map_batch()` when you have multiple
    queries.

    Parameters
    ----------
    index : str | os.PathLike
        Path to the binary index built with `fastCDS index`.
    binary : str | None
        Path to the C++ binary. Auto-discovered if omitted (see module
        docstring for the search order).
    threads : int
        Forwarded to `--threads N` for parallel batch mapping.
    batch_size : int
        Forwarded to `--batch-size N`. 0 (default) processes all queries
        at once with the lowest overhead and the highest peak RAM. A
        positive N streams results to disk in chunks of N queries, bounding
        peak memory at roughly O(N * per-query result size). Useful for
        million-query runs on memory-constrained machines.
    verbose : bool
        If True, the binary's stderr is streamed to this process's stderr;
        otherwise it's captured and only surfaced on failure.
    """

    def __init__(self, index, binary=None, *, threads: int = 1,
                 batch_size: int = 0,
                 verbose: bool = False) -> None:
        self.index = os.fspath(index)
        if not os.path.exists(self.index):
            raise FileNotFoundError(f"Index file not found: {self.index}")
        self.binary = binary or _discover_binary()
        if not os.access(self.binary, os.X_OK):
            raise FileNotFoundError(
                f"Binary not executable: {self.binary}")
        self.threads = int(threads)
        if int(batch_size) < 0:
            raise ValueError(f"batch_size must be >= 0, got {batch_size!r}")
        self.batch_size = int(batch_size)
        self.verbose = bool(verbose)

    # ------------------------------------------------------------------ #
    # Public API
    # ------------------------------------------------------------------ #
    def map(self, protein_id: str,
            aa_start: int | None = None,
            aa_end: int | None = None,
            domain_id: str | None = None,
            *, output: str = "all", bed12: bool = False,
            keep_outputs: str | bool = False) -> MappingResult:
        """Single-query convenience wrapper around `.map_batch`."""
        return self.map_batch([{
            "protein_id": protein_id,
            "aa_start": aa_start,
            "aa_end": aa_end,
            "domain_id": domain_id,
        }], output=output, bed12=bed12, keep_outputs=keep_outputs)

    def map_batch(self,
                  queries: Iterable[dict[str, Any]] | pd.DataFrame,
                  *, output: str = "all", bed12: bool = False,
                  keep_outputs: str | bool = False) -> MappingResult:
        """Map a batch of queries in a single binary invocation.

        Parameters
        ----------
        queries : iterable of dict | DataFrame
            Each query supports keys ``protein_id`` (or ``id`` / ``transcript_id``),
            ``aa_start``, ``aa_end``, ``domain_id``. A query without aa coordinates
            (or with both set to 0) is processed in no-domain / structure-only mode.
            Otherwise 1 <= aa_start <= aa_end (whole numbers); an invalid range, an
            id with whitespace or a domain_id with a tab / line break raises
            ValueError before the binary runs. A DataFrame is unpacked row-wise.
        output : {"coding","introns","span","isoform","all"}
            Forwarded to ``--output``. Default: ``all``.
        bed12 : bool
            ``--bed12``: also write ``domain_blocks.bed`` (``result.bed12``)
            with any ``output``; ``all`` always writes it. Default: False.
        keep_outputs : bool | str
            False (default) — write the binary's outputs to a tempdir,
                read them back, then clean up.
            True            — write to a tempdir and leave the files in place;
                the returned MappingResult's ``out_dir`` field points at it.
            str             — use the given path as the output directory
                (created if missing) and leave the files in place.
        """
        if output == "bed12":
            raise ValueError('output="bed12" was removed in 2.5.0; use bed12=True '
                             'with any output (e.g. output="span", bed12=True)')
        if output not in _VALID_OUTPUTS:
            raise ValueError(
                f"output must be one of {sorted(_VALID_OUTPUTS)}, got {output!r}")

        if isinstance(queries, pd.DataFrame):
            queries = queries.to_dict(orient="records")
        queries = list(queries)
        if not queries:
            raise ValueError("queries is empty")

        # Build the BED.
        bed_lines = [_query_to_bed_row(q) for q in queries]

        with tempfile.NamedTemporaryFile(
                "w", suffix=".bed", delete=False, prefix="p2g_query_") as bed_fh:
            bed_path = bed_fh.name
            bed_fh.write("# fastCDS batch query (auto-generated)\n")
            bed_fh.write("\n".join(bed_lines) + "\n")

        # Output dir. The binary runs and its files are read while the
        # directory is still ours; a directory this call created and does not
        # hand back (keep_outputs=False, or a failed run) is removed, whether
        # the run succeeded or not.
        made_here = keep_outputs is False or keep_outputs is True
        if made_here:
            out_dir = tempfile.mkdtemp(prefix="p2g_")
        else:
            out_dir = os.fspath(keep_outputs)
            os.makedirs(out_dir, exist_ok=True)
        ok = False
        try:
            self._run(bed_path=bed_path, out_dir=out_dir, output=output, bed12=bed12)
            result = read_results_dir(out_dir)
            if keep_outputs is False:
                # the directory is about to disappear: a stale path would mislead
                result.out_dir = None
            ok = True
            return result
        finally:
            try:
                os.unlink(bed_path)
            except OSError:
                pass
            if made_here and (keep_outputs is False or not ok):
                shutil.rmtree(out_dir, ignore_errors=True)

    def validate(self, results: MappingResult | str | os.PathLike[str],
                 genome: str | os.PathLike[str], **kwargs):
        """Validate a MappingResult or map output directory using this Mapper's
        index, binary, threads, and verbosity by default."""
        from ._validate_api import validate as _validate
        kwargs.setdefault("index", self.index)
        kwargs.setdefault("binary", self.binary)
        kwargs.setdefault("threads", self.threads)
        kwargs.setdefault("verbose", self.verbose)
        return _validate(results, genome, **kwargs)

    # ------------------------------------------------------------------ #
    # Internals
    # ------------------------------------------------------------------ #
    def _run(self, *, bed_path: str, out_dir: str, output: str,
             bed12: bool = False) -> None:
        cmd = [
            self.binary,
            "map",
            "--index", self.index,
            "--bed", bed_path,
            "--out-dir", out_dir,
            "--output", output,
        ]
        if bed12:
            cmd += ["--bed12"]
        if self.threads > 1:
            cmd += ["--threads", str(self.threads)]
        if self.batch_size > 0:
            cmd += ["--batch-size", str(self.batch_size)]
        if self.verbose:
            cmd += ["--verbose"]
        proc = subprocess.run(
            cmd,
            stdout=subprocess.PIPE,
            stderr=None if self.verbose else subprocess.PIPE,
            text=True,
        )
        if proc.returncode != 0:
            err = proc.stderr or "(stderr captured nowhere)"
            raise RuntimeError(
                f"fastCDS exited {proc.returncode}\n"
                f"command: {' '.join(cmd)}\n"
                f"stderr:\n{err}"
            )


def map_query(protein_id: str,
              aa_start: int | None = None,
              aa_end: int | None = None,
              domain_id: str | None = None,
              *, index, binary=None,
              output: str = "all", bed12: bool = False,
              keep_outputs: str | bool = False) -> MappingResult:
    """One-shot mapping without creating a Mapper instance yourself.

    Equivalent to ``Mapper(index=index, binary=binary).map(...)``.
    """
    return Mapper(index=index, binary=binary).map(
        protein_id, aa_start=aa_start, aa_end=aa_end, domain_id=domain_id,
        output=output, bed12=bed12, keep_outputs=keep_outputs)
