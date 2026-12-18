"""Download a ready-to-query fastCDS index (format v6) from Zenodo.

`fastCDS fetch <target>` pulls a pre-built binary index from our Zenodo
deposit — one sha256-verified HTTPS download, no GTF parse + build.

Targets follow an unambiguous `<species>_<assembly>_<source>` convention:

    fastCDS fetch list                              # table of all available indexes
    fastCDS fetch hsapiens_grch38_gencode49         # Homo sapiens, GRCh38, GENCODE v49
    fastCDS fetch hsapiens_grch38_refseq            # Homo sapiens, GRCh38.p14, NCBI RefSeq
    fastCDS fetch mmusculus_grcm39_gencodeM34       # Mus musculus, GRCm39, GENCODE vM34
    fastCDS fetch athaliana_tair10_ensembl62        # Arabidopsis thaliana, TAIR10, Ensembl Plants 62
    fastCDS fetch ecoli_k12_refseq                  # E. coli K-12 MG1655, ASM584v2, RefSeq

Short legacy aliases (`human`, `human-v115`, `mouse`, `mouse-vm25`, `yeast`)
remain accepted for backward compatibility.

`fetch` is *only* the "pull a pre-built index off Zenodo" path. To use any
other annotation — a different release, a non-model species, or a custom GTF/GFF3 —
download that annotation and build the index locally with `fastCDS index` (see
the "Building an index" wiki page); it is a one-time step taking a few seconds.

Indexes land in `~/.cache/fastCDS/` by default (override with `--out` or
`--cache-dir`). The final index path is printed on stdout so it pipes straight
into the mapper.
"""

from __future__ import annotations

import argparse
import os
import shutil
import sys
import urllib.request
from dataclasses import dataclass
from pathlib import Path


def _default_cache_dir() -> Path:
    xdg = os.environ.get("XDG_CACHE_HOME")
    base = Path(xdg) if xdg else Path.home() / ".cache"
    return base / "fastCDS"


# ------------------------------------------------------------------------ #
# Pre-built v6 indexes hosted on Zenodo — the only source `fetch` uses.
# A single HTTPS download of the compact v6 binary index; ready to use
# immediately with no GTF parse + build step.
#
# Published Zenodo deposit:
#   - Concept DOI: 10.5281/zenodo.25389413 (always resolves to latest version)
#   - Version 1:   record 25389414 (DOI 10.5281/zenodo.25389414) — all 11 v6 indexes
#
# The per-file sha256 checksums below are verified after download; a mismatch
# aborts with a pointer to `fastCDS index`.
# ------------------------------------------------------------------------ #

_ZENODO_BASE = "https://zenodo.org/records/25389414/files"
_ZENODO_CONCEPT_DOI = "10.5281/zenodo.25389413"


@dataclass(frozen=True)
class ZenodoIndex:
    filename: str
    sha256: str
    short_desc: str
    organism: str = ""
    assembly: str = ""
    source: str = ""
    size: str = ""

    @property
    def url(self) -> str:
        return f"{_ZENODO_BASE}/{self.filename}"

    @property
    def published(self) -> bool:
        return "<RECORD>" not in self.url


# Canonical targets: `<species>_<assembly>_<source>` (all format v6)
ZENODO_IDX: dict[str, ZenodoIndex] = {
    "hsapiens_grch38_gencode49": ZenodoIndex(
        "hsapiens_grch38_gencode49.idx",
        "df98c2fe70af228e9411e1d488927ad213be713f0d22a697bb8330b47808664f",
        "Homo sapiens (GRCh38, GENCODE v49, 130.7 MB) — default human",
        organism="Homo sapiens", assembly="GRCh38", source="GENCODE v49", size="130.7 MB",
    ),
    "hsapiens_grch38_ensembl115": ZenodoIndex(
        "hsapiens_grch38_ensembl115.idx",
        "fdbfa454ea4ff011cf7c36b3334607a4e1db68b2ac2c710a0a476e39d55fbcfb",
        "Homo sapiens (GRCh38, Ensembl 115, 129.1 MB) — Pfam atlas / Ensembl",
        organism="Homo sapiens", assembly="GRCh38", source="Ensembl 115", size="129.1 MB",
    ),
    "hsapiens_grch38_refseq": ZenodoIndex(
        "hsapiens_grch38_refseq.idx",
        "c7e2f7369d9519cfd1590f8ded761c03905e08d8a5652f4d162bfb7be53ff276",
        "Homo sapiens (GRCh38.p14, NCBI RefSeq RS_2025_08, 77.5 MB)",
        organism="Homo sapiens", assembly="GRCh38.p14", source="NCBI RefSeq", size="77.5 MB",
    ),
    "mmusculus_grcm39_gencodeM34": ZenodoIndex(
        "mmusculus_grcm39_gencodeM34.idx",
        "babe25ce8f0c209f19cfd23847213ceadc2dcdc7a6eee5d48b3488f1afe886e9",
        "Mus musculus (GRCm39, GENCODE vM34, 33.6 MB) — current mouse",
        organism="Mus musculus", assembly="GRCm39", source="GENCODE vM34", size="33.6 MB",
    ),
    "mmusculus_grcm38_gencodeM25": ZenodoIndex(
        "mmusculus_grcm38_gencodeM25.idx",
        "694ef48e3af6cd405a2475ea95725698fb5e88ff5a53894a4d2343395fa6e01e",
        "Mus musculus (GRCm38/mm10, GENCODE vM25, 33.1 MB)",
        organism="Mus musculus", assembly="GRCm38", source="GENCODE vM25", size="33.1 MB",
    ),
    "drerio_grcz11_ensembl115": ZenodoIndex(
        "drerio_grcz11_ensembl115.idx",
        "1e7968feb790b7f6984391bdc4f6a1d32636cd73bb2a040033abb16ffbfd6424",
        "Danio rerio (GRCz11, Ensembl 115, 19.7 MB) — zebrafish",
        organism="Danio rerio", assembly="GRCz11", source="Ensembl 115", size="19.7 MB",
    ),
    "dmelanogaster_bdgp6_ensembl115": ZenodoIndex(
        "dmelanogaster_bdgp6_ensembl115.idx",
        "3d94d09cbb5a776a0e9b58a6263246bed19aedf87a05e1d2420d64ccee8ec374",
        "Drosophila melanogaster (BDGP6.54, Ensembl 115, 8.6 MB) — fruit fly",
        organism="D. melanogaster", assembly="BDGP6.54", source="Ensembl 115", size="8.6 MB",
    ),
    "celegans_wbcel235_ensembl115": ZenodoIndex(
        "celegans_wbcel235_ensembl115.idx",
        "ca138c24796ebeb29e664084afe38fcee20f6a36759aacd76d17903387d10aa7",
        "Caenorhabditis elegans (WBcel235, Ensembl 115, 8.6 MB) — nematode",
        organism="C. elegans", assembly="WBcel235", source="Ensembl 115", size="8.6 MB",
    ),
    "athaliana_tair10_ensembl62": ZenodoIndex(
        "athaliana_tair10_ensembl62.idx",
        "fb9c5677a992162ef7d3772fad45686783537797ef13f8fccb57d553483cbb9a",
        "Arabidopsis thaliana (TAIR10, Ensembl Plants 62, 11.4 MB) — plant",
        organism="A. thaliana", assembly="TAIR10", source="Ensembl Plants 62", size="11.4 MB",
    ),
    "scerevisiae_r64_refseq": ZenodoIndex(
        "scerevisiae_r64_refseq.idx",
        "39544ca278168da42fb04d40ff7cd014db91758834585ad53e01c79dcfe87bb3",
        "Saccharomyces cerevisiae (R64, NCBI RefSeq, 0.7 MB) — walkthrough",
        organism="S. cerevisiae", assembly="R64", source="NCBI RefSeq", size="0.7 MB",
    ),
    "ecoli_k12_refseq": ZenodoIndex(
        "ecoli_k12_refseq.idx",
        "0675e1b6a400ee8f6f3d269e8e4eb91b0a9b88b19398202d4e6a09d4207d2382",
        "Escherichia coli K-12 MG1655 (ASM584v2, NCBI RefSeq, 0.4 MB) — bacteria",
        organism="E. coli K-12", assembly="ASM584v2", source="NCBI RefSeq", size="0.4 MB",
    ),
}

# Backward-compatible legacy short aliases -> canonical target name
LEGACY_ALIASES: dict[str, str] = {
    "human": "hsapiens_grch38_gencode49",
    "human-v115": "hsapiens_grch38_ensembl115",
    "mouse": "mmusculus_grcm39_gencodeM34",
    "mouse-vm25": "mmusculus_grcm38_gencodeM25",
    "yeast": "scerevisiae_r64_refseq",
}

# Canonical targets exposed in CLI help and `fetch list`
TARGETS = tuple(ZENODO_IDX)


def resolve_target(target: str) -> tuple[str, bool]:
    """Return `(canonical_name, was_alias)` for a target or legacy alias."""
    if target in ZENODO_IDX:
        return target, False
    if target in LEGACY_ALIASES:
        return LEGACY_ALIASES[target], True
    return target, False


# ------------------------------------------------------------------------ #
# Download + verify
# ------------------------------------------------------------------------ #

def _download(url: str, dest: Path) -> None:
    sys.stderr.write(f"downloading {url}\n  -> {dest}\n")
    dest.parent.mkdir(parents=True, exist_ok=True)
    with urllib.request.urlopen(url) as resp, open(dest, "wb") as out:
        shutil.copyfileobj(resp, out, length=1024 * 1024)
    sys.stderr.write(f"  done ({dest.stat().st_size / 1024 / 1024:.1f} MB)\n")


def _verify_sha256(path: Path, expected: str) -> None:
    import hashlib
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    got = h.hexdigest()
    if got != expected:
        sys.exit(
            f"error: sha256 mismatch for {path}\n"
            f"  expected: {expected}\n"
            f"  got:      {got}\n"
            f"Re-run with --force to redownload."
        )
    sys.stderr.write(f"sha256 OK ({got[:16]}...)\n")


_UNPUBLISHED_HINT = (
    "The Zenodo deposit isn't published yet (the record id is still a "
    "placeholder).\nBuild the index locally instead — download the GTF/GFF3 and run "
    "`fastCDS index`:\n"
    "  see https://github.com/SotoLF/fastCDS/wiki/Index"
)


def _cmd_get(args: argparse.Namespace) -> Path:
    """Download the pre-built index for `args.target` and return its .idx path."""
    raw_target = args.target
    target, was_alias = resolve_target(raw_target)
    if was_alias:
        sys.stderr.write(f"note: '{raw_target}' is a legacy alias for '{target}'\n")

    cache = Path(args.cache_dir or _default_cache_dir())
    force = args.force

    zen = ZENODO_IDX.get(target)
    if zen is None:
        sys.exit(f"error: no pre-built index for {raw_target!r}. "
                 f"Run `fastCDS fetch list` to see available targets. "
                 f"For any other annotation, build it with `fastCDS index`.")
    if not zen.published:
        sys.exit(f"error: {target!r} — {_UNPUBLISHED_HINT}")

    out = Path(args.out) if args.out else (cache / f"{target}.idx")
    out.parent.mkdir(parents=True, exist_ok=True)
    if out.exists() and not force:
        sys.stderr.write(f"using cached index: {out}  (--force to re-download)\n")
        _verify_sha256(out, zen.sha256)
        print(out)
        return out
    _download(zen.url, out)
    _verify_sha256(out, zen.sha256)
    sys.stderr.write(f"ready: {out}\n")
    print(out)
    return out


def _cmd_list() -> int:
    print("Pre-built v6 indexes available from Zenodo (`fastCDS fetch <target>`):")
    if "<" not in _ZENODO_CONCEPT_DOI:
        print(f"Concept DOI: {_ZENODO_CONCEPT_DOI}")
    print("=" * 94)
    print(f"  {'Target':<32s}  {'Organism':<16s}  {'Assembly':<10s}  {'Annotation':<18s}  {'Size':>8s}")
    print("-" * 94)
    for name, zen in ZENODO_IDX.items():
        status = "" if zen.published else "  [pending Zenodo publish]"
        org = zen.organism or "-"
        asm = zen.assembly or "-"
        src = zen.source or zen.short_desc
        sz = zen.size or "-"
        print(f"  {name:<32s}  {org:<16s}  {asm:<10s}  {src:<18s}  {sz:>8s}{status}")
    print()
    print("Legacy aliases (still accepted): " +
          ", ".join(f"{k} -> {v}" for k, v in LEGACY_ALIASES.items()))
    print()
    print("Need a different release, species, or a custom GTF/GFF3? Download the")
    print("annotation and build a local index with `fastCDS index` (see the")
    print("'Building an index' wiki page).")
    return 0


# ------------------------------------------------------------------------ #
# Python API
# ------------------------------------------------------------------------ #

def fetch_index(
    target: str,
    *,
    cache_dir: str | Path | None = None,
    out: str | Path | None = None,
    force: bool = False,
    quiet: bool = False,
) -> Path:
    """Download a pre-built fastCDS index (format v6) from Zenodo and return its path.

    Python mirror of ``fastCDS fetch``. Targets follow the unambiguous
    ``<species>_<assembly>_<source>`` naming scheme (run ``fastCDS fetch list``);
    legacy short aliases (``human``, ``mouse``, ``yeast``, etc.) are also accepted.
    For any other species or release, build an index from a GTF/GFF3 with
    :func:`build_index` / ``fastCDS index``.

    Examples
    --------
    >>> idx = fetch_index("hsapiens_grch38_gencode49")
    >>> idx = fetch_index("hsapiens_grch38_refseq")
    >>> idx = fetch_index("mmusculus_grcm39_gencodeM34")
    >>> idx = fetch_index("athaliana_tair10_ensembl62")
    """
    ns = argparse.Namespace(
        target=target,
        cache_dir=str(cache_dir) if cache_dir else None,
        out=str(out) if out else None,
        force=force,
    )
    if quiet:
        import io
        old_err, old_out = sys.stderr, sys.stdout
        sys.stderr, sys.stdout = io.StringIO(), io.StringIO()
        try:
            return _cmd_get(ns)
        finally:
            sys.stderr, sys.stdout = old_err, old_out
    return _cmd_get(ns)


# ------------------------------------------------------------------------ #
# CLI
# ------------------------------------------------------------------------ #

def build_argparser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="fastCDS fetch",
        description="Download a pre-built v6 index from Zenodo using unambiguous "
                    "<species>_<assembly>_<source> names. For any other "
                    "annotation, build one from a GTF/GFF3 with `fastCDS index`.")
    sub = p.add_subparsers(dest="target", required=True)

    common = argparse.ArgumentParser(add_help=False)
    common.add_argument("--out", help="Output .idx path (default: cache dir)")
    common.add_argument("--cache-dir",
                        help="Override cache dir (default: ~/.cache/fastCDS)")
    common.add_argument("--force", action="store_true",
                        help="Re-download even if the index already exists")

    sub.add_parser("list", help="Show available pre-built indexes")
    aliases_by_target: dict[str, list[str]] = {}
    for alias, canon in LEGACY_ALIASES.items():
        aliases_by_target.setdefault(canon, []).append(alias)
    for name in TARGETS:
        sub.add_parser(
            name,
            aliases=aliases_by_target.get(name, ()),
            parents=[common],
            help=ZENODO_IDX[name].short_desc,
        )
    return p


def main(argv: list[str] | None = None) -> int:
    parser = build_argparser()
    args = parser.parse_args(argv)
    if args.target == "list":
        return _cmd_list()
    _cmd_get(args)   # prints the path; raises SystemExit on error
    return 0


if __name__ == "__main__":
    sys.exit(main())
