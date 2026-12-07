"""The software version has one source, the VERSION file. The binary
(`--version`, run_metadata.json) and the Python package read it; the files that
cannot read it (CITATION.cff, python/pyproject.toml) must carry the same value,
and pyproject.toml must take it from VERSION."""

from __future__ import annotations

import json
import re
import subprocess
import sys

from conftest import REPO_ROOT, run_mapping

VERSION = (REPO_ROOT / "VERSION").read_text().strip()


def test_version_file_is_a_version():
    assert re.fullmatch(r"\d+\.\d+\.\d+([.-]?[0-9A-Za-z.]+)?", VERSION), VERSION


def test_binary_reports_the_version(binary, with_tags_index, tmp_path):
    out = subprocess.run([str(binary), "--version"], capture_output=True, text=True).stdout
    assert out.startswith(f"fastCDS {VERSION} "), out
    run_mapping(binary, with_tags_index, "ENSP1\t1\t10\tQ\n", tmp_path)
    meta = json.loads((tmp_path / "run_metadata.json").read_text())
    assert meta["version"] == VERSION


def test_python_package_reports_the_version():
    sys.path.insert(0, str(REPO_ROOT / "python"))
    try:
        import fastCDS
        assert fastCDS._version() == VERSION
    finally:
        sys.path.pop(0)


def test_static_copies_match():
    cff = (REPO_ROOT / "CITATION.cff").read_text()
    assert re.findall(r'^\s*version:\s*"?([^"\s]+)"?', cff, re.M) == [VERSION, VERSION]
    py = (REPO_ROOT / "python" / "pyproject.toml").read_text()
    assert re.search(r'^version\s*=\s*"([^"]+)"', py, re.M).group(1) == VERSION


def test_pyproject_reads_version_file():
    top = (REPO_ROOT / "pyproject.toml").read_text()
    assert re.search(r'^dynamic\s*=\s*\["version"\]', top, re.M)
    assert not re.search(r'^version\s*=', top, re.M)
    assert 'metadata.version.input = "VERSION"' in top
    assert re.search(r'^sdist\.include = \[.*"/?VERSION"', top, re.M)
