# Architecture

Short overview of the repository layout, pipeline, and test suite.

---

## Repository layout

```text
fastCDS/
├── src/                                C++ core (`index`, `map`)
│   ├── main.cpp                        CLI entry point
│   ├── gtf_parser.{cpp,hpp}            GTF/GFF3 (.gz) parser and binary index I/O
│   ├── domain_mapper.{cpp,hpp}         Per-query mapping and CDS/UTR/intron splitting
│   ├── output_writer.{cpp,hpp}         Buffered TSV/BED writers and streaming batches
│   └── utils.{cpp,hpp}                 String and attribute helpers
├── include/common.hpp                  Shared data structures
├── python/fastCDS/                     Python package (`fetch`, `plot`, `validate`, API)
│   ├── _cli.py / _binary.py            CLI dispatcher and C++ binary lookup
│   ├── _client.py / _result.py         Mapper wrapper and MappingResult DataFrames
│   ├── fetch.py                        Zenodo pre-built index downloader
│   ├── validate.py                     Sequence check and mRNA-genome coordinate correction
│   ├── plot.py                         Static matplotlib and Plotly renderers
│   ├── _interactive_html.py            Standalone vanilla-JS single-isoform viewer
│   ├── _interactive_stack_html.py      Standalone multi-isoform stack viewer
│   └── prepare/                        Pfam, InterProScan, and UniProt input adapters
├── parsing/                            CLI scripts for external formats and custom GTFs
├── docs/                               Table schemas and migration notes
├── tutorial/                           End-to-end walkthrough notebook and examples
├── reproduce_benchmark_accuracy/       Multi-tool GRCh38 accuracy benchmark scripts, tables & notebooks
├── reproduce_benchmark_speed/          Laptop vs. HPC speed and RAM benchmarks (up to 1M queries)
├── reproduce_isoform_results/          Isoform domain-retention and ClinVar clan analysis scripts & notebooks
├── reproduce_grch37_grch38_results/    Genome-wide RefSeq accuracy evaluation (GRCh38 & GRCh37)
├── tests/                              pytest test suite
└── wiki/                               Documentation pages
```

---

## Pipeline

```text
GTF / GFF3 (.gz) ──▶ gtf_parser ──▶ binary index (.idx)
                                           │
         BED queries ──▶ domain_mapper ──▶ output_writer ──▶ TSV + BED + run_metadata.json
                                                                   │
                                     ├──▶ fastCDS plot     ──▶ PDF / PNG / SVG / HTML
                                     └──▶ fastCDS validate ──▶ checked & corrected TSV + BED
```

### C++ core

- **`gtf_parser`**: Streams GTF or GFF3 files (plain or `.gz` via zlib) line by line, resolves GENCODE/Ensembl/RefSeq dialects, extracts MANE Select / Ensembl canonical / incomplete-CDS metadata, and saves a compact binary index (v6).
- **`domain_mapper`**: Loads the binary index, maps queries in parallel with OpenMP, splits CDS segments at domain boundaries (preserving `feature_id` and numbering `feature_part`), and supports chunked streaming via `--batch-size`.
- **`output_writer`**: Writes TSV and BED files using buffered C++ output, writing multiple output files in parallel when `--threads > 1` and freeing each batch immediately in streaming mode.

### Python layer

- **`Mapper` / `MappingResult`**: Writes queries to a temporary directory, invokes the C++ binary, and loads outputs into pandas DataFrames.
- **`validate.py`**: Compares mapped genomic sequences against protein FASTAs, aligns real mRNAs (or reads spliced BAM/SAM alignments) to detect indels/substitutions, corrects domain coordinates, and checks alternate contig placements.
- **Renderers (`plot.py`, `_interactive_html.py`, `_interactive_stack_html.py`)**: All three plotters (matplotlib, vanilla JS, Plotly) read the same `isoform_structure.tsv` segments.

---

## Testing

The test suite uses `pytest` under `tests/`:

- `test_correctness.py` — golden-file regression tests for TSV/BED outputs
- `test_schema.py`, `test_errors.py`, `test_cds_incomplete.py` — coordinate conventions, failure codes, index versions, incomplete CDS handling
- `test_compat.py` — GENCODE, Ensembl, RefSeq, and custom GTFs
- `test_bed12.py` — BED12 blocks and `--batch-size` equivalence
- `test_plotting.py` — static, vanilla-JS, Plotly, and Jupyter renderers
- `test_validate.py`, `test_improvements.py` — sequence checks, mRNA coordinate correction, GFF3/gzipped inputs, genetic codes, and multi-threading
- `test_fetch.py`, `test_python_api.py`, `test_version.py` — Zenodo fetch, Python API, and version consistency

Run locally:

```bash
pip install -r tests/requirements-dev.txt
pip install -e python/
pytest -q
```

---

## Versioning

`VERSION` at the repository root is the single source of truth read by CMake, `pyproject.toml`, and `fastCDS.__version__`. `CITATION.cff` and `python/pyproject.toml` are checked against it by `tests/test_version.py`.
