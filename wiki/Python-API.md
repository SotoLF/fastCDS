# Python API

The Python package wraps the C++ binary and returns results as pandas DataFrames.

---

## Getting an index

```python
import fastCDS as fc

# Option A: download a pre-built index from Zenodo (`fastCDS fetch list`)
idx = fc.fetch_index("hsapiens_grch38_gencode49")

# Option B: build from a local GTF or GFF3 (plain or .gz)
idx = fc.build_index("annotation.gtf.gz", out="human.idx")
```

- `fetch_index(target)` downloads a SHA-256–verified v6 index from Zenodo ([10.5281/zenodo.25389413](https://doi.org/10.5281/zenodo.25389413)), caches it under `~/.cache/fastCDS/`, and returns its `Path`. Target names follow `<species>_<assembly>_<source>` (legacy shortcuts like `"human"`, `"mouse"`, and `"yeast"` still work).
- `build_index(gtf, out=None, *, binary=None, force=False)` reuses an existing `out` file unless `force=True`.

---

## Preparing queries from domain databases

`fastCDS.prepare` converts standard domain annotation files directly into DataFrames ready for `Mapper.map_batch()`:

```python
import fastCDS as fc

# HMMER / Pfam --domtblout
q_pfam = fc.prepare.from_pfam("hits.dom", mode="scan", id_type="ensp")

# InterProScan TSV
q_ipr = fc.prepare.from_interproscan("interpro.tsv")

# UniProt features (with an Ensembl xref or 2-column uniprot->ENSP map)
xref = fc.prepare.load_uniprot_mapping("uniprot_to_ensp.tsv", format="simple")
q_uni = fc.prepare.from_uniprot_features("uniprot.tsv", mapping=xref)
```

---

## Mapping

### `Mapper` (recommended for batches)

```python
import fastCDS as fc

mapper = fc.Mapper(
    index="human.idx",
    threads=8,          # OpenMP threads (default: all cores)
    batch_size=0,       # 0 = all at once; set e.g. 10000 for million-query runs
)
```

### Single query

```python
result = mapper.map("ENSP00000269305", aa_start=102, aa_end=292, domain_id="TP53_DBD")
# Transcript IDs (ENST / NM_) work identically:
result = mapper.map("ENST00000269305", aa_start=102, aa_end=292, domain_id="TP53_DBD")
```

### Batch of queries

Pass a list of dicts or a DataFrame with columns `protein_id`, `aa_start`, `aa_end`, `domain_id`:

```python
result = mapper.map_batch([
    {"protein_id": "ENSP00000269305", "aa_start": 102, "aa_end": 292, "domain_id": "TP53_DBD"},
    {"protein_id": "ENSP00000269305", "aa_start": 10,  "aa_end": 50,  "domain_id": "TP53_AD1"},
], output="all", bed12=False)
```

`output=` accepts `"coding"`, `"introns"`, `"span"`, `"isoform"`, or `"all"` (default). Set `bed12=True` to add `domain_blocks.bed` to any mode (`"all"` always includes it).

### One-off shortcut

```python
result = fc.map_query(
    "ENSP00000269305", aa_start=102, aa_end=292,
    domain_id="TP53_DBD", index="human.idx",
)
```

For multiple queries, always use `Mapper.map_batch()` so the index is only loaded once.

---

## Saving and loading runs

By default, `MappingResult` stores files in a temporary directory that is cleaned up automatically.

```python
# Keep files during mapping
result = mapper.map_batch(queries, keep_outputs="my_results/")

# Or save a result after mapping
result.write("my_results/")

# Reload a previous CLI or Python run
result = fc.read_results_dir("my_results/")
```

---

## `MappingResult`

| Attribute | Contents |
|---|---|
| `summary` | `domain_mapping_summary.tsv` (DataFrame) |
| `isoform` | `isoform_structure.tsv` (DataFrame) |
| `cds_segments` | `domain_cds_segments.tsv` (DataFrame) |
| `introns` | `domain_introns.tsv` (DataFrame) |
| `span` | `domain_span_with_introns.tsv` (DataFrame) |
| `cds_bed`, `introns_bed`, `span_bed`, `isoform_bed`, `bed12` | BED outputs as DataFrames |
| `unmapped` | `unmapped_domains.tsv` (empty if all rows mapped) |
| `metadata` | Parsed `run_metadata.json` dict |
| `n_total`, `n_mapped`, `n_unmapped` | Query count properties |

Filter to one `input_id` label:

```python
sub = result.by_input_id("TP53_DBD")
```

---

## Validating coordinates (`fc.validate`)

Check mapped coordinates against a reference genome, protein FASTA, transcript mRNA FASTA, or BAM alignments directly from Python or Jupyter:

```python
import fastCDS as fc

mapper = fc.Mapper("human.idx", threads=4)
res = mapper.map_batch(queries, output="coding")

# Genome vs protein check directly on a MappingResult
val = mapper.validate(res, genome="GRCh38.fa", proteins="pep.fa.gz")
val.transcripts        # validation_transcripts.tsv (DataFrame)
val.summary            # validation_summary.tsv (DataFrame)

# Full coordinate validation and adjustment with mRNA + BAM alignments
val = fc.validate(
    res,                       # MappingResult or path to a `fastCDS map` folder
    genome="GRCh38.fa",
    proteins="protein.faa.gz",
    transcripts="rna.fna.gz",
    alignments="knownrefseq_alns.bam",
    index="human.idx",
    keep_outputs="val_out/",   # omit (or False) to clean up automatically
)

# Reload a previous validation folder
val = fc.read_validation_dir("val_out/")
```

`ValidationResult` exposes `summary`, `transcripts`, `differences`, `summary_placements`, `transcripts_placements`, `summary_bed`, and `metadata` as DataFrames/dict, plus count helpers (`n_queries`, `n_transcripts`, `n_ok_proteins`, `n_flagged_proteins`, `n_adjusted`, `n_recovered`).

---

## Plotting

`fc.plot()` accepts a `MappingResult`, an isoform DataFrame, or a path to `isoform_structure.tsv`:

```python
# Static figure (PDF, PNG, or SVG)
fc.plot(result, input_id="TP53_DBD", out="tp53_dbd.pdf")

# Interactive HTML (default vanilla JS, or Plotly)
fc.plot(result, input_id="TP53_DBD", out="tp53_dbd.html")
fc.plot(result, input_id="TP53_DBD", out="tp53_dbd.html", engine="plotly")

# Return matplotlib Figure without saving
fig = fc.plot(result, input_id="TP53_DBD")

# Plot every query (multipage PDF, or one file per query for PNG/SVG/HTML)
fc.plot_all(result, out="all_queries.pdf")
```

Common keyword arguments: `show_introns=True`, `show_utr=True`, `highlight_domain=True`, `compact_genomic=False`, `spliced=False`, `link_template=None`, `title=None`, `width=12.0`, `height=2.6`.

### Jupyter and isoform-stack helpers

```python
# Inline single-isoform viewer in Jupyter
fc.render_interactive_jupyter(result, input_id="TP53_DBD", plot_height=140)

# Inline multi-isoform stack in Jupyter
fc.render_interactive_jupyter_stack(result, plot_height=40)

# Standalone HTML files with custom track height
fc.render_interactive_html(result, "tp53.html", input_id="TP53_DBD", plot_height=100)
fc.render_interactive_html_stack(result, "stack.html", plot_height=40)
```

---

## Binary discovery

`Mapper` locates the C++ binary in this order:

1. `binary=` argument passed to `Mapper(...)`
2. `$FASTCDS_BIN` environment variable
3. Local source build (`build/fastCDS` or `bin/fastCDS`)
4. `fastCDS-core` or `fastCDS` on `$PATH` (automatic for pip/conda installs)

---

Next step: [Tutorials and notebooks](Tutorials-and-Notebooks).
