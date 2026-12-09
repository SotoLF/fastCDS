<p align="center">
  <img alt="fastCDS" width="300"
       src="https://raw.githubusercontent.com/SotoLF/fastCDS/main/wiki/images/fastcds_icon.png">
</p>

<h3 align="center">Fast protein-to-genome coordinate mapping</h3>
<p align="center"><em>Map protein features to their genomic CDS, exon, and intron structure.</em></p>

<p align="center">
  <a href="https://pypi.org/project/fastCDS/"><img alt="PyPI"
      src="https://img.shields.io/pypi/v/fastCDS?logo=pypi&logoColor=white&color=3775A9"></a>
  <a href="https://bioconda.github.io/recipes/fastCDS/README.html"><img alt="Bioconda"
      src="https://img.shields.io/conda/vn/bioconda/fastCDS?label=bioconda&logo=anaconda&logoColor=white&color=3C7E22"></a>
  <a href="https://pixi.sh/"><img alt="pixi"
      src="https://img.shields.io/badge/pixi-add%20fastCDS-yellow?logo=python&logoColor=white"></a>
  <a href="https://github.com/SotoLF/fastCDS/wiki"><img alt="Docs"
      src="https://img.shields.io/badge/docs-wiki-blueviolet?logo=gitbook&logoColor=white"></a>
  <a href="LICENSE"><img alt="License"
      src="https://img.shields.io/github/license/SotoLF/fastCDS?color=success"></a>
</p>

<p align="center">
  <img alt="fastCDS interactive isoform viewer"
       src="https://raw.githubusercontent.com/SotoLF/fastCDS/main/wiki/images/plot_isoform_stack.gif"
       width="840">
  <br>
  <em>The TP53 DNA-binding domain mapped across four isoforms on a shared genomic axis (self-contained interactive viewer).</em>
</p>

fastCDS maps amino-acid ranges of a protein (domains, sites, any feature) to the genome, using an Ensembl, GENCODE or NCBI RefSeq GTF. For each query (a protein or transcript id, with an optional amino-acid range) it reports:

1. **Mapping**: the genomic bases that code the range.
2. **Structure**: the transcript's 5' UTR, CDS, 3' UTR and introns, and where the range falls on them.

Outputs are TSV tables, BED tracks for IGV and UCSC, static figures (PDF, PNG, SVG) and interactive HTML viewers. The Python API returns pandas DataFrames. `fastCDS validate` checks a run against the genome and the protein and mRNA sequences, and corrects the coordinates where the mRNA differs from the genome.

The mapper is written in C++17. Once the index is loaded, a query takes about 1 µs; total speed depends mostly on how much output is written (about 5,800 queries/s with `--output isoform` and 2,800 with `--output all`, measured before 2.5.0; its new output files add 3–5 %).

**[Full documentation](https://github.com/SotoLF/fastCDS/wiki)**

## Install

```bash
pip install fastCDS                                 # pre-built wheel: binary + Python package (Linux, macOS)
mamba install -c bioconda -c conda-forge fastCDS    # or with conda / mamba
pixi add -c bioconda -c conda-forge fastCDS         # or with pixi
```

To build from source (C++17 compiler, CMake ≥ 3.16, Python ≥ 3.9):

```bash
git clone https://github.com/SotoLF/fastCDS.git
cd fastCDS
pip install .        # compiles the binary and installs the fastCDS command and Python package
```

See [Installation](https://github.com/SotoLF/fastCDS/wiki/Installation) for requirements and other platforms. Upgrading from 2.4.0: some tables, values and the index format changed, so rebuild your indexes; see [docs/MIGRATING_FROM_2.4.0.md](docs/MIGRATING_FROM_2.4.0.md).

## Quickstart

```mermaid
flowchart TB
    subgraph S1["1. Get an index (pick one)"]
        direction LR
        GTF["GTF / GFF3 file"] --> INDEX(["fastCDS index"])
        ZEN["Zenodo"] --> FETCH(["fastCDS fetch"])
    end

    INDEX -. "build once" .-> IDX["human.idx"]
    FETCH -. "or download" .-> IDX

    BED["Queries<br/>(id + aa range)"] --> MAP(["fastCDS map"])
    IDX --> MAP

    MAP --> TSV["isoform_structure.tsv"]
    MAP --> BEDS["BED tracks"]
    MAP --> TAB["TSV tables"]

    TSV --> PLOT(["fastCDS plot"])
    PLOT --> FIG["Static and interactive figures<br/>(PDF / PNG / SVG / HTML)"]
    BEDS --> IGV["Genome browsers<br/>(IGV / UCSC)"]
    TAB --> AN["Downstream analysis<br/>(pandas / R)"]

    subgraph S2["Optional: check and fix coordinates"]
        direction TB
        SEQ["Genome + protein / mRNA<br/>(and optional BAM)"] --> VAL(["fastCDS validate"])
        VAL --> CHK["Checked and corrected<br/>TSV + BED"]
    end

    MAP -. "results/" .-> VAL

    classDef cmd fill:#2f6db0,color:#ffffff,stroke:#1c4a7d,stroke-width:1px;
    classDef file fill:#eef2ff,color:#111111,stroke:#9aa7d0,stroke-width:1px;
    class INDEX,FETCH,MAP,PLOT,VAL cmd;
    class GTF,ZEN,IDX,BED,TSV,BEDS,TAB,FIG,IGV,AN,SEQ,CHK file;
    style S1 fill:none,stroke:#cbd5e1,stroke-dasharray:4 4,color:#475569;
    style S2 fill:none,stroke:#cbd5e1,stroke-dasharray:4 4,color:#475569;
```

```bash
# 1. Get an index (pick one, once per annotation)
fastCDS index --gtf annotation.gtf.gz --out human.idx     # build from a GTF/GFF3 (plain or .gz)
fastCDS fetch human --out human.idx                       # or download a pre-built index from Zenodo

# 2. Map the queries
fastCDS map --index human.idx --bed queries.bed --out-dir results --threads 8

# 3. Plot one query (the extension of --out picks the format)
fastCDS plot --isoform results/isoform_structure.tsv --input-id TP53_DBD --out tp53_dbd.pdf
fastCDS plot --isoform results/isoform_structure.tsv --input-id TP53_DBD --out tp53_dbd.html
fastCDS plot --isoform results/isoform_structure.tsv --input-id TP53_DBD --out tp53_dbd.html --engine plotly

# 4. Optional: check (and correct) coordinates against the genome and sequences
fastCDS validate --results results/ --genome GRCh38.fa --proteins protein.faa.gz --transcripts rna.fna.gz
```

Each line of the query file is `id  aa_start  aa_end  [label]`, or just `id` to get only the transcript structure. The id is a protein or transcript id from the GTF; version suffixes such as `.4` are ignored. Ranges must satisfy 1 ≤ `aa_start` ≤ `aa_end`; invalid rows are reported in `unmapped_domains.tsv` and the rest of the run continues.

### Outputs of `fastCDS map`

`--output` selects the tables (default `all`). Every run writes `domain_mapping_summary.tsv` (one row per query), `run_metadata.json` and, when some queries fail, `unmapped_domains.tsv`.

| `--output` | Files |
|---|---|
| `coding` | `domain_cds_segments.tsv` / `.bed`: the transcript's CDS segments and which ones code the range |
| `introns` | `domain_introns.tsv` / `.bed`: the transcript's introns and which ones fall inside the range |
| `span` | `domain_span_with_introns.tsv` / `.bed`: first to last coding base of the range, introns included |
| `isoform` | `isoform_structure.tsv` / `.bed`: the whole transcript (UTRs, CDS, introns); input of `fastCDS plot` |
| `all` | all of the above, plus `domain_blocks.bed` |

`--bed12` adds `domain_blocks.bed` (one BED12 row per range) to any `--output`. TSV coordinates are 1-based inclusive; BED coordinates are 0-based half-open. For millions of queries, `--batch-size N` writes results in chunks to bound memory.

`map` uses only the GTF: every gap between two exons is an intron, whatever its length, and the summary reports CDS completeness from the GTF (`cds_incomplete`, `cds_start_phase`). When most query ids are not in the index, `map` says which kind of ids the queries and the index contain (Ensembl, RefSeq, UniProt), and exits with status 3 if no query maps because the ids come from another annotation.

### Python

```python
import fastCDS as fc

idx = fc.build_index("annotation.gtf", out="human.idx")

mapper = fc.Mapper(index=str(idx), threads=8)
result = mapper.map_batch([
    {"protein_id": "ENSP00000269305", "aa_start": 102, "aa_end": 292, "domain_id": "TP53_DBD"},
])
result.summary       # one row per query (DataFrame)
result.isoform       # transcript structure, ready to plot

fc.plot(result, input_id="TP53_DBD", out="tp53_dbd.pdf")                    # static figure
fc.plot(result, input_id="TP53_DBD", out="tp53_dbd.html", engine="plotly")  # interactive viewer
```

Reference: [Building an index](https://github.com/SotoLF/fastCDS/wiki/Index), [Mapping](https://github.com/SotoLF/fastCDS/wiki/Mapping), [Validating](https://github.com/SotoLF/fastCDS/wiki/Validate), [Plotting](https://github.com/SotoLF/fastCDS/wiki/Plotting), [Python API](https://github.com/SotoLF/fastCDS/wiki/Python-API).

## Checking a run: `fastCDS validate`

<p align="center">
  <img alt="fastCDS validate coordinate adjustment"
       src="https://raw.githubusercontent.com/SotoLF/fastCDS/main/wiki/images/validate_alignment.gif"
       width="840">
  <br>
  <em>How <code>fastCDS validate</code> uses mRNA–genome alignment to detect an insertion and shift domain coordinates onto the true coding bases.</em>
</p>

`fastCDS map` uses only the GTF. That is exact for Ensembl and GENCODE proteins, which are translated directly from the reference genome. RefSeq and UniProt proteins come from mRNA sequences that can differ from the reference genome (substitutions, insertions, or deletions).

`fastCDS validate` checks a finished `map` run against the genome and your protein or mRNA sequences, and corrects the genomic coordinates where the mRNA differs from the genome. It leaves the `map` outputs untouched and writes its own tables.

```bash
# Check mapped coordinates against proteins
fastCDS validate --results results/ --genome GRCh38.fa --proteins protein.faa.gz

# Check and correct coordinates using mRNA sequences
fastCDS validate --results results/ --genome GRCh38.fa --proteins protein.faa.gz --transcripts rna.fna.gz

# RefSeq: use NCBI's transcript alignments (matches NCBI coordinates and recovers ranges past the GTF CDS)
fastCDS validate --results results/ --genome GRCh38.fa --proteins protein.faa.gz --transcripts rna.fna.gz \
    --alignments knownrefseq_alns.bam modelrefseq_alns.bam
```

| Flag | What it does |
|---|---|
| `--proteins` | Translates the mapped genomic bases and checks whether they match the protein sequence |
| `--transcripts` | Aligns each mRNA to its exons, lists mRNA/genome differences, and updates shifted coordinates |
| `--alignments` | Uses an existing BAM/SAM alignment (such as NCBI RefSeq BAMs or `minimap2 -ax splice --eqx`) instead of aligning internally; with `--proteins`, also recovers queries past the annotated CDS |

**Main outputs** (written to `--results` unless `--out-dir` is given):

- `validation_summary.tsv` — one row per query with original blocks, protein check (`ok`, `substitution`, `indel`), and corrected blocks (`unchanged`, `adjusted`, `recovered`, `no_coordinates`).
- `validation_summary.bed` — corrected blocks as a colour-coded BED12 track (grey = unchanged, red = adjusted, blue = recovered, orange = needs review).
- `validation_transcripts.tsv` — one row per transcript with the full CDS check, mRNA/genome comparison, and any alternate contig placements (PAR, alt loci, fix patches).
- `validation_differences.tsv` — every nucleotide difference between the mRNA and the genome, on both genome and protein coordinates.

**Practical notes:**
- The genome FASTA must be uncompressed (a `.fai` index is used if present); protein and mRNA FASTAs can be gzipped.
- Use real mRNA sequences (such as RefSeq `rna.fna`), not genome-derived cDNA (`*_rna_from_genomic.fna` or Ensembl `cdna.all`).
- Pass `--chrom-alias` if chromosome names differ (`chr1` vs `NC_000001.11`), `--id-map` for UniProt IDs, `--no-placements` to skip alternate contigs, and `--threads N` on large runs.

For more examples and flags, see [Validating coordinates](https://github.com/SotoLF/fastCDS/wiki/Validate); for full column definitions, see [docs/VALIDATE_TABLES.md](docs/VALIDATE_TABLES.md) or run `fastCDS validate --help`.

## Validation and benchmarks

- **100 % agreement with ensembldb** on 5,000 stratified queries (single- and multi-exon, both strands, split codons, selenoproteins, incomplete CDS): no off-by-one errors and no structural mismatches.
- **About 980× faster than ensembldb and 4,560× faster than the Ensembl REST API** end to end for 10,000 queries on one thread (REST: 1,000 queries).
- **Genome-wide RefSeq accuracy on GRCh38 and GRCh37**: across all human coding transcripts with sequence or translation differences (including programmed frameshifts and stop-codon readthrough), accuracy on resolvable tiles rises from **76.7% / 88.0%** (`map`) to **86.6% / 96.9%** (`validate` internal), **93.5% / 99.1%** (`validate` with BAM, main chromosome only), and **100.0% / 100.0%** (`validate` with BAM + genome patches). Data, scripts, diagram, and full tables: [`benchmark_genome_wide/`](benchmark_genome_wide/).
- Speed and memory scaling: [Performance and benchmarking](https://github.com/SotoLF/fastCDS/wiki/Performance-and-Benchmarking) and [`reproduce_benchmarking_figures/benchmarks/README.md`](reproduce_benchmarking_figures/benchmarks/README.md).

## Notebooks

Worked examples in [`tutorial/`](tutorial/), viewable in [Colab](https://colab.research.google.com/github/SotoLF/fastCDS) or [nbviewer](https://nbviewer.org/github/SotoLF/fastCDS). For the run order of the manuscript analyses, see [`reproduce_benchmarking_figures/README.md`](reproduce_benchmarking_figures/README.md) and [`reproduce_isoform_figures/README.md`](reproduce_isoform_figures/README.md).

| Notebook | Content |
|---|---|
| [`walkthrough_end_to_end.ipynb`](tutorial/walkthrough_end_to_end.ipynb) ([nbviewer](https://nbviewer.org/github/SotoLF/fastCDS/blob/main/tutorial/walkthrough_end_to_end.ipynb)) | From index to figures: `fetch_index`, query preparation, `map_batch` and every plot style. The interactive viewers render on nbviewer, not on GitHub. |
| [`reproduce_isoform_figures/`](reproduce_isoform_figures/) | Maps Pfam domains from each isoform onto the other isoforms of the gene and measures whether they are kept, skipped or trimmed (Figure 1C–F). |
| [`software_comparison.ipynb`](reproduce_benchmarking_figures/notebooks/software_comparison.ipynb) | Accuracy and speed against ensembldb, GenomicFeatures, TransVar, geneplot and the Ensembl REST API (Tables S1 and S2). |
| [`scaling_and_ram.ipynb`](reproduce_benchmarking_figures/notebooks/scaling_and_ram.ipynb) | fastCDS scaling: run time and memory with query count, thread speedup, and the memory cap of `--batch-size` at 1 million queries. |

## Citation

Until the manuscript is published, please cite the repository: <https://github.com/SotoLF/fastCDS>. See also [`CITATION.cff`](CITATION.cff).

## License

MIT. See [LICENSE](LICENSE).

## Maintainers

- **Owner**: Luis F. Soto Ugaldi ([@SotoLF](https://github.com/SotoLF))
- **Collaborator**: George D. Muñoz Esquivel ([@george123ya](https://github.com/george123ya))
- **Collaborator**: Sheyla Carmen Sifuentes ([@Sheylagnar](https://github.com/Sheylagnar))

Issues and pull requests are welcome.
