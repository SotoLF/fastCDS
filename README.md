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
    GTF[GTF annotation] --> INDEX([fastCDS index])
    ZEN[Zenodo] --> FETCH([fastCDS fetch])
    INDEX --> IDX[index<br/>human.idx]
    FETCH --> IDX
    BED[queries<br/>id + aa range] --> MAP([fastCDS map])
    IDX --> MAP
    MAP --> TSV[isoform_structure.tsv]
    MAP --> BEDS[BED tracks]
    MAP --> TAB[TSV tables]
    MAP --> VAL([fastCDS validate])
    TSV --> PLOT([fastCDS plot])
    PLOT --> STATIC[static figure<br/>PDF / PNG / SVG]
    PLOT --> INTER[interactive<br/>HTML viewer]
    BEDS --> IGV[genome browser<br/>IGV / UCSC]
    TAB --> AN[your analysis<br/>pandas / stats]
    VAL --> CHK[checked and corrected<br/>coordinates]

    classDef cmd fill:#2f6db0,color:#ffffff,stroke:#1c4a7d,stroke-width:1px;
    classDef file fill:#eef2ff,color:#111111,stroke:#9aa7d0,stroke-width:1px;
    class INDEX,FETCH,MAP,PLOT,VAL cmd;
    class GTF,ZEN,IDX,BED,TSV,BEDS,TAB,STATIC,INTER,IGV,AN,CHK file;
```

```bash
# 1. Get an index (once per annotation)
# Build from a GTF you already have
fastCDS index --gtf annotation.gtf --out human.idx
# Or download a pre-built index from Zenodo
fastCDS fetch human --out human.idx

# 2. Map the queries
fastCDS map --index human.idx --bed queries.bed --out-dir results --threads 8

# 3. Plot one query; the extension of --out picks the format
fastCDS plot --isoform results/isoform_structure.tsv --input-id TP53_DBD --out tp53_dbd.pdf
fastCDS plot --isoform results/isoform_structure.tsv --input-id TP53_DBD --out tp53_dbd.html                   # vanilla JS viewer
fastCDS plot --isoform results/isoform_structure.tsv --input-id TP53_DBD --out tp53_dbd.html --engine plotly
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

Reference: [Building an index](https://github.com/SotoLF/fastCDS/wiki/Index), [Mapping](https://github.com/SotoLF/fastCDS/wiki/Mapping), [Plotting](https://github.com/SotoLF/fastCDS/wiki/Plotting), [Python API](https://github.com/SotoLF/fastCDS/wiki/Python-API).

## Checking a run: `fastCDS validate`

`map` places residues from the annotation alone. This is exact when the protein comes from the same annotation (Ensembl or GENCODE proteins of the same release are translated from the reference genome). With other sources, such as RefSeq (translated from the mRNA) or UniProt, the protein can differ from what the genome encodes. `fastCDS validate` checks a finished `map` run against the genome and the sequences you provide. It never changes the `map` outputs; it writes its own tables.

| Input | What validate does |
|---|---|
| `--proteins` | checks that the genome at `map`'s coordinates encodes the protein |
| `--transcripts` | aligns each mRNA to its exons, reports every mRNA/genome difference and corrects the coordinates |
| `--alignments` | uses existing transcript-genome alignments (BAM or SAM, such as NCBI's) instead of its own; without `--transcripts`, the mRNA sequences are read from the records |
| `--proteins` + `--transcripts` or `--alignments` | also checks that the corrected coordinates encode the protein |
| `--proteins` + `--alignments` | also places ranges that `map` refused because they lie beyond the annotated CDS (see below) |
| annotation known | also checks the other placements of each transcript (see below) |

Suggested inputs: genome + proteins for Ensembl and GENCODE; genome + proteins + transcripts for RefSeq (add NCBI's alignments to match NCBI's coordinates); genome + proteins with `--id-map` for UniProt.

```bash
# proteins only: detect differences
fastCDS validate --results results/ --genome GRCh38.fa --proteins protein.faa.gz

# proteins and mRNAs: detect, correct and check the corrections
fastCDS validate --results results/ --genome GRCh38.fa --proteins protein.faa.gz --transcripts rna.fna.gz

# RefSeq with NCBI's alignments
fastCDS validate --results results/ --genome GRCh38.fa --proteins protein.faa.gz --transcripts rna.fna.gz \
    --alignments GCF_000001405.40_GRCh38.p14_knownrefseq_alns.bam GCF_000001405.40_GRCh38.p14_modelrefseq_alns.bam
```

The genome must be uncompressed (a `samtools faidx` index is used if present); the other FASTA files may be gzipped. Tables are written to the `--results` directory unless `--out-dir` is given.

### Outputs of `fastCDS validate`

| File | Content |
|---|---|
| `validation_summary.tsv` | one row per query with a range: `map`'s blocks (`original_blocks`), the protein check at them (`map_vs_protein`) and the corrected blocks (`corrected_blocks`, `coordinate_status`) |
| `validation_summary.bed` | the corrected blocks, coloured by status |
| `validation_transcripts.tsv` | one row per transcript: protein check of the whole CDS (`genome_vs_protein`), mRNA/genome comparison (`genome_vs_mrna`, `mrna_vs_protein`) and placement counts (`n_placements*`) |
| `validation_differences.tsv` | one row per mRNA/genome difference, placed on the genome and on the protein |
| `validation_summary_placements.tsv`, `validation_transcripts_placements.tsv` | the same columns for the other placements of each transcript, plus `placement_of` |
| `validation_metadata.json` | inputs, options, files and the recovery counts of the run |
| `validate_work/` | the `map` runs that validate makes itself |

Every column is always present and is `NA` when the input it needs was not given, so the same reader works for any combination of inputs. [docs/VALIDATE_TABLES.md](docs/VALIDATE_TABLES.md) describes every column.

Main values:

- **Protein checks** (`genome_vs_protein`, `map_vs_protein`, `corrected_vs_protein`): `ok`, `substitution` (same length; for example `R175W`), `indel` (different length). These compare protein sequences; the nucleotide indels are in `validation_differences.tsv`.
- **`genome_vs_mrna`**: `cds_indel` or `cds_substitution` (a difference in the CDS), `utr_only` (the whole CDS matches; differences only in the UTRs), `identical` (the whole mRNA matches), or `cds_unaligned` (no difference found, but the CDS could not be compared in full; `cds_unaligned_nt` counts the bases not compared).
- **`coordinate_status`**: `unchanged`, `adjusted`, `recovered` or `no_coordinates`. `validate_completeness` (`complete`, `partial`, `unmapped`) says how much of the range has coordinates, and `validate_incomplete_reason` why some residues have none.
- **BED colours**: grey, unchanged; red, adjusted; blue, recovered; orange, to be checked: the corrected coordinates encode a protein of a different length (`indel`) or could not be compared (`not_compared`).

A correct protein check means the sequence agrees, not that the position is certain: inside tandem repeats a range can translate correctly on a different repeat unit (`ambiguous_repeat`).

### Other placements

RefSeq places some transcripts on more than one contig: PAR genes on chrX and chrY, alternate loci, and fix patches (SHANK3 is on chr22 and on `NW_015148969.2`). NCBI names these placements `NM_x.2_1`, `NM_x.2_2`, and so on. `map` maps a protein id to its placement on the primary chromosome.

When validate knows the run's annotation (`--index`, `--gtf`, or the one recorded in `run_metadata.json`), it maps the same queries onto the other placements and checks them in the same way:

- `n_placements` in `validation_transcripts.tsv` counts the placements besides the queried one (`0` when there are none, `NA` when they were not checked). `n_placements_matching_protein` and `n_placements_matching_cds` count the placements whose CDS encodes the protein or matches the mRNA, and `n_placements_unchecked_*` those that could not be checked.
- The `*_placements.tsv` tables have one row per other placement, with `placement_of` naming the run's transcript.

For example, a SHANK3 transcript that differs from chr22 shows `cds_indel` with `n_placements_matching_cds` = 1, and `validation_transcripts_placements.tsv` shows the patch as `identical`. Placements are linked by id (RefSeq `_1`, `_2`; GENCODE `_PAR_Y`); Ensembl gives patch transcripts their own ids, so they are not linked. A placement on a contig missing from the genome FASTA is `contig_not_in_genome`. `--no-placements` skips this check.

### Ranges beyond the annotated CDS

`map` rejects ranges beyond the annotated CDS (`domain_beyond_protein_length`). With `--proteins` and a usable `--alignments` record, `validate` can recover these ranges if the protein numbering is verified in the mRNA, correcting the numbering when needed. The internal alignment is not used for this recovery. The same procedure applies to other placements. Recovery counts are reported in `validation_metadata.json`.

### How validate aligns

- **`--alignments`.** For each transcript validate uses the record on the run's contig that overlaps the annotated exons. NCBI publishes these alignments for each RefSeq annotation release, in `RefSeq_transcripts_alignments/` (`*_knownrefseq_alns.bam` for NM_/NR_, `*_modelrefseq_alns.bam` for XM_/XR_); use the release of your GTF and mRNA FASTA. Any spliced aligner works too (for example `minimap2 -ax splice --eqx`). The BAM needs no index, and samtools is not required. When a transcript has no usable record, validate aligns it itself, and `alignment_source` says why.
- **Its own alignment.** Identical stretches are extended, and the parts between them are aligned with affine gap costs (`--align-scoring`, default `1,-3,-10,-1`, chosen against NCBI's alignments). Indels in repeats are placed at their 3'-most position and flagged `ambiguous_repeat`. For RefSeq transcripts on alternate loci and patches, and in long tandem repeats (VNTRs), `--alignments` gives more reliable results.
- **Short gaps.** Gaps between exons shorter than 30 nt are aligned with the exons, since annotations often split an exon around an mRNA/genome indel (POLR2A). If an `--alignments` record skips exactly that gap as an intron (XBP1, 26 nt), it stays an intron.
- **mRNA sequences.** Use real mRNA sequences (RefSeq `rna.fna`, MANE `refseq_rna.fna`). `*_rna_from_genomic.fna` and Ensembl `cdna.all` are derived from the genome and always agree with it.

### Input checks

Before running, validate checks that the inputs match. If the chromosome names differ (`chr1` vs `NC_000001.11`), pass `--chrom-alias` with NCBI's `*_assembly_report.txt` or a two-column map. If the protein or transcript ids differ, pass `--id-map` or `--transcript-id-map`. An unusually high disagreement rate triggers a warning that the genome, GTF and sequences probably come from different assemblies or releases. Runs made with `--output isoform` or `all` contain the transcript structure; for other runs validate rebuilds it from the annotation, and asks for `--index` if it cannot find it. `--proteins` alone needs no annotation.

## Validation and benchmarks

The first two results were measured with earlier releases.

- **100 % agreement with ensembldb** on 5,000 stratified queries (single- and multi-exon, both strands, split codons, selenoproteins, incomplete CDS): no off-by-one errors and no structural mismatches.
- **About 980× faster than ensembldb and 4,560× faster than the Ensembl REST API**, end to end (process start to all results written, index loading included), for 10,000 queries on one thread (REST: 1,000 queries, the most it completes).
- **Genome-wide accuracy on GRCh38 and GRCh37 (2.5.0).** This benchmark measures how accurately `map` and `validate` place RefSeq protein residues on the genome, including transcripts whose mRNA differs from the genome in the CDS. The truth is built from NCBI's own mRNA-to-genome alignments (`knownrefseq_alns.bam`), without fastCDS code. Data, scripts, results and tables: [`benchmark_genome_wide/`](benchmark_genome_wide/).
- Speed and scaling details: [Performance and benchmarking](https://github.com/SotoLF/fastCDS/wiki/Performance-and-Benchmarking). To reproduce them: [`reproduce_benchmarking_figures/benchmarks/README.md`](reproduce_benchmarking_figures/benchmarks/README.md).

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
