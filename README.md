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

Map protein-domain amino-acid coordinates to genomic CDS, UTR, and intron structure from Ensembl, GENCODE, or NCBI RefSeq GTFs.

For each query, you can provide a `protein_id` or `transcript_id`, with an optional amino-acid range. fastCDS reports:

1. **Mapping** - *which exact genomic bases code this domain?*
2. **Structure** - *how is the whole transcript organised in 5'UTR / CDS / 3'UTR / intron, and where does the domain fall on it?*

The core mapper is written in C++17. Once the index is loaded, mapping takes about 1 µs per query. In practice, end-to-end performance is therefore dominated by output generation: ~5,800 queries/s for a single-isoform TSV and ~2,800 queries/s for `--output all`. 

Output includes:

- BED12 tracks for IGV and UCSC
- Static figures in PDF, PNG, or SVG
- Interactive HTML viewers using vanilla JavaScript or Plotly

The Python API also returns pandas DataFrames.

**[Full documentation](https://github.com/SotoLF/fastCDS/wiki)**

## Install

```bash
pip install fastCDS                                 # pre-built wheel: binary + wrapper (Linux/macOS)
mamba install -c bioconda -c conda-forge fastCDS    # or via conda/mamba
pixi add -c bioconda -c conda-forge fastCDS         # or via pixi
```

The PyPI package includes the compiled binary on supported Linux/macOS platforms. On platforms without a pre-built wheel, such as Windows, pip builds from source. See [Installation](https://github.com/SotoLF/fastCDS/wiki/Installation) for requirements and build instructions.

## Quickstart

The basic workflow is:
- Build an index from a GTF or download a pre-built one.
- Map your domain queries.
- Plot the results.

```mermaid
flowchart TB
    GTF[GTF annotation] --> INDEX([fastCDS index])
    ZEN[Zenodo] --> FETCH([fastCDS fetch])
    INDEX --> IDX[index<br/>human.idx]
    FETCH --> IDX
    BED[query BED<br/>protein + aa range] --> MAP([fastCDS map])
    IDX --> MAP
    MAP --> TSV[isoform_structure.tsv]
    MAP --> BEDS[BED tracks<br/>bed12 + coding<br/>introns / span]
    MAP --> TAB[feature + summary TSVs<br/>coding / introns<br/>mapping_summary]
    TSV --> PLOT([fastCDS plot])
    PLOT --> STATIC[static figure<br/>.pdf / .png / .svg]
    PLOT --> INTER[interactive viewer<br/>.html: js or plotly]
    BEDS --> IGV[genome browser<br/>IGV / UCSC]
    TAB --> AN[your analysis<br/>pandas / stats]

    classDef cmd fill:#2f6db0,color:#ffffff,stroke:#1c4a7d,stroke-width:1px;
    classDef file fill:#eef2ff,color:#111111,stroke:#9aa7d0,stroke-width:1px;
    class INDEX,FETCH,MAP,PLOT cmd;
    class GTF,ZEN,IDX,BED,TSV,BEDS,TAB,STATIC,INTER,IGV,AN file;
```

```bash
# 1. Build an index (once per annotation)
fastCDS index --gtf my.gtf --out human.idx   # build from a GTF you already have
# Or download a pre-built index from Zenodo
fastCDS fetch human --out human.idx

# 2. Map your domain queries
fastCDS map \
    --index human.idx \
    --bed queries.bed --out-dir results --output all --threads 8

# 3. Plot a single domain - the --out extension picks the format
fastCDS plot \
    --isoform results/isoform_structure.tsv \
    --input-id TP53_DBD \
    --out tp53_dbd.pdf              # static figure (.pdf/.png/.svg)
#   --out tp53_dbd.html            # interactive viewer (vanilla JS by default)
#   --out tp53_dbd.html --engine plotly
```

Run `fastCDS fetch list` to see every target and source.

The same workflow from Python:

```python
import fastCDS as fc

# 1. Get an index (one-time)
idx = fc.build_index("my.gtf", out="human.idx")    # build from a GTF; Path-returning
# idx = fc.fetch_index("human")                    # or grab a pre-built one from Zenodo

# 2. Map queries
mapper = fc.Mapper(index=str(idx))
result = mapper.map_batch([
    {"protein_id": "ENSP00000269305", "aa_start": 102, "aa_end": 292, "domain_id": "TP53_DBD"},
])
result.summary       # one-row DataFrame
result.isoform       # plot-ready DataFrame

# 3. Plot - the out extension picks the format; engine picks the HTML renderer
fc.plot(result, input_id="TP53_DBD", out="tp53_dbd.pdf")                    # static figure
fc.plot(result, input_id="TP53_DBD", out="tp53_dbd.html")                   # interactive (vanilla JS)
fc.plot(result, input_id="TP53_DBD", out="tp53_dbd.html", engine="plotly")  # interactive (plotly)
```

Full reference: [Building an index](https://github.com/SotoLF/fastCDS/wiki/Index), [Mapping](https://github.com/SotoLF/fastCDS/wiki/Mapping), [Plotting](https://github.com/SotoLF/fastCDS/wiki/Plotting), [Python API](https://github.com/SotoLF/fastCDS/wiki/Python-API).

## Checking a run against sequence

fastCDS places residues using only the annotation. That is exact when the domain coordinates come from the same annotation's proteins (Ensembl/GENCODE ENSPs of the same release), because those proteins are translated from the reference genome. With other sources (RefSeq, whose transcripts follow the mRNA, or UniProt) the reference genome can disagree with the protein. `fastCDS validate` checks a finished run (any `--output`) against the genome plus the sequences you have:

```bash
# proteins: detect and report
fastCDS validate --results results/ --genome GRCh38.fa --proteins protein.faa.gz

# transcripts: detect, report and correct the coordinates
fastCDS validate --results results/ --genome GRCh38.fa --transcripts rna.fna.gz

# both: also check that each protein matches its transcript's translation
fastCDS validate --results results/ --genome GRCh38.fa --proteins protein.faa.gz --transcripts rna.fna.gz
```

| Input | Tables | What they say |
|---|---|---|
| `--proteins` | `validation_proteins.tsv`, `validation_domains.tsv` | translation of the reported bases vs the protein: `ok`, `substitution` (`R175W` = reference residue, position, genome residue), `frameshift`, `indel` (`diff_window_*` brackets it) |
| `--transcripts` | `validation_transcripts.tsv`, `transcript_differences.tsv`, `adjusted_domains.tsv`, `adjusted_domains.bed` | each mRNA aligned to its exons: every nucleotide difference placed on the genome (position, + strand genome and mRNA alleles, CDS/UTR, residue), and each domain's genomic blocks recomputed through the alignment (`ok`, `ok_substitutions`, `corrected`), with residues the genome encodes differently. With `--proteins` too, `corrected_vs_protein` checks the corrected coordinates against the protein |

The original outputs are never modified; corrected coordinates go to the `adjusted_*` files. Indels inside a repeat are placed at the 3'-most position (HGVS) and flagged `ambiguous_repeat`. Alternative start codons, selenocysteine and `X` residues are tolerated and noted.

For `--transcripts`, use the real mRNA sequences (RefSeq `rna.fna`, MANE `refseq_rna.fna`). `*_rna_from_genomic.fna` and Ensembl `cdna.all` are derived from the genome and will always agree with it. Runs made with `--output isoform` or `all` align whole transcripts (UTRs included); with `--output coding` only the CDS is aligned; with `introns`, `span` or `bed12`, pass `--index` and the structure is regenerated.

Inputs from different sources are checked before anything runs. If none of the run's chromosomes are in the genome (`chr1` vs `NC_000001.11`), pass `--chrom-alias` with NCBI's `*_assembly_report.txt` or a two-column name map. If none of the protein or transcript ids are in the FASTA, map them with `--id-map` / `--transcript-id-map`. A disagreement rate far above what real annotations show triggers a warning that the genome, GTF and sequences are probably from different assemblies or releases. The genome must be uncompressed (a `samtools faidx` index is used if present). For millions of domains, run `map` with `--batch-size` to bound its memory; `validate` writes its tables as it goes.

`fastCDS map` also explains queries it cannot resolve: when most query ids are missing from the index it reports what kind of ids the BED and the index contain (Ensembl, RefSeq, UniProt), and it exits with status 3 when nothing maps because the ids come from another annotation.

The summary also reports `cds_start_phase`, `cds_incomplete` (from `cds_start_NF`/`cds_end_NF` tags) and `n_short_introns`. The last one counts spaces between exons shorter than `--short-intron-nt` (default 30). In RefSeq these are genome bases missing from the mRNA (alignment gaps), so the structure tables report them as `feature_type` `gap`, not `intron`, and leave them out of `domain_introns.tsv` and the intron counts.

## Validation + benchmarks

- **100% agreement with ensembldb** on 5,000 stratified queries (9 strata covering single/multi-exon, both strands, codon-split, selenoproteins, incomplete CDS) - zero off-by-ones, zero structural mismatches.
- **~980x faster than ensembldb and ~4,560× faster than Ensembl REST** - measured *end-to-end*: total wall time from process start to all results written, including the one-time index load, over N = 10,000 queries on one thread (fastCDS 5,886 q/s vs ensembldb 6.0 q/s; REST at N = 1,000, the largest it finishes). The gap grows with N because fastCDS amortizes its ~1.5 s index load; the per-query mapping itself, once loaded, is faster still.
- See [Performance and benchmarking](https://github.com/SotoLF/fastCDS/wiki/Performance-and-Benchmarking) for the full benchmark details and scaling results. Reproduce via [`reproduce_benchmarking_figures/benchmarks/README.md`](reproduce_benchmarking_figures/benchmarks/README.md).

## Notebooks

Worked examples under [`tutorial/`](tutorial/) - each opens in [Colab](https://colab.research.google.com/github/SotoLF/fastCDS) or [nbviewer](https://nbviewer.org/github/SotoLF/fastCDS). They reproduce the manuscript's example analyses; see [`reproduce_benchmarking_figures/README.md`](reproduce_benchmarking_figures/README.md) and [`reproduce_isoform_figures/README.md`](reproduce_isoform_figures/README.md) for run order.

| Notebook | What it covers |
|---|---|
| [`walkthrough_end_to_end.ipynb`](tutorial/walkthrough_end_to_end.ipynb) ([view on nbviewer](https://nbviewer.org/github/SotoLF/fastCDS/blob/main/tutorial/walkthrough_end_to_end.ipynb)) | Zero-to-figure tour: `fetch_index` -> BED prep -> `map_batch` -> all plot styles. The interactive HTML viewers only render on **nbviewer**, not GitHub. |
| [`reproduce_isoform_figures/`](reproduce_isoform_figures/) | Maps Pfam domains from each source isoform onto alternative isoforms and measures domain retention (intact, skipped, or trimmed). This reproduces **Figure 1C-F**. |
| [`software_comparison.ipynb`](reproduce_benchmarking_figures/notebooks/software_comparison.ipynb) | **Accuracy + speed**: per-category agreement vs `ensembldb` / GenomicFeatures / TransVar / Ensembl REST (Table S1), and throughput + RSS vs ensembldb / GenomicFeatures / geneplot / REST (Table S2), on the same human set. |
| [`scaling_and_ram.ipynb`](reproduce_benchmarking_figures/notebooks/scaling_and_ram.ipynb) | fastCDS measured against itself (not other tools): wall-clock + peak-RSS scaling curves, OpenMP speedup, and the `--batch-size` RAM cap at N = 1 M. |

## Citation

A formal citation will land when the accompanying manuscript is posted. Until then, please cite the repository URL: <https://github.com/SotoLF/fastCDS>. See also [`CITATION.cff`](CITATION.cff).

## License

MIT - see [LICENSE](LICENSE).

## Maintainers

- **Owner**: Luis F. Soto Ugaldi ([@SotoLF](https://github.com/SotoLF))
- **Collaborator**: George D. Muñoz Esquivel ([@george123ya](https://github.com/george123ya))

Issues and pull requests welcome.
