# Tutorials and notebooks

Start with the copy-paste example below, then open the Jupyter notebooks in the repository for worked analyses.

---

## Copy-paste quickstart

From zero to a mapped TP53 DNA-binding domain figure in four commands:

```bash
# 1. Download a pre-built human index (cached in ~/.cache/fastCDS/hsapiens_grch38_gencode49.idx)
fastCDS fetch hsapiens_grch38_gencode49

# 2. Write a one-line query file
printf 'ENSP00000269305\t102\t292\tTP53_DBD\n' > queries.bed

# 3. Map the domain onto its genomic exons, introns, and UTRs
fastCDS map --index ~/.cache/fastCDS/hsapiens_grch38_gencode49.idx --bed queries.bed --out-dir results

# 4. Plot as PDF and as an interactive HTML viewer
fastCDS plot --isoform results/isoform_structure.tsv --input-id TP53_DBD --out tp53.pdf
fastCDS plot --isoform results/isoform_structure.tsv --input-id TP53_DBD --out tp53.html
```

The same workflow in Python:

```python
import fastCDS as fc

idx = fc.fetch_index("hsapiens_grch38_gencode49")
mapper = fc.Mapper(index=idx)
result = mapper.map_batch([
    {"protein_id": "ENSP00000269305", "aa_start": 102, "aa_end": 292, "domain_id": "TP53_DBD"},
])
fc.plot(result, input_id="TP53_DBD", out="tp53.pdf")
```

---

## Notebooks

All notebooks live in the repository and can be viewed on [nbviewer](https://nbviewer.org/github/SotoLF/fastCDS) (recommended for interactive HTML viewers) or run in [Google Colab](https://colab.research.google.com/github/SotoLF/fastCDS). The archived benchmark inputs, scripts, and processed tables are also deposited on Zenodo ([10.5281/zenodo.25391504](https://doi.org/10.5281/zenodo.25391504)).

| Notebook / folder | What it covers |
|---|---|
| [`tutorial/walkthrough_end_to_end.ipynb`](https://github.com/SotoLF/fastCDS/blob/main/tutorial/walkthrough_end_to_end.ipynb) ([nbviewer](https://nbviewer.org/github/SotoLF/fastCDS/blob/main/tutorial/walkthrough_end_to_end.ipynb)) | Full guided tour: `fetch_index`, preparing queries from Pfam/InterProScan/UniProt, `map_batch`, and every static and interactive plot style |
| [`reproduce_isoform_results/`](https://github.com/SotoLF/fastCDS/tree/main/reproduce_isoform_results) | Projects Pfam domains across complete-CDS human isoforms and analyzes domain fates, exon architecture, frame preservation, and ClinVar pathogenicity across Pfam clans (Figures 1C–F and Supplementary) |
| [`reproduce_benchmark_accuracy/notebooks/`](https://github.com/SotoLF/fastCDS/tree/main/reproduce_benchmark_accuracy/notebooks) | Multi-tool GRCh38 accuracy benchmark (69,457 concordant + 176 discordant transcripts / 20,566 tiles) and TransVar/cross-reference diagnostics |
| [`reproduce_benchmark_speed/notebooks/speed_and_memory_benchmark.ipynb`](https://github.com/SotoLF/fastCDS/blob/main/reproduce_benchmark_speed/notebooks/speed_and_memory_benchmark.ipynb) | End-to-end runtime and peak RAM scaling up to 1 million queries across Laptop (16 GB) and HPC (64 GB) profiles, thread/batch-size grids, and all four `fastCDS` modes |
| [`reproduce_grch37_grch38_results/`](https://github.com/SotoLF/fastCDS/tree/main/reproduce_grch37_grch38_results) | Genome-wide RefSeq accuracy evaluation of `map` and `validate` on GRCh38 and GRCh37 against NCBI transcript alignments |

---

Next step: [Performance and benchmarking](Performance-and-Benchmarking).
