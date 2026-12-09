# Tutorials and notebooks

Start with the copy-paste example below, then open the Jupyter notebooks in the repository for worked analyses.

---

## Copy-paste quickstart

From zero to a mapped TP53 DNA-binding domain figure in four commands:

```bash
# 1. Download a pre-built human index (cached in ~/.cache/fastCDS/human.idx)
fastCDS fetch human

# 2. Write a one-line query file
printf 'ENSP00000269305\t102\t292\tTP53_DBD\n' > queries.bed

# 3. Map the domain onto its genomic exons, introns, and UTRs
fastCDS map --index ~/.cache/fastCDS/human.idx --bed queries.bed --out-dir results

# 4. Plot as PDF and as an interactive HTML viewer
fastCDS plot --isoform results/isoform_structure.tsv --input-id TP53_DBD --out tp53.pdf
fastCDS plot --isoform results/isoform_structure.tsv --input-id TP53_DBD --out tp53.html
```

The same workflow in Python:

```python
import fastCDS as fc

idx = fc.fetch_index("human")
mapper = fc.Mapper(index=idx)
result = mapper.map_batch([
    {"protein_id": "ENSP00000269305", "aa_start": 102, "aa_end": 292, "domain_id": "TP53_DBD"},
])
fc.plot(result, input_id="TP53_DBD", out="tp53.pdf")
```

---

## Notebooks

All notebooks live in the repository and can be viewed on [nbviewer](https://nbviewer.org/github/SotoLF/fastCDS) (recommended for interactive HTML viewers) or run in [Google Colab](https://colab.research.google.com/github/SotoLF/fastCDS).

| Notebook / folder | What it covers |
|---|---|
| [`tutorial/walkthrough_end_to_end.ipynb`](https://github.com/SotoLF/fastCDS/blob/main/tutorial/walkthrough_end_to_end.ipynb) ([nbviewer](https://nbviewer.org/github/SotoLF/fastCDS/blob/main/tutorial/walkthrough_end_to_end.ipynb)) | Full guided tour: `fetch_index`, preparing queries from Pfam/InterProScan/UniProt, `map_batch`, and every static and interactive plot style |
| [`reproduce_isoform_figures/`](https://github.com/SotoLF/fastCDS/tree/main/reproduce_isoform_figures) | Projects Pfam domains from reference isoforms onto alternative isoforms of each gene and scores whether domains stay intact, trimmed, or skipped |
| [`reproduce_benchmarking_figures/notebooks/software_comparison.ipynb`](https://github.com/SotoLF/fastCDS/blob/main/reproduce_benchmarking_figures/notebooks/software_comparison.ipynb) | Accuracy and speed comparisons against ensembldb, GenomicFeatures, TransVar, geneplot, and Ensembl REST |
| [`reproduce_benchmarking_figures/notebooks/scaling_and_ram.ipynb`](https://github.com/SotoLF/fastCDS/blob/main/reproduce_benchmarking_figures/notebooks/scaling_and_ram.ipynb) | Runtime and memory scaling up to 1 million queries, thread speedup, and `--batch-size` memory limits |
| [`benchmark_genome_wide/`](https://github.com/SotoLF/fastCDS/tree/main/benchmark_genome_wide) | Genome-wide RefSeq accuracy evaluation of `map` and `validate` on GRCh38 and GRCh37 against NCBI transcript alignments |

---

Next step: [Performance and benchmarking](Performance-and-Benchmarking).
