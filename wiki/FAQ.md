# FAQ

### Why does `fastCDS fetch` say "using cached index"?
`fastCDS fetch` stores downloaded indexes under `~/.cache/fastCDS/` and reuses them on later runs. Pass `--force` to download a fresh copy.

### Can I index `.gtf.gz` or `.gff3` files directly?
Yes. `fastCDS index` and `fastCDS map --gtf` read plain and `.gz`-compressed GTF and GFF3 files directly (no need to decompress first).

### Why does my row have `cds_length_mismatch = true`?
The transcript's CDS length is not a multiple of 3 and it is not marked as 3'-incomplete in the GTF. Common biological causes are selenoproteins (UGA read as Sec), programmed stop-codon readthrough, or an unannotated incomplete CDS. `cds_nt_remainder` (`1` or `2`) shows the leftover bases; the coordinates are still written.

### Why did a query fail with `no_CDS_for_protein`?
You queried a transcript ID that has no CDS in the annotation (for example, a lncRNA or non-coding transcript). It is written to `unmapped_domains.tsv`.

### When do I need `fastCDS validate`?
If you map Ensembl or GENCODE proteins against the matching GTF, `fastCDS map` is already exact. If your coordinates come from RefSeq or UniProt proteins, the mRNA can differ from the reference genome — run [Validating coordinates](Validate) with `--proteins` and `--transcripts` (or `--alignments`) to detect differences and adjust coordinates.

### How do I build queries from Pfam, InterProScan, or UniProt?
Use `fastCDS.prepare.from_pfam()`, `from_interproscan()`, or `from_uniprot_features()` in Python (see [Python API](Python-API#preparing-queries-from-domain-databases)), or the CLI scripts in [`parsing/`](https://github.com/SotoLF/fastCDS/tree/main/parsing).

### How are codons split across exon boundaries handled?
fastCDS tracks cumulative CDS nucleotide positions across exons, so 1+2 and 2+1 split codons map to the exact bases on both bordering exons.

### Where are MANE Select and Ensembl canonical flags?
Every TSV includes `is_mane_select` and `is_ensembl_canonical` (`true`, `false`, or `NA` when the annotation does not use that tag). RefSeq uses `MANE Select` (no `Ensembl_canonical` tag).

### My plot shows no UTRs
Check two things:
1. Make sure you passed `isoform_structure.tsv` (not `domain_cds_segments.tsv`, which only contains CDS rows).
2. Make sure `--no-utr` is not set (or check **Show UTRs** in the interactive viewer).

### My gene has very long introns and tiny exons in the plot
Pass `--compact-genomic` for static plots, or switch to **Compact** mode in the interactive viewer.

### Why is the Plotly HTML file much larger than the default HTML file?
Plotly embeds or loads a full charting library. Use the default `js` engine (`--out fig.html`) for a ~40 KB offline standalone file.

### Does fastCDS run on Windows?
There is no native Windows wheel. Run fastCDS inside [WSL](https://learn.microsoft.com/windows/wsl/install) (Windows Subsystem for Linux), where pip and conda installs work just like on Linux.

### How do I cite fastCDS?
Until the manuscript is published, please cite the repository: <https://github.com/SotoLF/fastCDS> (see [`CITATION.cff`](https://github.com/SotoLF/fastCDS/blob/main/CITATION.cff)).

### Where do I report a bug or contribute?
Open an issue or pull request on [GitHub](https://github.com/SotoLF/fastCDS/issues). Include the exact command and a small example GTF/BED snippet if reporting a bug.
