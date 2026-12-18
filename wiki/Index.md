# Building an index (`fastCDS fetch`, `fastCDS index`)

`fastCDS map` reads a compact binary index (`.idx`) of your genome annotation. Build or download it once per annotation and reuse it for all future runs.

Pick **one** of the two options below.

---

## Option A: Download a pre-built index

`fastCDS fetch` downloads a SHA-256–verified v6 index from Zenodo ([10.5281/zenodo.25389413](https://doi.org/10.5281/zenodo.25389413), v1: [25389414](https://zenodo.org/records/25389414)). Names follow `<species>_<assembly>_<source>` so you always know which genome build and annotation you are getting:

```bash
fastCDS fetch list                                             # list all available indexes
fastCDS fetch hsapiens_grch38_gencode49 --out human.idx        # Homo sapiens, GRCh38, GENCODE v49
fastCDS fetch hsapiens_grch38_refseq --out human_refseq.idx    # Homo sapiens, GRCh38.p14, NCBI RefSeq
fastCDS fetch mmusculus_grcm39_gencodeM34 --out mouse.idx      # Mus musculus, GRCm39, GENCODE vM34
fastCDS fetch athaliana_tair10_ensembl62 --out arabidopsis.idx # Arabidopsis thaliana, TAIR10, Ensembl Plants 62
fastCDS fetch ecoli_k12_refseq --out ecoli.idx                 # E. coli K-12 MG1655, ASM584v2, RefSeq
```

Without `--out`, the index is cached under `~/.cache/fastCDS/<target>.idx` and its path is printed to stdout. Add `--force` to re-download. Older short names (`human`, `human-v115`, `mouse`, `mouse-vm25`, `yeast`) still work as aliases.

### Available pre-built v6 indexes

| Target | Organism | Assembly | Annotation | Size (v6) |
|---|---|---|---|---:|
| `hsapiens_grch38_gencode49` | *Homo sapiens* | GRCh38 | GENCODE v49 | 130.7 MB |
| `hsapiens_grch38_ensembl115` | *Homo sapiens* | GRCh38 | Ensembl 115 | 129.1 MB |
| `hsapiens_grch38_refseq` | *Homo sapiens* | GRCh38.p14 | NCBI RefSeq (`RS_2025_08`) | 77.5 MB |
| `mmusculus_grcm39_gencodeM34` | *Mus musculus* | GRCm39 | GENCODE vM34 | 33.6 MB |
| `mmusculus_grcm38_gencodeM25` | *Mus musculus* | GRCm38 / mm10 | GENCODE vM25 | 33.1 MB |
| `drerio_grcz11_ensembl115` | *Danio rerio* | GRCz11 | Ensembl 115 | 19.7 MB |
| `dmelanogaster_bdgp6_ensembl115` | *Drosophila melanogaster* | BDGP6.54 | Ensembl 115 | 8.6 MB |
| `celegans_wbcel235_ensembl115` | *Caenorhabditis elegans* | WBcel235 | Ensembl 115 | 8.6 MB |
| `athaliana_tair10_ensembl62` | *Arabidopsis thaliana* | TAIR10 | Ensembl Plants 62 | 11.4 MB |
| `scerevisiae_r64_refseq` | *Saccharomyces cerevisiae* | R64 | NCBI RefSeq (`GCF_000146045.2`) | 0.7 MB |
| `ecoli_k12_refseq` | *Escherichia coli* K-12 | ASM584v2 | NCBI RefSeq (`GCF_000005845.2`) | 0.4 MB |

In Python:

```python
import fastCDS as fc
idx = fc.fetch_index("hsapiens_grch38_gencode49")
```

---

## Option B: Build from a GTF or GFF3

If you need another species, release, or a custom annotation, build the index locally with `fastCDS index`.

fastCDS reads **GENCODE**, **Ensembl**, and **NCBI RefSeq** annotations in **GTF or GFF3** format, either plain or `.gz`-compressed.

### 1. Get an annotation file

- **GENCODE** (human, mouse): <https://www.gencodegenes.org/>
- **Ensembl** (any species): <https://www.ensembl.org/info/data/ftp/index.html>
- **NCBI RefSeq**: NCBI Genomes FTP (`*_genomic.gtf.gz` or `*_genomic.gff.gz`)

```bash
curl -O https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_49/gencode.v49.primary_assembly.annotation.gtf.gz
```

### 2. Build the index

```bash
fastCDS index --gtf gencode.v49.primary_assembly.annotation.gtf.gz --out human.idx
```

| Flag | Meaning |
|---|---|
| `--gtf FILE` | Input annotation (`.gtf`, `.gtf.gz`, `.gff3`, or `.gff3.gz`) |
| `--out FILE` | Output `.idx` path (`--index` is an alias) |
| `--verbose` | Print extra progress details to stderr |

In Python:

```python
import fastCDS as fc
idx = fc.build_index("gencode.v49.primary_assembly.annotation.gtf.gz", out="human.idx")
```

### Annotation dialects, non-model species, and IDs

- GENCODE, Ensembl, Ensembl Plants, and RefSeq annotations (GTF or GFF3, plain or `.gz`) work out of the box.
- Any non-model or *de novo* annotation (BRAKER, MAKER, AUGUSTUS, Liftoff) works as long as it has `CDS` rows with coordinates, strand, phase, and `transcript_id` (GTF) or `ID`/`Parent` links (GFF3). Add `exon` rows if you also want UTRs and introns in `isoform_structure.tsv` and plots.
- Numeric version suffixes (such as `.4`) are stripped during lookup, so versioned and unversioned IDs match each other.
- Index files are versioned (current format: v6). Older v3–v5 indexes still load; rebuild them if you upgraded from fastCDS 2.4.0 to get full RefSeq incomplete-CDS tags and faster loading (see [MIGRATING_FROM_2.4.0.md](https://github.com/SotoLF/fastCDS/blob/main/docs/MIGRATING_FROM_2.4.0.md)).

---

## Custom proteins

To map proteins that are not in the reference annotation (transgenes, novel ORFs, curated isoforms), add them to a GTF before indexing.

### Merge two GTFs

```bash
cat reference.gtf custom_proteins.gtf > combined.gtf
fastCDS index --gtf combined.gtf --out combined.idx
```

Keep every `transcript_id` unique across the combined file.

### Add custom proteins from a simple TSV

If you only have a table of genomic blocks, `parsing/append_custom_proteins.py` converts it into GTF lines with strand-aware exon numbering:

```text
protein_id   transcript_id   gene_id  gene_name  chrom  strand  blocks
NP_NOVEL_1   NM_NOVEL_1      G_NOV1   NOVEL_1    chr1   +       100-150;200-280;350-410
NP_NOVEL_2   NM_NOVEL_2      G_NOV2   NOVEL_2    chr1   -       5000-5100;4800-4900;4600-4700
```

- `blocks`: semicolon-separated `start-end` coordinates (1-based inclusive).
- Append the script's output to a copy of your reference GTF and index it:

```bash
cp reference.gtf combined.gtf
python3 parsing/append_custom_proteins.py --in my_custom_proteins.tsv >> combined.gtf
fastCDS index --gtf combined.gtf --out combined.idx
```

Use `--source-tag NAME` to set the GTF source column (default `custom`).

---

Next step: [Mapping](Mapping).
