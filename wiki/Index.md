# Building an index (`fastCDS fetch`, `fastCDS index`)

`fastCDS map` reads a compact binary index (`.idx`) of your genome annotation. Build or download it once per annotation and reuse it for all future runs.

Pick **one** of the two options below.

---

## Option A: Download a pre-built index

Use `fastCDS fetch` to download a verified index from Zenodo. No GTF download or build step is needed.

```bash
fastCDS fetch list                      # list all available indexes
fastCDS fetch human --out human.idx     # GENCODE human v49 (GRCh38)
fastCDS fetch mouse --out mouse.idx     # GENCODE mouse vM34 (GRCm39)
fastCDS fetch yeast --out yeast.idx     # NCBI RefSeq yeast R64
```

If you omit `--out`, the index is saved to `~/.cache/fastCDS/<target>.idx` and its path is printed to stdout. Running the command again reuses the cached file; add `--force` to re-download.

### Available pre-built indexes

| Target | File | Size | Annotation |
|---|---|---:|---|
| `human` | `gencode_v49_human.idx` | ~298 MB | GENCODE v49 (GRCh38) — recommended for most human runs |
| `mouse` | `gencode_vM34_mouse.idx` | ~73 MB | GENCODE vM34 (GRCm39) |
| `mouse-vm25` | `gencode_vM25_mouse.idx` | ~72 MB | GENCODE vM25 (GRCm38 / mm10) |
| `human-v115` | `ensembl_v115_human.idx` | ~265 MB | Ensembl 115 (GRCh38) |
| `human-v95` | `ensembl_v95_human.idx` | ~92 MB | Ensembl 95 (matches TransVar) |
| `human-v86` | `ensembl_v86_human.idx` | ~87 MB | Ensembl 86 (matches `EnsDb.Hsapiens.v86`) |
| `yeast` | `refseq_R64_yeast.idx` | ~1.4 MB | NCBI RefSeq *S. cerevisiae* R64 |

In Python:

```python
import fastCDS as fc
idx = fc.fetch_index("human")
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

### Annotation dialects and IDs

- GENCODE, Ensembl, and RefSeq attribute differences (`gene_name` vs `gene`, `MANE_Select` vs `MANE Select`, GFF3 parent-child hierarchy) are handled automatically.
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
