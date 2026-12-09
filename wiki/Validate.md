# Validating coordinates (`fastCDS validate`)

<p align="center">
  <img alt="How fastCDS validate adjusts domain coordinates using mRNA-genome alignment"
       src="images/validate_alignment.gif" width="840">
  <br>
  <em>How <code>fastCDS validate</code> detects an mRNA-genome insertion and shifts domain coordinates onto the true coding bases.</em>
</p>

`fastCDS validate` checks a finished `fastCDS map` run against the reference genome and your protein or mRNA sequences, and corrects genomic coordinates whenever the transcript differs from the genome. It never modifies your original `map` outputs.

---

## When to run validate

- **Ensembl / GENCODE proteins** (same release as your GTF): proteins are translated directly from the reference genome, so `fastCDS map` is already exact. `validate --proteins` is still useful as a quick sanity check.
- **RefSeq or UniProt proteins**: sequences come from curated mRNAs that can differ from the reference assembly (substitutions, insertions, or deletions). Run `validate` with `--transcripts` (or `--alignments`) to detect those differences and shift coordinates onto the right genomic bases.

---

## Common commands

### 1. Check coordinates against proteins

```bash
fastCDS validate \
    --results results/ \
    --genome GRCh38.fa \
    --proteins protein.faa.gz
```

Translates the bases reported by `map` and checks whether they match each protein sequence.

### 2. Check and correct coordinates using mRNAs

```bash
fastCDS validate \
    --results results/ \
    --genome GRCh38.fa \
    --proteins protein.faa.gz \
    --transcripts rna.fna.gz
```

Aligns each mRNA to its annotated exons, lists every mRNA/genome difference, and shifts affected domain coordinates.

### 3. Use existing alignments (recommended for RefSeq)

```bash
fastCDS validate \
    --results results/ \
    --genome GRCh38.fa \
    --proteins protein.faa.gz \
    --transcripts rna.fna.gz \
    --alignments knownrefseq_alns.bam modelrefseq_alns.bam \
    --threads 8
```

Uses NCBI's RefSeq transcript alignments (or any spliced BAM/SAM such as `minimap2 -ax splice --eqx`) instead of aligning internally. With `--proteins`, this also recovers queries that fell beyond the annotated GTF CDS length.

---

## Options

| Flag | What it does |
|---|---|
| `--results DIR` | Output directory from `fastCDS map` (any `--output` mode) |
| `--genome FASTA` | Uncompressed reference genome FASTA (uses `.fai` if present) |
| `--proteins FASTA` | Protein FASTA (`pep.all`, `protein.faa`, UniProt; may be `.gz`) |
| `--transcripts FASTA` | Real mRNA FASTA (e.g. RefSeq `rna.fna`; may be `.gz`) |
| `--alignments BAM...` | One or more spliced BAM/SAM alignments to use instead of internal alignment |
| `--out-dir DIR` | Where to write validation files (default: inside `--results`) |
| `--threads N` | Parallel worker processes for transcript alignment (default: `1`) |
| `--chrom-alias FILE` | Chromosome name map (NCBI `*_assembly_report.txt` or 2-column TSV, e.g. `chr1` to `NC_000001.11`) |
| `--id-map FILE` | 2-column TSV mapping run `protein_id` to protein FASTA ID (useful for UniProt) |
| `--transcript-id-map FILE` | 2-column TSV mapping run `transcript_id` to mRNA FASTA ID |
| `--index FILE` / `--gtf FILE` | Override the annotation recorded in `run_metadata.json` |
| `--no-placements` | Skip checking alternate contig placements (PAR, alt loci, fix patches) |
| `--genetic-code ID` | NCBI genetic code ID for nuclear chromosomes (default: `1`, Standard) |
| `--mito-genetic-code ID` | NCBI genetic code ID for mitochondrial contigs (default: `2`, Vertebrate Mitochondrial) |
| `--mito-contig NAME` | Additional contig name(s) that use `--mito-genetic-code` (repeatable) |
| `--allow-internal-recovery` | Allow recovering `domain_beyond_protein_length` queries using internal alignment when `--alignments` is not given |

---

## Output files

| File | Contents |
|---|---|
| `validation_summary.tsv` | One row per domain query: original blocks, protein check (`ok`, `substitution`, `indel`), and corrected blocks (`unchanged`, `adjusted`, `recovered`, `no_coordinates`) |
| `validation_summary.bed` | Corrected domain blocks as a color-coded BED12 track (grey = unchanged, red = adjusted, blue = recovered, orange = needs review) |
| `validation_transcripts.tsv` | One row per transcript: full-CDS protein check, mRNA/genome comparison, alignment source, and alternate placement counts |
| `validation_differences.tsv` | Every nucleotide difference between the mRNA and the genome, in both genomic and protein coordinates |
| `validation_transcripts_placements.tsv` / `validation_summary_placements.tsv` | Results for alternate contig placements (PAR, alt loci, fix patches), unless `--no-placements` is set |
| `validation_metadata.json` | Inputs, parameters, and counts for the validation run |

For complete column-by-column definitions, see [docs/VALIDATE_TABLES.md](https://github.com/SotoLF/fastCDS/blob/main/docs/VALIDATE_TABLES.md).

---

## Practical notes

- **Uncompressed genome FASTA:** Decompress the genome (`gunzip -k genome.fa.gz`) and optionally index it with `samtools faidx` for faster loading. Protein and mRNA FASTAs can stay `.gz`-compressed.
- **Use real mRNAs, not genome-derived cDNA:** Pass RefSeq `rna.fna` (or MANE `refseq_rna.fna`). Files like `*_rna_from_genomic.fna` or Ensembl `cdna.all` are cut straight from the reference genome and will not show real mRNA/genome differences.
- **Alternate placements:** When the run's annotation is available, `validate` automatically checks alternate placements (such as RefSeq fix patches where a gene matches the patch even if it differs from the primary chromosome). Pass `--no-placements` to skip this step.
- **Annotation lookup:** By default, `validate` reads the index or GTF recorded in `run_metadata.json`. If the file was moved, pass `--index` (or a plain `--gtf`).

---

Next step: [Plotting](Plotting).
