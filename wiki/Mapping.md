# Mapping (`fastCDS map`)

`fastCDS map` converts protein amino-acid coordinates into genomic CDS, UTR, and intron coordinates using an index (from [Building an index](Index)) or an annotation file directly.

```bash
fastCDS map --index human.idx --bed queries.bed --out-dir results --threads 8
```

For very large runs (hundreds of thousands or millions of queries), add `--batch-size 10000` to keep memory low.

---

## Input query file

`--bed` takes a plain-text table (tab-separated or whitespace-separated). Blank lines and lines starting with `#` are ignored.

```text
# Query with a domain (protein or transcript ID, with or without version)
ENSP00000269305      102   292   TP53_DBD   optional_note
ENST00000269305.9    102   292   TP53_DBD   # gives the same result as the line above

# Query without a domain (whole-transcript structure only)
ENSP00000418960
```

| Column | Required | Meaning |
|---|---|---|
| 1 | Yes | Protein ID (`ENSP*`, `NP_*`) or transcript ID (`ENST*`, `NM_*`). Numeric version suffixes (`.4`) are stripped automatically; placement suffixes such as `_1` or `_PAR_Y` are preserved. |
| 2 | No | `aa_start` (1-based inclusive). Omit columns 2–3 (or set both to `0`) to get the whole transcript structure with no domain. |
| 3 | No | `aa_end` (1-based inclusive). Must satisfy `1 <= aa_start <= aa_end`. |
| 4 | No | `domain_id` (written as `input_id` in outputs). Defaults to `id:aa_start-aa_end` (or `id` when no range is given). Multiple rows may share the same label. |
| 5+ | No | Ignored (free metadata columns). |

**Notes:**
- A protein ID and its matching transcript ID produce identical coordinates; `input_id_type` records which one you gave.
- Invalid ranges (such as `aa_start > aa_end` or non-numeric values) are recorded in `unmapped_domains.tsv` as `invalid_aa_range`, and the rest of the batch continues.
- Need to convert Pfam, InterProScan, or UniProt files into queries? See [Python API](Python-API#preparing-queries-from-domain-databases) or the scripts in [`parsing/`](https://github.com/SotoLF/fastCDS/tree/main/parsing).

---

## Output modes

Every `--output` mode describes the same mapping from a different angle. The default is `--output all`.

<p align="center">
  <img alt="Protein domain mapped onto transcript exon, intron, and UTR structure"
       src="images/output_map.png" width="620">
</p>

| `--output` | Question answered | Files written |
|---|---|---|
| `coding` | Which CDS segments code the domain? | `domain_cds_segments.tsv`, `domain_cds_segments.bed` |
| `introns` | Which introns fall inside the domain span? | `domain_introns.tsv`, `domain_introns.bed` |
| `span` | What is the single genomic span of the domain (introns included)? | `domain_span_with_introns.tsv`, `domain_span_with_introns.bed` |
| `isoform` | How is the full transcript structured (UTRs, CDS, introns)? | `isoform_structure.tsv`, `isoform_structure.bed` |
| `all` (default) | All of the above | All 4 pairs above + `domain_blocks.bed` |

**Always written in every mode:** `domain_mapping_summary.tsv`, `run_metadata.json`, and (if any query fails) `unmapped_domains.tsv`.

**Extra flag `--bed12`:** Adds `domain_blocks.bed` (an IGV/UCSC-ready BED12 track) to any `--output` mode. `--output all` always includes it.

### Coding segments (`--output coding`)

<p align="center"><img alt="Coding output: CDS segments overlapping the domain" src="images/output_coding.png" width="560"></p>

- `domain_cds_segments.tsv`: every CDS segment of the transcript, labeled `coding_overlap` or `no` in `overlaps_domain`.
- `domain_cds_segments.bed`: only the CDS pieces that code the domain.

```bash
fastCDS map --index human.idx --bed queries.bed --out-dir results --output coding
```

### Introns (`--output introns`)

<p align="center"><img alt="Introns output: introns inside the domain span" src="images/output_introns.png" width="560"></p>

- `domain_introns.tsv`: every intron of the transcript, labeled `inside_domain_genomic_span` or `no`.
- `domain_introns.bed`: only the introns between domain-coding segments.

```bash
fastCDS map --index human.idx --bed queries.bed --out-dir results --output introns
```

### Genomic span (`--output span`)

<p align="center"><img alt="Span output: genomic envelope from first to last coding base" src="images/output_span.png" width="560"></p>

- `domain_span_with_introns.bed` / `.tsv`: one row per domain from its first coding base to its last, including introns in between.

```bash
fastCDS map --index human.idx --bed queries.bed --out-dir results --output span
```

### Full transcript structure (`--output isoform`)

<p align="center"><img alt="Isoform output: full transcript structure with domain highlighted" src="images/output_isoform.png" width="560"></p>

- `isoform_structure.tsv`: one row per feature (`five_prime_UTR`, `CDS`, `three_prime_UTR`, `intron`). CDS segments partially covered by the domain are split into overlapping and non-overlapping rows with a ready-to-plot `plot_group` column. This is the input for [Plotting](Plotting).
- `isoform_structure.bed`: one BED12 row per mapped query showing the full transcript (exons as blocks, CDS as the thick region).

```bash
fastCDS map --index human.idx --bed queries.bed --out-dir results --output isoform
```

### BED12 domain track (`--bed12`)

`domain_blocks.bed` writes one red BED12 row per domain: the genomic span is `chromStart..chromEnd` and the blocks are the exact CDS slices that code the domain. Load it directly into IGV or UCSC.

```bash
fastCDS map --index human.idx --bed queries.bed --out-dir results --output coding --bed12
```

---

## Output files and columns

### Coordinate conventions

| File type | Coordinate system |
|---|---|
| `*.tsv` | 1-based inclusive (matches GTF) |
| `*.bed` | 0-based half-open (standard BED; `start` is 1 less than TSV) |

`NA` means a column does not apply to that row (for example, amino-acid columns on an intron row).

### `domain_mapping_summary.tsv`

One row per input query (including unmapped ones).

| Column(s) | Meaning |
|---|---|
| `input_id`, `input_id_type` | Query label and whether the ID matched as `protein`, `transcript`, or `NA` |
| `protein_id`, `transcript_id`, `gene_id`, `gene_name` | Resolved IDs from the annotation (version suffix stripped) |
| `chrom`, `strand` | Chromosome and strand (`+` or `-`) |
| `aa_start`, `aa_end`, `requested_length_nt` | Requested residue range and requested bases (`3 * length`) |
| `mapped_length_nt` | Bases successfully projected onto the annotated CDS |
| `map_completeness` | `complete`, `partial`, `unmapped`, or `structure_only` |
| `map_incomplete_reason` | `-` when complete; `gtf_incomplete` when partial; failure reason when unmapped |
| `mapped_genomic_start`, `mapped_genomic_end` | Genomic span of the mapped domain (1-based, introns included) |
| `n_coding_segments` | Number of CDS segments coding the domain |
| `gtf_protein_length_aa` | Protein length implied by the GTF CDS |
| `cds_start_phase` | Reading-frame phase (`0`, `1`, `2`) of the first CDS segment |
| `cds_incomplete` | Annotation completeness: `no`, `start`, `end`, `both`, `internal`, or `NA` |
| `cds_length_mismatch`, `cds_nt_remainder` | Flags a CDS whose length is not a multiple of 3 (outside annotated 3'-incomplete models) |
| `is_mane_select`, `is_ensembl_canonical` | `true`, `false`, or `NA` if the annotation does not include that tag |
| `is_single_cds_segment` | `true` if the domain sits in a single CDS segment |
| `n_introns_spanned`, `spanned_intron_nt` | Count and total length of introns inside the domain span |
| `fraction_domain_in_largest_cds_segment` | Largest fraction of `requested_length_nt` coded by a single CDS segment |

### Feature TSVs (`isoform_structure.tsv`, `domain_cds_segments.tsv`, `domain_introns.tsv`)

All three tables share the same 26 columns:

| Column(s) | Meaning |
|---|---|
| `input_id`, `protein_id`, `transcript_id`, `gene_id`, `gene_name`, `chrom`, `strand` | Query and transcript identity |
| `is_mane_select`, `is_ensembl_canonical` | Transcript tags (`true`, `false`, `NA`) |
| `feature_type` | `five_prime_UTR`, `CDS`, `three_prime_UTR`, or `intron` |
| `feature_id`, `feature_part` | Stable translation-order ID (e.g. `CDS_2`) and piece index (`1..K`) when a CDS is split at a domain boundary |
| `gtf_exon_number` | Exon number from the GTF (`NA` for introns) |
| `feature_genomic_start`, `feature_genomic_end`, `feature_length_nt` | 1-based genomic span and length |
| `feature_order_genomic`, `feature_order_transcript` | Position along the chromosome and in 5'-to-3' transcript order |
| `cds_nt_start`, `cds_nt_end`, `aa_start_encoded`, `aa_end_encoded` | CDS-relative nucleotide and amino-acid range (`NA` on UTRs/introns) |
| `overlaps_domain` | `coding_overlap`, `inside_domain_genomic_span`, `no`, or `NA` |
| `fraction_of_domain_in_cds_segment` | Share of the requested domain coded by this row |
| `fraction_of_cds_segment_in_domain` | Share of the whole CDS segment covered by the domain |
| `plot_group` | Ready-to-color category (`CDS_domain`, `CDS_no_domain`, `intron_domain_span`, `five_prime_UTR`, `three_prime_UTR`, `intron`) |

### `domain_span_with_introns.tsv`

One row per mapped domain with `input_id`, `protein_id`, `transcript_id`, `gene_id`, `gene_name`, `chrom`, `strand`, `aa_start`, `aa_end`, `span_genomic_start`, and `span_genomic_end`.

### `unmapped_domains.tsv` and exit codes

Written only if at least one query fails. Columns: `input_id`, `protein_id`, `aa_start`, `aa_end`, `domain_id`, `reason`.

Possible `reason` values:
- `protein_not_in_index` — ID not found in the annotation
- `no_CDS_for_protein` — transcript is non-coding (no CDS lines)
- `domain_beyond_protein_length` — requested range starts past the annotated CDS length
- `no_overlap` — query did not overlap any CDS bases
- `invalid_aa_range` — malformed or out-of-order amino-acid coordinates

| Exit code | Meaning |
|---|---|
| `0` | Success (any individual failed rows are listed in `unmapped_domains.tsv`) |
| `1` | Invalid arguments, unreadable input, or write error |
| `3` | Zero queries mapped because query IDs belong to a different annotation (e.g. RefSeq IDs against an Ensembl index) |

### `run_metadata.json`

Records the fastCDS version, annotation path and size, index format version, output mode, query counts, and exact CLI command. `fastCDS validate` reads this file to locate the annotation automatically.

---

## Annotation details

### MANE Select and Ensembl canonical

`is_mane_select` and `is_ensembl_canonical` are parsed from GENCODE/Ensembl and RefSeq `tag` attributes (`true`, `false`, or `NA` when the annotation does not use that tag). To filter a summary table to MANE Select transcripts:

```bash
awk -F'\t' 'NR==1 || $23=="true"' domain_mapping_summary.tsv
```

### Incomplete CDS and `cds_length_mismatch`

- **5'-incomplete CDS** (`cds_start_phase` of `1` or `2`): the partial first codon counts as residue 1 (matching Ensembl peptide numbering). A query covering residue 1 is marked `map_completeness = partial` (`gtf_incomplete`) because the missing upstream bases are not in the genome annotation.
- **3'-incomplete CDS** (`cds_end_NF` in GENCODE/Ensembl, or RefSeq `partial "true"` without `stop_codon`): trailing 1–2 partial bases are excluded from `gtf_protein_length_aa` and are not flagged as a length mismatch.
- **`cds_length_mismatch = true`**: flags any other transcript whose CDS length is not a multiple of 3 (such as selenoproteins or stop-codon readthrough). The mapping is still produced.

### Codons split across exons

Codons spanning an exon boundary (1+2 or 2+1 split) are tracked in cumulative CDS coordinates so both bordering CDS segments receive the exact bases they contribute, and `fraction_of_domain_in_cds_segment` sums to `1.0`.

### Short introns and programmed frameshifts

- `map` treats every gap between two `exon` lines in the GTF as an intron. If a RefSeq transcript splits an exon around a tiny genome deletion (1–3 nt), `map` sees a short intron; [Validating coordinates](Validate) uses the mRNA alignment to separate true short introns from indels.
- At programmed frameshifts (such as OAZ1 or PEG10), RefSeq writes two CDS lines inside one exon; `map` handles both the skipped base (+1) and shared base (-1) in CDS coordinates.

### Worked example

Input row:

```text
ENSP00000306245    5    100    RD1
```

Selected columns from `isoform_structure.tsv`:

| feature_type | feature_id | feature_part | feature_genomic_start | feature_genomic_end | aa_start_encoded | aa_end_encoded | overlaps_domain | plot_group |
|---|---|---|---:|---:|---:|---:|---|---|
| CDS | CDS_1 | 1 | 75278983 | 75278994 | 1 | 4 | no | CDS_no_domain |
| CDS | CDS_2 | 1 | 75278995 | 75279123 | 5 | 47 | coding_overlap | CDS_domain |
| intron | intron_1 | 1 | 75279124 | 75279876 | NA | NA | inside_domain_genomic_span | intron_domain_span |
| CDS | CDS_3 | 1 | 75279877 | 75280035 | 48 | 100 | coding_overlap | CDS_domain |
| CDS | CDS_4 | 1 | 75280036 | 75280128 | 101 | 131 | no | CDS_no_domain |
| three_prime_UTR | three_prime_UTR_1 | 1 | 75281422 | 75282230 | NA | NA | no | three_prime_UTR |

---

Next steps: [Validating coordinates](Validate) (optional, recommended for RefSeq/UniProt) or [Plotting](Plotting).
