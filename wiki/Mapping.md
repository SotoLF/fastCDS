# Mapping (`fastCDS map`)

`fastCDS map` projects protein-domain amino-acid coordinates onto a transcript's genomic CDS / UTR / intron structure. You give it a query BED and an index (or GTF), pick how you want the answer shaped with `--output`, and it writes a set of TSVs and BEDs describing where the domain lives in the genome.

## Input: the query BED

fastCDS reads BED-like text. Lines starting with `#` and blank lines are ignored. A row with a tab is split on tabs, so a field (for example the `domain_id`) may contain spaces; a row without tabs is split on whitespace, as in the example below. The Python API writes tab-separated rows.

```
# rows with a domain (ENSP or ENST, with or without version)
ENSP00000269305      10    50   AD1     TF1
ENST00000269305.9    10    50   AD1_ENST  TF1   # same answer as the line above

# row without a domain (whole-transcript structure only)
ENSP00000418960
```

| # | Required | Meaning |
|---|---|---|
| 1 | yes | `id` - `ENSP*` (protein) or `ENST*` (transcript). Versioned or unversioned; a numeric `.N` version is stripped on both sides before lookup and anything after it is kept (`NM_000009.2_1` -> `NM_000009_1`, `ENST00000381192.10_PAR_Y` -> `ENST00000381192_PAR_Y`). RefSeq (`NP_*`, `NM_*`) and custom IDs also work as long as the GTF/index has them. |
| 2 | no  | `aa_start` - 1-based inclusive. Omit both coordinates (or set both to 0) for no-domain mode. |
| 3 | no  | `aa_end` - 1-based inclusive. |
| 4 | no  | `domain_id` (used as `input_id` for tracking through the outputs). A label: several rows may share it (one domain on several isoforms or proteins, or repeated in one protein). |
| 5+ | no | Ignored - free space for human-readable metadata. |

Without column 4, `input_id` falls back to `id:aa_start-aa_end` (or just `id` in no-domain mode).

Any other range must be two whole numbers with 1 <= `aa_start` <= `aa_end` <= 1,431,655,765 (so the nt arithmetic fits 32 bits). A row with a single coordinate, a single `0`, `aa_start` > `aa_end`, a negative, a fraction or a non-number is refused as `invalid_aa_range`: it is listed in `unmapped_domains.tsv` with `aa_start` / `aa_end` = `NA`, its `input_id` is the row as written (`id:5-3`) when there is no column 4, and the rest of the batch runs. fastCDS 2.4.0 accepted these rows (`5 3` was mapped as `complete` with 4,294,967,293 nt; `0 10`, `abc 10` or a single coordinate became no-domain rows). From Python, `Mapper.map` / `map_batch` raise `ValueError` for the same inputs, and for a tab or line break in a `domain_id`.

An ENST resolves to the same intervals as its matching ENSP, so the two produce identical mapping output; the summary's `input_id_type` column records which form you supplied (`transcript` / `protein`). A *non-coding* ENST (no CDS in the GTF) is reported in `unmapped_domains.tsv` with `reason = no_CDS_for_protein`. A row that is just an id with no aa range is processed in **no-domain (structure-only) mode**: the overlap columns are `NA` and the companion BEDs are empty, but `isoform_structure.tsv` is still fully populated so the transcript can be plotted as-is.

Because the suffix is kept, the placements RefSeq adds on chrY PAR and alt/fix scaffolds (`NM_x.2_1`, `NM_x.2_2`, ...) and GENCODE's `_PAR_Y` transcripts stay separate from the primary transcript; query one by its own transcript id. These placements share one `protein_id`, which resolves to the first transcript in the GTF (the primary assembly).

The index that `map` reads is built with `fastCDS index` - see [[Index]]. (Building a query BED from a domain database such as Pfam or InterProScan? See the [[FAQ]].)

## Mapping a domain

Every `--output` mode describes the *same* mapping; they are complementary views of where a domain sits in the genome. Pick the one that answers your question, or use the default `all` to get everything (see [Output description](#output-description)).

<p align="center">
  <img alt="a protein domain mapped onto the transcript's exon / intron / UTR structure"
       src="images/output_map.png" width="620">
</p>

A protein domain (top) maps down onto the transcript's exon / intron / UTR structure: the domain-coding bases fall in the red CDS blocks, and the boxed region marks its genomic span. `--output all` then reports that one mapping four complementary ways - **coding**, **introns**, **span**, and **isoform** - shown per section below. Each writes a table and a BED track for a genome browser; `isoform_structure.tsv` is what `fastCDS plot` draws (see [[Plotting]]).

### Coding exons (`--output coding`)

Answers *which CDS exons code the domain?* - every CDS exon of the transcript, classified by whether it overlaps the domain.

<p align="center"><img alt="coding output: the CDS exons that code the domain" src="images/output_coding.png" width="560"></p>

| Output File | Contents |
|---|---|
| `domain_cds_segments.tsv` | one row per CDS exon of the transcript, each with an `overlaps_domain` column |
| `domain_cds_segments.bed` | subset: only the CDS exons that code the domain (`coding_overlap`) |

```bash
fastCDS map --index human.idx --bed q.bed --out-dir results --output coding
```

The same in Python:

```python
import fastCDS as fc
mapper = fc.Mapper(index="human.idx")
result = mapper.map_batch(
    [{"protein_id": "ENSP00000269305", "aa_start": 102, "aa_end": 292, "domain_id": "TP53_DBD"}],
    output="coding",
)
result.cds_segments   # DataFrame of CDS rows
```

`overlaps_domain` is `coding_overlap` for a CDS exon that codes the domain and `no` otherwise (`NA` in no-domain mode); partial-overlap rows also report the coding sub-interval in genomic / CDS-nt / aa space. Full column layout in [Output description](#output-description).

### Introns (`--output introns`)

Answers *which introns fall inside the domain's genomic span?* - every intron of the transcript, classified by whether it lies within the domain envelope.

<p align="center"><img alt="introns output: the introns inside the domain span" src="images/output_introns.png" width="560"></p>

| Output File | Contents |
|---|---|
| `domain_introns.tsv` | one row per intron of the transcript, each with an `overlaps_domain` column |
| `domain_introns.bed` | subset: only the introns inside the domain span (`inside_domain_genomic_span`) |

```bash
fastCDS map --index human.idx --bed q.bed --out-dir results --output introns
```

The same in Python:

```python
result = mapper.map_batch(queries, output="introns")
result.introns        # DataFrame of intron rows
```

`overlaps_domain` is `inside_domain_genomic_span` for an intron between two domain-coding CDS exons, `no` for an intron elsewhere, and `NA` in no-domain mode. Full schema in [Output description](#output-description).

### Genomic span (`--output span`)

Answers *what is the single genomic envelope of the domain, introns included?* - one interval per domain, from its first coding base to its last.

<p align="center"><img alt="span output: one genomic envelope from first to last domain-coding base" src="images/output_span.png" width="560"></p>

| Output File | Contents |
|---|---|
| `domain_span_with_introns.bed` | one row per domain: first -> last coding base, spanning any introns in between |
| `domain_span_with_introns.tsv` | the same rows, 1-based, with the query's ids and requested aa range |

```bash
fastCDS map --index human.idx --bed q.bed --out-dir results --output span
```

The same in Python:

```python
result = mapper.map_batch(queries, output="span")
result.span_bed       # DataFrame, one row per domain
result.span           # the TSV
```

See [Output description](#output-description) for the BED column meanings.

### Also emitting BED12 (`--bed12`)

`--bed12` is a flag, not an output mode: it writes one extra file, `domain_blocks.bed`, *in addition to* whatever `--output` you chose. Use it to get an IGV-ready BED12 alongside a narrower view such as `coding`. `--output all` always writes the file, with or without the flag. (`--output bed12` was removed in 2.5.0: use `--output span --bed12`, or any other mode, instead.)

| Output File | Contents |
|---|---|
| `domain_blocks.bed` | one IGV/UCSC-ready BED12 row per domain - the domain envelope drawn thick, with the coding CDS slices as blocks and the in-domain introns as gaps |

```bash
fastCDS map --index human.idx --bed q.bed --out-dir results --output coding --bed12
```

The same in Python:

```python
# bed12=True is --bed12; output="all" always includes it
result = mapper.map_batch(queries, output="coding", bed12=True)
result.bed12          # DataFrame, one row per domain
```

Field-by-field meaning in [Output description](#output-description).

## Get the transcript structure (`--output isoform`)

`--output isoform` writes the plot-ready `isoform_structure.tsv` (and `isoform_structure.bed`, the transcript of each query as a BED12 track; see [Companion BEDs](#companion-beds)): one row per structural feature of the transcript - `five_prime_UTR`, `CDS`, `three_prime_UTR`, and inferred `intron` rows, one for every space between two exon lines of the GTF, whatever its length (see [Short introns, split exons and programmed frameshifts](#short-introns-split-exons-and-programmed-frameshifts)). CDS exons that the domain only partially covers are *split* into separate rows (the overlapping and non-overlapping portions), and every row carries a `plot_group` string for direct colour mapping.

<p align="center"><img alt="isoform output: the whole transcript structure with the domain marked" src="images/output_isoform.png" width="560"></p>

```bash
fastCDS map --index human.idx --bed q.bed --out-dir results --output isoform
```

The same in Python:

```python
result = mapper.map_batch(queries, output="isoform")
result.isoform        # DataFrame, one row per structural feature
result.isoform_bed    # isoform_structure.bed
```

This is the table you feed to a renderer; see [[Plotting]] for turning it into a transcript diagram. The column layout (including `feature_id` / `feature_part` and the `plot_group` values) is in [Output description](#output-description).

## Output description

`domain_mapping_summary.tsv` is written for **every** command (one row per input query, mapped or not), and `unmapped_domains.tsv` appears whenever at least one query fails. The per-feature TSVs and BEDs depend on `--output`. This section documents every file's schema.

### The `--output all` parameter and what each mode writes

`--output` selects which feature files are produced; the default is `all`.

| `--output` | Question | TSV(s) | BED(s) |
|---|---|---|---|
| `coding`  | Where are the CDS exons, and which code the domain? | `domain_cds_segments.tsv` | `domain_cds_segments.bed` |
| `introns` | Where are the introns, and which lie in the domain span? | `domain_introns.tsv` | `domain_introns.bed` |
| `span`    | What is the domain's genomic envelope (introns included)? | `domain_span_with_introns.tsv` | `domain_span_with_introns.bed` |
| `isoform` | How is the whole transcript organised? | `isoform_structure.tsv` | `isoform_structure.bed` |
| `all` (default) | Everything above. | the 4 TSVs above | the 4 BEDs above + `domain_blocks.bed` |
| `--bed12` (flag, any mode) | One IGV-ready BED12 row per domain. | - | `domain_blocks.bed` |

Every mode also writes `run_metadata.json`. The `--bed12` flag adds `domain_blocks.bed` to any mode; `all` always writes it. With `all`, `domain_cds_segments.tsv` and `domain_introns.tsv` repeat the CDS and intron rows of `isoform_structure.tsv` (same rows, same order: about half of the output); this keeps each mode's files the same whatever the mode, and for large runs `--output isoform` (or `coding`) writes them once. Regardless of mode, `domain_mapping_summary.tsv` is always written and `unmapped_domains.tsv` is written on any failure.

`--verbose` prints the thread count (builds with OpenMP) and, at the end, the proteins in the index and the queries processed, mapped and unmapped to stderr; it does not change any output file.

### Coordinate conventions

| Output | System |
|---|---|
| `*.bed` | 0-based half-open (BED standard). |
| `*.tsv` | 1-based inclusive (matches GTF). |

`NA` means *not applicable to this row* - e.g. CDS-nt fields on a UTR row, or overlap fields in no-domain mode. The BED and the TSV describe the same intervals in different conventions, which is why a coordinate can differ by 1 between them: a CDS at GTF `7676219..7676272` (1-based inclusive, length 54) is BED `7676218..7676272` (0-based half-open, still length 54) - `end - start` matches, only `start` shifts.

### `domain_mapping_summary.tsv`

One row per input query (refused ones included), written for every `--output` mode. Columns are grouped in reading order: the query and what it resolved to; the requested range and how much of it was projected; where; the annotated CDS of the transcript; the domain's exon / intron architecture.

| Column | Type | Meaning |
|---|---|---|
| `input_id` | string | Row label: BED column 4 if given, else `id:aa_start-aa_end` (or the id alone). **Not necessarily unique**: tools such as `prepare` give one label to every isoform of a protein, to unrelated proteins (`REGION_disordered`) or to a domain repeated in one protein. A query is identified by `input_id` + `protein_id` + `aa_start` / `aa_end` here and in `validate`'s tables, by the `name` of the BED files (`<protein>_<domain_id>_<start>-<end>`), and, in the feature tables (which carry no range), by its block: `map` writes each query's rows together, in the summary's order, with `feature_order_genomic` starting again at 1 |
| `input_id_type` | `protein` / `transcript` / `NA` | How the query id resolved: through the protein index (ENSP, NP_, ...) or the transcript index (ENST, NM_, ...); `NA` when it did not resolve (`protein_not_in_index`, `invalid_aa_range`) |
| `protein_id` | string | Protein, version suffix stripped - in every row and every output file, refused queries included; `NA` for a non-coding transcript query |
| `transcript_id` | string | Transcript of the protein, version stripped (RefSeq placement suffixes such as `_1` kept). For a refused query, the transcript map had resolved before refusing it (`domain_beyond_protein_length`, `no_overlap`, `no_CDS_for_protein`); `NA` when nothing was resolved (`protein_not_in_index`) |
| `gene_id`, `gene_name` | string | Gene id and symbol from the GTF (in RefSeq both hold the symbol) |
| `chrom`, `strand` | | Chromosome and strand of the transcript |
| `aa_start`, `aa_end` | int / NA | Requested residues (1-based, inclusive); `NA` without a range and for `invalid_aa_range` |
| `requested_length_nt` | int / NA | `3 x (aa_end - aa_start + 1)`: the nt asked for, whatever was projected |
| `mapped_length_nt` | int / NA | nt of the requested range projected onto the annotated CDS: equal to `requested_length_nt` when `map_completeness = complete`, fewer when `partial`, `0` when `unmapped`, `NA` in no-domain mode. It equals the summed lengths of the `coding_overlap` rows. Counted in CDS coordinates: with a programmed frameshift (two CDS pieces sharing a genome base) the shared base counts twice |
| `map_completeness` | `complete` / `partial` / `unmapped` / `structure_only` | `complete`: all 3 × n requested nt were projected onto the annotated CDS. `partial`: only part of them, because the range runs past the CDS end or covers residue 1 of a 5'-incomplete CDS (the partial first codon: its upstream bases are not in the annotation). `unmapped`: the query was refused (no feature rows; also in `unmapped_domains.tsv`). `structure_only`: no aa range. It describes the projection from the GTF only, not whether those coordinates are biologically correct (see `validate`) |
| `map_incomplete_reason` | string | `-` for `complete` and `structure_only`; `gtf_incomplete` for `partial`; for `unmapped`, the refusal reason: `domain_beyond_protein_length`, `no_overlap`, `no_CDS_for_protein`, `protein_not_in_index`, `invalid_aa_range` |
| `mapped_genomic_start` / `_end` | int / NA | Genomic envelope of the projected nt (1-based, introns included) |
| `n_coding_segments` | int / NA | CDS pieces of the GTF that code the projected nt (the BED12 blocks); `0` when unmapped |
| `gtf_protein_length_aa` | int / NA | protein length implied by the annotated CDS, in whole codons; on a 5'-incomplete CDS the partial first codon counts as residue 1. It can differ from the source protein (e.g. RefSeq proteins whose mRNA has bases the genome lacks) |
| `cds_start_phase` | int (0, 1, 2) / NA | GTF frame of the first CDS; non-zero on 5'-incomplete models, where residue 1 is a partial codon |
| `cds_incomplete` | `no` / `start` / `end` / `both` / `internal` / `NA` | Which end of the CDS the GTF says is missing: the `cds_start_NF` / `cds_end_NF` tags (GENCODE / Ensembl), `partial "true"` on the CDS lines and the `start_codon` / `stop_codon` lines (RefSeq), and the first-CDS frame (any GTF). `internal`: RefSeq partial CDS with both codons present. `NA` when the GTF uses neither vocabulary and the first CDS has frame 0 (see [Incomplete CDS](#incomplete-cds-and-cds-length-mismatch)) |
| `cds_length_mismatch` | `true` / `false` / `NA` | `true` if the CDS does not end on a codon boundary and its 3' end is not known to be missing (`cds_incomplete` not `end` / `both`: Sec, readthrough); `false` otherwise |
| `cds_nt_remainder` | int (0, 1, 2) / NA | Leftover nt after the last full codon, counted from the first CDS's frame. The CDS columns (`gtf_protein_length_aa` to `cds_nt_remainder`) are `NA` only for a refused query whose CDS `map` had not resolved (`protein_not_in_index`, `no_CDS_for_protein`, `invalid_aa_range`); for `domain_beyond_protein_length` / `no_overlap` they describe the annotated CDS |
| `is_mane_select` | `true` / `false` / `NA` | MANE Select transcript (GENCODE `tag "MANE_Select"`, RefSeq `tag "MANE Select"`)? `NA` if the annotation uses no MANE Select tag at all |
| `is_ensembl_canonical` | `true` / `false` / `NA` | Ensembl_canonical transcript (`tag "Ensembl_canonical"`)? `NA` if the annotation uses no Ensembl_canonical tag at all (RefSeq never does) |
| `is_single_cds_segment` | bool / NA | One CDS segment (one CDS line of the GTF) codes the range, i.e. `n_coding_segments = 1`. A segment is not always an exon: at a programmed frameshift RefSeq writes two CDS lines in one exon line (see [Short introns, split exons and programmed frameshifts](#short-introns-split-exons-and-programmed-frameshifts)) |
| `n_introns_spanned` | int / NA | Introns (every space between exon lines, any length) inside the genomic envelope of the projected nt |
| `spanned_intron_nt` | int / NA | Summed length of the introns counted in `n_introns_spanned` |
| `fraction_domain_in_largest_cds_segment` | float / NA | Largest share of `requested_length_nt` coded by one CDS segment (summed `domain_overlap_fraction_of_domain`); in [0, 1]. Below 1 when the range spans several segments or is `partial`. Per segment, not per exon: across a programmed frameshift the largest exon holds more of the range |

A refused query (`map_completeness = unmapped`) keeps what `map` had resolved before refusing it: the ids and `input_id_type` (all reasons but `protein_not_in_index` and `invalid_aa_range`) and, for `domain_beyond_protein_length` and `no_overlap`, also gene, contig, strand and the annotated-CDS columns - `gtf_protein_length_aa` then shows why a range was beyond the protein (e.g. SHANK3 residues 1801-1806 on a 1,793-aa GTF protein). Coordinates and architecture are `NA`; `mapped_length_nt` and `n_coding_segments` are `0`.

### Feature TSVs (`domain_cds_segments.tsv`, `domain_introns.tsv`, `isoform_structure.tsv`)

All three share the same 26 columns and describe the **whole transcript**, not only the domain; they differ only in which feature rows they hold - `domain_cds_segments.tsv` the CDS rows, `domain_introns.tsv` the introns, `isoform_structure.tsv` every 5'UTR / CDS / 3'UTR / intron row. The companion BEDs hold only the domain rows. Transcript-level CDS flags (`cds_length_mismatch`, `cds_nt_remainder`, `cds_start_phase`, ...) are in the summary: join on `input_id`.

| Column(s) | Meaning |
|---|---|
| `input_id`, `protein_id`, `transcript_id`, `gene_id`, `gene_name`, `chrom`, `strand` | the query (its BED column 4 label, or `id:start-end` / the id as given without one) and its transcript; same value on every row of a query |
| `is_mane_select`, `is_ensembl_canonical` | transcript flags, as in the summary |
| `feature_type` | `five_prime_UTR`, `CDS`, `three_prime_UTR` or `intron` (any space between two exon lines) |
| `feature_id` | stable id in translation order (`CDS_1` = most 5' CDS segment, i.e. GTF CDS line; UTRs/introns numbered separately, e.g. `intron_1`). **Unchanged when a CDS is split** |
| `feature_part` | `1..K` for the pieces of a CDS segment split at the domain borders (same `feature_id`); always `1` otherwise |
| `gtf_exon_number` | the GTF `exon_number` of the line (UTR / CDS rows); `NA` for introns. Not a real exon index: the GTF numbers each piece of an exon split by an indel separately (see [Short introns](#short-introns-split-exons-and-programmed-frameshifts)) |
| `feature_genomic_start` / `_end`, `feature_length_nt` | genomic span of the row (1-based inclusive) and its length (`end - start + 1`) |
| `feature_order_genomic` / `feature_order_transcript` | position `1..N` along the chromosome / in translation order (equal on `+` strand, reversed on `-`). `N` counts the split parts, so these orders are per query: compare queries with `feature_id` |
| `cds_nt_start` / `_end`, `aa_start_encoded` / `aa_end_encoded` | this row's CDS-relative nt offsets and the aa it encodes (`aa = ceil((cds_nt + lead) / 3)`, where `lead` is 0 unless the CDS is 5'-incomplete, see [Incomplete CDS](#incomplete-cds-and-cds-length-mismatch)); a codon split across two rows appears in both; `NA` on UTR / intron rows |
| `overlaps_domain` | `coding_overlap` (the row codes the domain; rows are split at the domain borders, so the whole row lies in the domain), `inside_domain_genomic_span` (intron between two coding rows), `no` (outside the domain; UTRs are always `no`), or `NA` (no-domain query) |
| `fraction_of_domain_in_cds_segment` | on `coding_overlap` rows, row length / `requested_length_nt`: the share of the requested nt coded here. It sums to `mapped_length_nt / requested_length_nt` across a domain's coding rows (`1.0` when `complete`, less when `partial`); `NA` on every other row |
| `fraction_of_cds_segment_in_domain` | on `coding_overlap` rows, row length / length of the whole CDS segment (the sum of its `feature_part` rows): how much of the segment the domain covers, in (0, 1]; `1` when the domain covers the segment. `NA` on every other row (including the other parts of a split segment) |
| `plot_group` | single string for colour mapping, from `feature_type` and `overlaps_domain`: `CDS_domain`, `CDS_no_domain`, `intron_domain_span`, `five_prime_UTR`, `three_prime_UTR`, `intron`; just the feature type in no-domain mode |

A CDS segment that a domain only partially covers is split into rows that share a `feature_id` and differ by `feature_part` (e.g. a domain ending mid-`CDS_2` gives `CDS_2` part 1 = `coding_overlap`, part 2 = `no`). Group by `(input_id, feature_id)` to re-aggregate the original segment. For `-` strand genes, plot on `feature_genomic_start/end` but read 5'->3' order from `feature_order_transcript`.

Runs written before this layout have 35 columns: they also carry `domain_id`, `cds_length_mismatch`, `cds_nt_remainder`, `domain_overlap_genomic/cds_nt/aa_start/_end` (equal to the row's own coordinates on `coding_overlap` rows) and `domain_overlap_fraction_of_feature` (always 1 there: it divided by the part, not by the segment), lack `fraction_of_cds_segment_in_domain`, and name the last two columns `exon_number` and `domain_overlap_fraction_of_domain`. `plot`, the interactive HTML, `validate` and the Python API read both layouts.

### `domain_span_with_introns.tsv`

The rows of `domain_span_with_introns.bed`, in the same order, 1-based inclusive: `input_id`, `protein_id`, `transcript_id`, `gene_id`, `gene_name`, `chrom`, `strand`, `aa_start`, `aa_end` (the requested range), `span_genomic_start`, `span_genomic_end` (= `mapped_genomic_start` / `_end` of the summary). The span's metrics (`mapped_length_nt`, `n_coding_segments`, `n_introns_spanned`, `spanned_intron_nt`) are in the summary and not repeated.

### Companion BEDs

The first three are 6-column standard BED (`chrom`, `start_0based`, `end`, `name`, `score=0`, `strand`); `isoform_structure.bed` is BED12.

| File | Rows |
|---|---|
| `domain_cds_segments.bed` | CDS rows with `overlaps_domain == coding_overlap` |
| `domain_introns.bed` | intron rows with `overlaps_domain == inside_domain_genomic_span` |
| `domain_span_with_introns.bed` | one row per domain (genomic envelope, introns included) |
| `isoform_structure.bed` | one BED12 row per mapped query, structure-only ones included: the transcript, with the exons as blocks (the `five_prime_UTR` / `CDS` / `three_prime_UTR` rows of `isoform_structure.tsv`, adjacent or overlapping pieces joined), the introns as gaps, `thickStart` / `thickEnd` = first / last CDS base, `itemRgb` `0,0,255`. Two queries on the same transcript give two identical rows apart from `name` |

`name` is `protein_id[_domain_id]_<aa_start>-<aa_end>` (`protein_id[_domain_id]_no_domain` for a structure-only query in `isoform_structure.bed`). No-domain queries contribute zero rows to the other companion BEDs.

### `domain_blocks.bed`

One BED12 row per domain. The whole feature is drawn thick in IGV; blocks are the CDS slices that code the domain. Empty in no-domain mode.

| BED12 field | Meaning here |
|---|---|
| `chrom` | chromosome |
| `chromStart` (0-based) | first base of the domain genomic envelope |
| `chromEnd` | last base + 1 of the envelope (so `end - start` = envelope length, introns included) |
| `name` | `protein_id[_domain_id]_<aa_start>-<aa_end>` |
| `score` / `strand` | `0` / transcript strand |
| `thickStart` / `thickEnd` | equal to `chromStart` / `chromEnd` - IGV draws the whole feature thick |
| `itemRgb` | `255,0,0` (red) |
| `blockCount` | number of CDS slices that code the domain (`coding_overlap` rows) |
| `blockSizes` / `blockStarts` | comma-separated, in genomic order (starts are offsets from `chromStart`) |

### `unmapped_domains.tsv`

Written only when at least one query failed.

| Column | Meaning |
|---|---|
| `input_id`, `protein_id`, `aa_start`, `aa_end`, `domain_id` | identity; `protein_id` version stripped as in the summary (`NA` for non-coding transcript queries) |
| `reason` | one of: `protein_not_in_index`, `no_CDS_for_protein`, `domain_beyond_protein_length`, `no_overlap`, `invalid_aa_range` (then `aa_start` / `aa_end` are `NA`) |

When half or more of the query ids are not in the index, or they come from another annotation, `map` also prints to stderr which kind of ids the BED and the index hold (Ensembl, RefSeq, UniProt, other), with a few examples. If nothing maps because the ids belong to another annotation (UniProt accessions or RefSeq ids against an Ensembl index, for example), the outputs are still written but `map` exits with status 3. UniProt accessions must first be converted to the index's protein ids, e.g. with `parsing/prepare_from_uniprot_features.py`.

| Exit status | Meaning |
|---|---|
| `0` | success (unresolved queries are listed in `unmapped_domains.tsv`) |
| `1` | bad arguments or unreadable input, or an output that could not be written whole (disk full, I/O error: the file is named on stderr and no `Wrote` line is printed for it) |
| `3` | nothing mapped because the query ids belong to another annotation |

### `run_metadata.json`

Written by every `--output`. Records:

| Key | Value |
|---|---|
| `tool`, `version`, `command`, `timestamp_utc` | `fastCDS`, the version, `map`, the UTC time of the run |
| `output_kind`, `bed12` | `--output`, and whether `domain_blocks.bed` was written (`--bed12`, or `all`) |
| `annotation_source` | absolute path of the GTF or index loaded (symbolic links kept; the path as typed is in `cli`) |
| `annotation_kind` | `index` or `gtf`: what was loaded (`index --gtf ... --bed` maps from the GTF it parsed) |
| `annotation_size_bytes` | its size. It tells a moved or replaced file apart, but equal sizes do not prove two files are the same |
| `index_format_version` | format of the index loaded (3, 4 or 5); `null` for a GTF |
| `coordinate_conventions` | BED 0-based half-open; TSV and aa 1-based inclusive |
| `query_counts` | `{ total, mapped, unmapped, no_domain_mode }` |
| `cli` | the full invocation |

`fastCDS validate` reads it to find the run's annotation (see [Checking a run against sequence](#checking-a-run-against-sequence-fastcds-validate)) and records its own run in `validation_metadata.json`, never in this file.

### MANE Select / Ensembl Canonical

GENCODE GTFs (since v34) carry `tag "MANE_Select"` and `tag "Ensembl_canonical"`; RefSeq GTFs of recent releases carry `tag "MANE Select"` (with a space; older ones, such as GRCh37 p13, have only `RefSeq Select`). The tool surfaces these in `is_mane_select` / `is_ensembl_canonical` (`true` / `false` / `NA`) on `domain_mapping_summary.tsv` and every feature TSV. Each flag is `NA` when the annotation does not use that tag at all - no MANE Select tag anywhere (older GENCODE, RefSeq GRCh37, many species), no Ensembl_canonical tag anywhere (RefSeq), or no `tag` attribute at all (base Ensembl) - and `false` when the annotation uses it but not on this transcript. `MANE Plus Clinical` and `RefSeq Select` are not counted. The flags are read when the index is built: rebuild indices made with fastCDS 2.4.0 or earlier to get them (older indices still load and keep the old rule, where any tag in the GTF made a missing flag `false`). Filter to MANE Select queries with:

```bash
awk -F'\t' 'NR==1 || $23=="true"' domain_mapping_summary.tsv   # col 23 = is_mane_select
```

### Incomplete CDS and CDS-length mismatch

GENCODE and Ensembl tag models whose CDS is cut short: `cds_start_NF` (5' end missing) and `cds_end_NF` (3' end missing). RefSeq writes `partial "true"` on the CDS lines instead, without saying which end, and a `start_codon` / `stop_codon` line only when that codon is in the genome. `cds_incomplete` reports which end is missing (`no` / `start` / `end` / `both` / `internal` / `NA`).

- **5'-incomplete.** The first CDS has a GTF frame of 1 or 2 (`cds_start_phase`): its first bases finish a codon that started upstream. fastCDS counts that partial codon as residue 1, as Ensembl does when it translates these models (the residue is usually `X` in the peptide), so residue 2 starts at CDS nt `frame + 1`. Domain coordinates taken from those Ensembl peptides land on the right bases. A range that includes residue 1 of such a model gets only the 1-2 bases of that codon that lie in the CDS, so it is reported as `map_completeness = partial`, `map_incomplete_reason = gtf_incomplete` (fastCDS 2.4.0 reported `fully_mapped = true`, `status = ok`); its coordinates do not change.
- **3'-incomplete.** The CDS can stop mid-codon. The trailing 1-2 nt are not a whole residue and are not counted in `gtf_protein_length_aa`. Models whose 3' end is missing (`cds_end_NF`, or RefSeq partial without `stop_codon`) are not flagged as a mismatch.

How each value is decided (the vocabulary is judged for the whole GTF: a missing tag only means "complete" in a GTF that uses that tag somewhere):

| Value | GENCODE / Ensembl (`cds_*_NF` tags) | RefSeq (`partial "true"` on CDS lines) | GTF with neither |
|---|---|---|---|
| `start` | `cds_start_NF`, or first-CDS frame 1-2 | partial and no `start_codon` line, or frame 1-2 | frame 1-2 |
| `end` | `cds_end_NF` | partial and no `stop_codon` line | - |
| `both` | both of the above | partial and neither codon line | - |
| `internal` | - | partial with both codon lines and frame 0: the model says the CDS is incomplete and both ends are there, so the missing part is inside (assembly gaps, VNTRs such as NBPF). It says neither where nor how much | - |
| `no` | no tag, frame 0 | not partial | - |
| `NA` | - | partial, frame 0, and the GTF has no codon lines at all | frame 0: the GTF does not record CDS completeness, so the absence of a tag proves nothing |

When a model lacks an end **and** has an internal gap, the end wins (`start` / `end` / `both`). `internal` does not change the coordinates, `gtf_protein_length_aa`, `map_completeness` or refusals: like the other values, it describes the annotation.

`partial`, `start_codon` and `stop_codon` are stored from index format v5 on. A v4 index (written by fastCDS 2.4.0) still loads: GENCODE results are unchanged; a RefSeq or generic one reports `start` from the frame and `NA` otherwise (instead of `no`). Rebuild it to get `end` / `both` / `internal` for RefSeq.

Any other CDS that does not end on a codon boundary is mapped but flagged: `cds_length_mismatch = true` and `cds_nt_remainder` (`1`/`2`), independently of `map_completeness`. This catches selenoproteins (internal `TGA` re-coded as Sec, plus a C-terminal extension) and stop-codon readthrough.

The tags are stored from index format v4 on. An older (v3) index, such as those of the first Zenodo deposit, still loads: the frame is known, so 5'-incomplete models are numbered correctly, but `cds_end_NF` is not, so 3'-incomplete models are still flagged as mismatches. Rebuild the index to get the tags.

### Short introns, split exons and programmed frameshifts

`map` follows the exon structure of the GTF: every space between two `exon` lines of a transcript is an `intron` row, whatever its length, and counts in `domain_introns.tsv` / `.bed`, `n_introns_spanned` and `spanned_intron_nt`. The GTF alone does not say what a short space is:

- **A transcript/genome indel.** NCBI RefSeq models follow the mRNA: where the mRNA lacks a few bases of the reference genome, the GTF splits the exon around them (POLR2A `NM_000937.5`: 2 nt). GENCODE does the same where the reference has an error.
- **A real short intron.** XBP1 `NM_001079539` has a 26-nt unconventional intron.

NCBI's alignments tell them apart (`D` or an insertion next to it, against `N`), and so does `fastCDS validate --transcripts` / `--alignments`: it aligns the mRNA to the exons together with the spaces under 30 nt, so an indel shows up as a transcript difference. Without a usable `--alignments` record a real 26-nt intron shows up as a 26-nt deletion; with one, a space the record skips exactly with an `N` is an intron (XBP1 then comes out `identical`; only when the whole transcript is aligned through the record, `alignment_source` `file` and `aligned_on` `exons`, otherwise the 30-nt rule applies), and one it covers with a `D` stays a deletion (POLR2A). Without a record, a genome-only stretch of the same length near the space goes onto it when the mRNA aligns there no worse than where the alignment put it.

**Programmed ribosomal frameshifts** are modelled differently by the two annotations. RefSeq writes two `CDS` lines in one `exon` line: OAZ1-3 skip 1 nt (+1), PEG10 reads 1 nt twice (the two CDS lines overlap by 1 nt; -1). GENCODE splits the exon instead (OAZ1 leaves 1 nt, PEG10 2 nt between two exon lines), which `map` reports as introns. At the PEG10 -1 frameshift the shared base belongs to both CDS lines: `mapped_length_nt` counts it twice (CDS coordinates), `domain_blocks.bed` merges the overlapping blocks, and `validate` reads that base twice, as the ribosome does.

**Exon and segment counts.** A CDS segment is one `CDS` line, so a range across such a frameshift spans two segments inside one exon. With every space between exon lines an intron, the exon lines a range touches are `n_introns_spanned + 1`, and they are fewer than `n_coding_segments` only at a RefSeq frameshift of this kind. That holds in the structures evaluated (RefSeq GRCh37/GRCh38, GENCODE v49), but it is a property of how those annotations are written, not a rule: an annotation that puts several CDS lines in one exon for another reason would break it. Likewise `fraction_domain_in_largest_cds_segment` is measured per segment, not per exon, and can be lower than the share in the largest exon (a 10-aa range across the OAZ1 +1 frameshift: 0.5 per segment, 1.0 in its single exon).

### Codons split across exons

A codon that straddles an exon boundary is mapped correctly in both phases (1+2 and 2+1) - the math is cumulative-nt-based, not exon-by-codon. For a domain on the split aa, both the upstream and downstream CDS slices report a `coding_overlap` row, the intron between them is marked `inside_domain_genomic_span`, and the two `domain_overlap_fraction_of_domain` values (~1/3 and ~2/3) sum to `1.0`. Two synthetic cases in `software_tests/` exercise this.

### Worked example

Input BED:

```
ENSP00000306245    5    100    RD1    TF2
```

`ENSP00000306245` is a `+` strand transcript; domain `RD1` (aa 5..100) spans the end of one CDS slice and most of the next. The relevant rows of `isoform_structure.tsv` (selected columns):

| feature_type | feature_id | feature_part | feature_genomic_start | feature_genomic_end | aa_start_encoded | aa_end_encoded | overlaps_domain | plot_group |
|---|---|---|---|---|---|---|---|---|
| CDS | CDS_1 | 1 | 75278983 | 75278994 | 1 | 4 | no | CDS_no_domain |
| CDS | CDS_2 | 1 | 75278995 | 75279123 | 5 | 47 | coding_overlap | CDS_domain |
| intron | intron_1 | 1 | 75279124 | 75279876 | NA | NA | inside_domain_genomic_span | intron_domain_span |
| CDS | CDS_3 | 1 | 75279877 | 75280035 | 48 | 100 | coding_overlap | CDS_domain |
| CDS | CDS_4 | 1 | 75280036 | 75280128 | 101 | 131 | no | CDS_no_domain |
| three_prime_UTR | three_prime_UTR_1 | 1 | 75281422 | 75282230 | NA | NA | no | three_prime_UTR |

To plot, fill by `plot_group`; to highlight the domain, take `plot_group  in  {CDS_domain, intron_domain_span}`; to get just the domain-coding bases, take `domain_cds_segments.bed`. The same id on its own line (no aa columns) emits the whole-transcript rows with `overlaps_domain = NA`.

## Checking a run against sequence (`fastCDS validate`)

`map` places residues from the annotation alone. That is exact when the domain coordinates come from the proteins of the same annotation (Ensembl/GENCODE ENSPs of the same release), which are translated from the reference genome. RefSeq and UniProt sequences follow the mRNA and can disagree with the genome. `fastCDS validate` reads a finished run (any `--output`) and checks it against the genome:

```bash
fastCDS validate --results results/ --genome GRCh38.fa --proteins protein.faa.gz       # report
fastCDS validate --results results/ --genome GRCh38.fa --transcripts rna.fna.gz        # report and correct
```

`--proteins` translates the bases `map` reported and compares them with the source proteins. `--transcripts` aligns each mRNA to its whole annotated transcript (UTRs included; for a run without `isoform_structure.tsv` the structure is regenerated from the run's annotation, see below), lists every genome/mRNA difference (`validation_differences.tsv`) and corrects the domain coordinates. The results go to two tables: `validation_summary.tsv`, one row per query with a range (`map`'s coordinates, the protein check at them, `map_*`, and the corrected coordinates; `validation_summary.bed` draws them), and `validation_transcripts.tsv`, one row per placed transcript (its protein and its mRNA). Every column is always there, `NA` when the input that gives it was not passed. The run's own files are not modified; the `map` runs validate makes itself go to `validate_work/`. Options are in the [README](https://github.com/SotoLF/fastCDS#checking-a-run-against-sequence) and `fastCDS validate --help`; every table column is listed in [docs/VALIDATE_TABLES.md](https://github.com/SotoLF/fastCDS/blob/main/docs/VALIDATE_TABLES.md).

For RefSeq, NCBI's own transcript-genome alignments can replace validate's: pass the BAMs of the annotation release (`RefSeq_transcripts_alignments/*_knownrefseq_alns.bam` and `*_modelrefseq_alns.bam`) with `--alignments`. Any spliced BAM/SAM works (`minimap2 -ax splice --eqx`). Transcripts without a usable record are aligned by validate, and `alignment_source` in `validation_transcripts.tsv` says which alignment was used.

**The run's annotation.** validate takes `--index` / `--gtf` when given (its type is read from the file, not its name; a compressed GTF is refused, as `map` reads plain GTFs), and otherwise the annotation `run_metadata.json` records, only if it can be checked: an absolute path that still exists, with the recorded size and kind. A moved, deleted or replaced file, or a relative path without a recorded size (runs before 2.5.0 wrote the path as typed), is not used; validate says why. The size flags a moved or replaced file, but equal sizes do not prove the same file. The annotation regenerates the structure when needed, lists the other placements and reads recovered queries; without it, `--transcripts` / `--alignments` need a run with `isoform_structure.tsv`, and placements are not checked.

When the run's annotation is known, validate also checks the other placements of each transcript: RefSeq placements on PAR, alternate loci and fix patches (`NM_x.2_1`, ...) and GENCODE `_PAR_Y` placements. The same queries are mapped onto each of them and checked like the run's own placement; the columns `n_placements`, `n_placements_matching_protein` / `n_placements_matching_cds` and `n_placements_unchecked_protein` / `n_placements_unchecked_cds` count them (besides the queried placement), and `validation_transcripts_placements.tsv` / `validation_summary_placements.tsv` show each one with the columns of the run's tables: for example, SHANK3 differs from chr22 but is identical to the fix patch `NW_015148969.2`. `--no-placements` skips this.

validate's own alignment extends identical stretches, re-anchors on the next 20 shared bases, and aligns the stretch in between with affine gap costs (`--align-scoring`, default `1,-3,-10,-1`, chosen to reproduce NCBI's RefSeq alignments; ties put gaps 3' as NCBI does), so a block of unrelated bases becomes the insertion, deletion and substitutions that explain it. When fewer than 20 shared bases are left after a difference, the rest of the exons is aligned if that scores above 0; otherwise those bases stay unplaced. An indel in a repeat is placed 3'-most (HGVS) and flagged; `equivalent_start` / `equivalent_end` give the range of placements that describe the same change.
