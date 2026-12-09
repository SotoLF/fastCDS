# Migrating from fastCDS 2.4.0

What changes in fastCDS 2.5.0 for a pipeline written against fastCDS 2.4.0 (GitHub `1ea540e`; never on PyPI, where the previous release is 2.3.0: the 2.5.0 release notes list what 2.4.0 had already changed from 2.3.0). Coordinates of accepted queries do not change: for the same index and queries, the BED files and the genomic coordinates of every feature row are identical to 2.4.0, apart from the programmed -1 frameshift case below. What changes is the layout of the tables, some values, the index format and how invalid input is reported.

## Index

- **Format v6.** fastCDS 2.5.0 writes v6 indexes: compact deduplicated storage (chromosome string table, deduplicated transcript records, compact exon/CDS pools), RefSeq's `partial "true"` and `start_codon` / `stop_codon` presence (introduced in v5 so `cds_incomplete` can report RefSeq models), and biological exception flags (selenocysteine, ribosomal slippage, RNA editing, and `transl_except`). **fastCDS 2.4.0 refuses a v6 index** with a "Rebuild" message. fastCDS 2.5.0 still reads v5, v4 (2.4.0's), and v3 indexes: v5 indexes have full `cds_incomplete` metadata but lack the compact v6 layout and biological exception flags; on a v4 RefSeq index `cds_incomplete` is `NA` except where the first-CDS frame shows a missing 5' end; a v3 index also lacks `cds_*_NF` tags. The current Zenodo indexes (`fastCDS fetch`) are v5 until regenerated — they load cleanly, and rebuilding locally with `fastCDS index` creates a v6 index.
- **MANE / canonical tags** are read per annotation vocabulary: RefSeq's `tag "MANE Select"` counts, and `is_ensembl_canonical` is `NA` (not `false`) in an annotation that never uses `Ensembl_canonical` (RefSeq). Indexes built by 2.4.0 still load with 2.4.0's rule; rebuild to get these flags.

## `map`

**`domain_mapping_summary.tsv`** (32 → 28 columns):

| 2.4.0 | Now |
|---|---|
| `domain_id` | in `input_id` (column 4 of the BED); feature tables and BED names keep the label |
| `status`, `fully_mapped`, `no_domain_mode` | `map_completeness` (`complete` / `partial` / `unmapped` / `structure_only`) and `map_incomplete_reason` |
| `domain_length_aa`, `domain_length_nt` | `requested_length_nt` (= 3 × residues) and `mapped_length_nt` (nt actually projected) |
| `domain_genomic_start` / `_end` | `mapped_genomic_start` / `_end` |
| `protein_length_aa` | `gtf_protein_length_aa` (length implied by the annotated CDS) |
| `n_short_introns` | removed: every space between two exon lines is now an `intron` (no `gap` rows, no `--short-intron-nt`); short introns count in `domain_introns.*`, `n_introns_spanned` and `spanned_intron_nt` |
| `n_coding_exons_touched` | removed (= `n_coding_segments`) |
| `is_single_exon_domain`, `fraction_domain_in_largest_exon` | `is_single_cds_segment`, `fraction_domain_in_largest_cds_segment` (per CDS line of the GTF, which is not always an exon) |
| `intron_burden_nt` | `spanned_intron_nt` |

**Feature tables** (`isoform_structure.tsv`, `domain_cds_segments.tsv`, `domain_introns.tsv`; 35 → 26 columns):
- removed: `domain_id`; `cds_length_mismatch` and `cds_nt_remainder` (in the summary); the 6 `domain_overlap_*` coordinate columns (rows are split at the domain borders, so a `coding_overlap` row's own coordinates are the overlap);
- `feature_type` / `plot_group` `gap` and `feature_id` `gap_k` no longer occur (they are `intron` rows);
- renamed: `exon_number` → `gtf_exon_number`; `domain_overlap_fraction_of_domain` → `fraction_of_domain_in_cds_segment`; `domain_overlap_fraction_of_feature` → `fraction_of_cds_segment_in_domain`.

**Values that change without a column rename:**
- `input_id_type`: `protein` / `transcript` (how the id resolved; 2.4.0 wrote `ENSP` / `ENST`, also for RefSeq ids); `NA` when the id did not resolve.
- Refused queries keep what `map` had resolved before refusing them (ids, gene, contig, the annotated-CDS columns) instead of `NA`.
- `cds_incomplete`: `no` / `start` / `end` / `both` / `internal` / `NA`, from the vocabulary the GTF uses (GENCODE `cds_*_NF` tags; RefSeq `partial "true"` plus codon lines; `internal` = RefSeq partial CDS with both codons present). A GTF that records neither gives `NA` (2.4.0 said `no`). `cds_length_mismatch` is not raised when the 3' end is known to be missing.
- Programmed -1 frameshift (two CDS lines sharing a base, RefSeq PEG10): a range across the shared base no longer produces a spurious extra segment row, and `domain_blocks.bed` merges the two overlapping blocks into one (2.4.0 wrote overlapping blocks). `mapped_length_nt` counts that base once per CDS line (CDS coordinates).

**Input:**
- An invalid aa range (one coordinate, a single `0`, `aa_start > aa_end`, negative, fractional, non-numeric, or above 1,431,655,765) is now refused as `invalid_aa_range` in `unmapped_domains.tsv` (`aa_start` / `aa_end` = `NA`); 2.4.0 mapped `5 3` as complete with a wrapped length, and turned `0 10` or a non-numeric coordinate into a structure-only row. `id`, `id 0 0` still mean structure only.
- A row with a tab is split on tabs, so a `domain_id` may contain spaces; rows without tabs are split on whitespace as before.
- `input_id` is a label and need not be unique; a query is identified by `input_id` + `protein_id` + `aa_start` / `aa_end` (see the wiki, *Mapping*).

**Output selection:** `--output bed12` is removed: `domain_blocks.bed` is the `--bed12` flag, which adds it to any `--output` (`--output span --bed12` writes the summary, the span BED and the BED12). `--output all` still writes it. `--output bed12` now exits `1` with that hint.

**New files:** `--output span` also writes `domain_span_with_introns.tsv` (the span BED rows, 1-based, with the query's ids and aa range) and `--output isoform` also writes `isoform_structure.bed` (each query's transcript as a BED12 row); `--output all` writes both. Existing files are unchanged.

**`run_metadata.json`** is written by every `--output` (2.4.0: `all` only) and records more of the run: `command` (`map`), `bed12`, `annotation_kind` (`index` / `gtf`), `annotation_size_bytes`, and `annotation_source` as an absolute path (2.4.0: the path as typed, unescaped, so a path with `"` or `\` gave invalid JSON). `index_format_version` is now the format of the index loaded (3, 4, 5 or 6; `null` for a GTF); 2.4.0 wrote its own format whatever the index.

**Exit status:** `map` and `index` now exit `1` when an output cannot be written whole (disk full, I/O error), naming the file; 2.4.0 exited `0` and printed `Wrote` for a truncated file.

## `validate`

The seven tables of 2.4.0 are six in 2.5.0: the per-domain and the per-transcript tables of `--proteins` and `--transcripts` are merged, so one row holds every check of a query or a transcript. Every column is always present, `NA` when the input that gives it was not passed. The `map` runs validate makes itself are grouped in `validate_work/` (`structure`, `placements`, `recover_structure`, `recover_placements_structure`; 2.4.0: `validate_structure`, `validate_copies`, `validate_recover_structure`, `validate_recover_copies_structure`).

| 2.5.0 table | 2.4.0 tables | Changes since 2.4.0 |
|---|---|---|
| `validation_summary.tsv` (one row per query with a range; `input_id`, `protein_id`, `transcript_id`, `aa_start`, `aa_end`, in input order) | `validation_domains.tsv` + `adjusted_domains.tsv` | from `validation_domains`: `status`, `protein_status`, `protein_first_diff` → `map_vs_protein`; `n_diff` → `map_n_residue_diffs`; `diff_positions` → `map_diff_positions`; `notes` → `map_notes`. From `adjusted_domains`: `status` → `coordinate_status` (`unchanged` / `adjusted` / `recovered` / `no_coordinates`) plus `validate_completeness` / `validate_incomplete_reason`; `original_span` / `corrected_span` → `corrected_genomic_start` / `_end` (with `original_blocks` / `corrected_blocks`); `genome_nt_diffs` → `substituted_nt`; `aa_changes` → `mrna_vs_genome_aa_changes`; new `unresolved_aa_positions`. `original_blocks` is also filled with `--proteins` alone |
| `validation_summary.bed` | `adjusted_domains.bed` | colours below |
| `validation_transcripts.tsv` (one row per placed transcript; `transcript_id`, `protein_id`) | `validation_proteins.tsv` + `validation_transcripts.tsv` | from `validation_proteins`: `reference_id` → `fasta_protein_id`; `status` → `genome_vs_protein`; `reference_length_aa` → `protein_length_aa`; `n_diff` → `n_residue_diffs`; `cds_start_phase` removed. From `validation_transcripts`: `status` → `genome_vs_mrna` (`identical` only when the whole mRNA aligns; `utr_only`, `cds_substitution`, `cds_indel`, `cds_unaligned`, `unalignable`) and `mrna_vs_protein` (the mRNA translated in the protein's frame); `fasta_id` → `fasta_transcript_id`; `first_shifted_residue` → `first_coordinate_shift_aa`; `translation_vs_protein` → `mrna_vs_protein`; `mrna_outside_exons_nt` → `mrna_unaligned_terminal_nt`; new `cds_unaligned_nt`. Both `copies` → `n_placements`, `n_placements_matching_protein`, `n_placements_unchecked_protein`, `n_placements_matching_cds`, `n_placements_unchecked_cds` |
| `validation_differences.tsv` | `transcript_differences.tsv` | `protein_id` removed |
| `validation_summary_placements.tsv` | `adjusted_domains_copies.tsv` | the columns of `validation_summary.tsv`; `map_*` is the `--proteins` check of each other placement |
| `validation_transcripts_placements.tsv` (one row per other placement; `placement_of` = the run's transcript) | `transcript_copies.tsv` | the columns of `validation_transcripts.tsv` plus `placement_of`, for the placement itself: `copy_transcript_id` → `transcript_id`, `copy_chrom` / `copy_strand` → `chrom` / `strand`, `copy_status` → `genome_vs_mrna`, `copy_genome_vs_protein` → `genome_vs_protein`, `copy_cds_*` / `copy_mrna_outside_exons_nt` / `copy_alignment_source` → the same columns without `copy_` (`mrna_unaligned_terminal_nt`). The run's own statuses (`status`, `genome_vs_protein` of 2.4.0) are its row in `validation_transcripts.tsv` (join `placement_of` = `transcript_id`) |

**Copies are now placements.** What 2.4.0 called the copies of a transcript (its other placements: RefSeq `NM_x.2_1` on fix patches, alternate loci and chrY PAR, GENCODE `_PAR_Y`) are called placements: they are the same transcript placed on another contig, not gene copies, and no placement is the original. `--no-copies` is now `--no-placements`, with no alias: `--no-copies` is refused as an unknown option. By default the other placements are checked, as before. The tables, columns, `validate_work/` folders and the `placements_checked` / `no_placements` fields of `validation_metadata.json` follow the table above. `n_placements` counts the placements besides the queried one, as `copies` did.

A truncated or malformed `map` table (last line cut, missing fields, a bad number, summary and feature rows out of step) is refused with a one-line error naming the file and line; 2.4.0 stopped with a Python traceback or read the table partly.

**Protein statuses** (`genome_vs_protein`, `map_vs_protein`, `corrected_vs_protein`, and the new `mrna_vs_protein`): `frameshift` is gone. Two sequences of the same length that differ are `substitution`, however many residues differ and wherever they are (2.4.0 called more than 10 differences, or 3 or more covering over half their stretch, `frameshift`); `n_residue_diffs` and `diff_positions` list every difference as before, and the note `premature_stop` is added whenever the genome reads a stop among them. A different length is still `indel`. In `validation_summary.bed` (2.4.0 `adjusted_domains.bed`), orange is left for `indel` and `not_compared`: a domain 2.4.0 coloured orange as `frameshift` takes the colour of its `coordinate_status` (red adjusted, grey unchanged, blue recovered).

**Always the whole transcript:** the mRNA is aligned to the exons, UTRs included, whatever `--output` the run used; the column `aligned_on` is removed (it was `cds` for `--output coding` runs, where 2.4.0 aligned the CDS only, with `mrna_unaligned_terminal_nt` = `NA`). A run without `isoform_structure.tsv` has its structure regenerated from the run's annotation (`validate_work/structure`). The annotation is `--index` / `--gtf` (type read from the file, not the name) or, failing that, the one `run_metadata.json` records, used only when it is at an absolute path with the recorded size and kind; 2.4.0 used any recorded path that existed, relative ones resolved from the current directory. With `--transcripts` / `--alignments`, a `coding`, `introns` or `span` run made by 2.4.0 (no `run_metadata.json`) now needs `--index`; 2.4.0 aligned the CDS only (`coding`) or stopped (`introns`, `span`). `--proteins` alone is unchanged.

New file: `validation_metadata.json` records what the validate run used (the `map` run, the annotation and its origin, the structure, inputs, options, whether recovery ran, files written).

New: with `--proteins` and `--alignments`, validate also places the queries `map` refused as `domain_beyond_protein_length` (`coordinate_status` = `recovered`), through each transcript's `--alignments` record automatically (a `--recover-beyond-length` flag of the 2.5.0 development branch was removed). When `--alignments` is not given, pass `--allow-internal-recovery` with `--proteins` and `--transcripts` to allow recovery through validate's own alignment. Without either, nothing is recovered, as in 2.4.0.

## Python API

- `MappingResult.by_input_id` returns exactly the BED rows of that label's queries (2.4.0 matched names as a regular expression / substring).
- `MappingResult.write` writes booleans as `true` / `false`, so a written result reads back with the same types.
- `read_results_dir` types `fraction_domain_in_largest_cds_segment` (float) and `is_single_cds_segment` (boolean), and their 2.4.0 names.
- `MappingResult.span` (`domain_span_with_introns.tsv`) and `MappingResult.isoform_bed` (`isoform_structure.bed`); `by_input_id` also slices them.
- `output="bed12"` is refused (`ValueError`); pass `bed12=True` with any `output` (`Mapper.map`, `map_batch`, `map_query`).
- `Mapper.map` / `map_batch` raise `ValueError` for an invalid range, an id with whitespace, or a `domain_id` with a tab or line break; the temporary output directory is always removed.
- Plots (`plot`, `plot_all`, the HTML viewers and the CLI) draw one query at a time: a label shared by several queries gets one key per query (`<input_id>__<protein>_<start>-<end>`).
