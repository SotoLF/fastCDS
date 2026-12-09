# `fastCDS validate` output tables: column reference

Every table `fastCDS validate` writes, column by column. The status values and the rules behind them are explained in the [README](../README.md#checking-a-run-against-sequence) and, in full, in `fastCDS validate --help`; this page lists what each column holds.

Two tables hold the results, whatever the inputs: `validation_summary.tsv` (one row per query with a range) and `validation_transcripts.tsv` (one row per placed transcript). Each row merges what every input checks, and every column is always present: a column is `NA` when the input that gives it was not passed (the `map_*` and protein columns need `--proteins`; the correction and mRNA columns need `--transcripts` and/or `--alignments`), and otherwise when the value does not apply or could not be measured (the transcript was not aligned, the protein is not in the FASTA, placements were not checked, ...).

| Table | Written | One row per |
|---|---|---|
| `validation_summary.tsv` | always | query with a range |
| `validation_transcripts.tsv` | always | placed transcript |
| `validation_differences.tsv`, `validation_summary.bed` | with `--transcripts` and/or `--alignments` | genome/mRNA difference; corrected domain |
| `validation_summary_placements.tsv`, `validation_transcripts_placements.tsv` | with the run's annotation known (`--index` / `--gtf` / `run_metadata.json`) and without `--no-placements` | query and placement; placement |

`validation_metadata.json` records the run: the `map` run read (`map_run`: its version, `--output` and annotation from `run_metadata.json`), the annotation used (`annotation`: path, kind, size and `origin`, `explicit` or `run_metadata`; `annotation_notes`: why the recorded one was not used), `structure_source` (`run:isoform_structure.tsv`, `run:domain_cds_segments.tsv` with `--proteins` alone, or `validate_work/structure`), the inputs with their sizes, the options, `placements_checked`, `recovery` (`active`: automatic with `--proteins` + `--alignments`, or opt-in with `--proteins` + `--transcripts` + `--allow-internal-recovery`; `inactive_because`: `no --proteins` / `no --alignments`; and the queries `map` refused as `domain_beyond_protein_length`: `refused_beyond_length`, `recovered`, `not_recovered_no_structure`, the ones of a transcript with no accepted query when the annotation is not known), the query counts (`mapped`, `recovered`), the files written and the command line. validate never writes `run_metadata.json`, which is `map`'s (and `--out-dir` defaults to the run's directory).

The `map` runs validate makes itself are kept in `validate_work/`: `structure` (a run without `isoform_structure.tsv`, remapped with `--output isoform` from the run's annotation, so the mRNA is always aligned to the whole transcript), `placements` (the queries mapped onto the other placements), `recover_structure` and `recover_placements_structure` (recovered queries of transcripts with no accepted query).

`--max-positions N` (default 20) caps the lists of differences: `diff_positions` (`validation_transcripts.tsv`), `map_diff_positions` and `mrna_vs_genome_aa_changes` (`validation_summary.tsv`, `validation_summary_placements.tsv`). Each shows its first `N` entries, comma-separated, and ends with `,...(+n)` when `n` more were found (`R5W,A9T,...(+1)`); with `N` = 0 only `,...(+n)` remains. `NA` means no difference. The counts (`n_residue_diffs`, `map_n_residue_diffs`) are never capped, and neither is `unresolved_aa_positions`.

## `validation_summary.tsv`: one row per query with a range

Rows follow the input order of the queries `map` accepted, then the recovered ones (queries `map` refused as `domain_beyond_protein_length`, placed through the `--alignments` record automatically with `--proteins` and `--alignments`, or through validate's own alignment with `--proteins`, `--transcripts`, and `--allow-internal-recovery`). `input_id` is a label and may repeat: a row is identified by `input_id`, `protein_id`, `transcript_id`, `aa_start`, `aa_end` and its order, as in `map`'s `domain_mapping_summary.tsv`; repeated identical queries give identical rows. Queries without a range (structure only) have no row here; their transcript is in `validation_transcripts.tsv`.

| Column | Meaning |
|---|---|
| `input_id`, `protein_id`, `transcript_id`, `chrom`, `strand`, `aa_start`, `aa_end` | The query and its placement |
| `original_blocks` | `map`'s coordinates (`NA` for recovered queries) |
| `map_vs_protein` (`--proteins`) | The genome at `map`'s coordinates of the domain, translated, against the protein: the values of `genome_vs_protein`, plus `beyond_reference` (the range ends past the FASTA protein); `NA` for recovered queries (`map` placed nothing) |
| `map_n_residue_diffs`, `map_diff_positions`, `map_notes` (`--proteins`) | As `n_residue_diffs`, `diff_positions` and `notes` of `validation_transcripts.tsv`, for the domain at `map`'s coordinates |
| `coordinate_status` | `unchanged`, `adjusted`, `recovered`, `no_coordinates` |
| `validate_completeness`, `validate_incomplete_reason` | Whether every requested base was placed, and why not |
| `corrected_genomic_start`, `corrected_genomic_end` | First and last base of `corrected_blocks` |
| `corrected_blocks` | The domain's coordinates after the alignment |
| `corrected_vs_protein` | What the genome encodes at `corrected_blocks` against the protein (`--proteins`): `ok`, `substitution`, `indel`, `not_compared`, `NA` |
| `substituted_nt` | Domain bases where the mRNA and the genome differ |
| `absent_in_genome_nt` | Domain bases of the mRNA that have no genomic position (transcript-only bases, or bases the alignment leaves unplaced); they are not in `corrected_blocks` |
| `ambiguous_repeat` | `true` when an indel inside the domain lies in a repeat |
| `mrna_vs_genome_aa_changes` | Residues the genome encodes differently from the mRNA at the corrected coordinates (mRNA residue, position, genome residue) |
| `unresolved_aa_positions` | Residues with at least one base without a genomic coordinate, as ranges (`1965-1970`) |

Columns from `coordinate_status` on need `--transcripts` and/or `--alignments`. `validation_summary.bed` has the corrected domains as BED12, coloured by status (see `fastCDS validate --help`).

## `validation_transcripts.tsv`: one row per placed transcript

One row per (`transcript_id`, `protein_id`) of the run, at its first query; a transcript whose queries were all recovered has one too.

| Column | Meaning |
|---|---|
| `transcript_id`, `protein_id`, `gene_name`, `chrom`, `strand` | The run's placement |
| `fasta_transcript_id` | The id looked up in the `--transcripts` FASTA (after `--transcript-id-map`) |
| `fasta_protein_id` | The id looked up in the `--proteins` FASTA (after `--id-map`) |
| `genome_vs_protein` | The whole annotated CDS read from the genome and translated, against the protein: `ok`, `substitution`, `indel`, `no_reference`, `contig_not_in_genome`, `unreadable_cds` |
| `protein_length_aa` | Length of the FASTA protein |
| `translated_length_aa` | Length of the translation of the annotated CDS (a stop codon written inside the last CDS line is dropped) |
| `n_residue_diffs` | Residues that differ; `NA` for `indel` |
| `diff_window_start`, `diff_window_end` | Protein residues affected: first and last differing residue (`substitution`), or for `indel` the stretch left after trimming the prefix and suffix the two sequences share; `NA` for `ok` |
| `diff_positions` | Differences as protein residue, position, genome residue (`R175W`), comma-separated |
| `notes` | What translation tolerated, comma-separated: `non_ATG_start`, `selenocysteine`, `pyrrolysine`, `ambiguous_residue`, `premature_stop`, `polya_completed_stop`, `fits_with_codon_lead_<n>` (another codon grid matches: runs from fastCDS < 2.4 ignored the first-CDS frame) |
| `genome_vs_mrna` | `cds_indel`, `cds_substitution`, `cds_unaligned`, `utr_only`, `identical`, `unalignable`, `no_transcript`, `contig_not_in_genome` |
| `mrna_vs_protein` | Whether the mRNA encodes the protein (`--proteins`): `ok`, `substitution`, `indel`, or `NA` |
| `alignment_source` | `file` (the `--alignments` record), `internal` (validate's own alignment), `internal:<reason>` (the file has no usable record, and why) |
| `cds_substituted_nt` | Coding bases where the mRNA and the genome differ |
| `cds_indels` | Coding insertion / deletion events between the mRNA and the genome |
| `cds_transcript_only_nt` | Coding bases in the mRNA and not in the genome (transcript insertions) |
| `cds_genome_only_nt` | Coding bases in the genome and not in the mRNA (transcript deletions) |
| `cds_unaligned_nt` | Bases of the reference CDS the alignment does not compare (`0`: compared whole) |
| `utr_events` | Differences entirely in the UTRs (an event with coding bases counts in `cds_indels` instead) |
| `cds_ambiguous_repeat` | `true` when a coding indel lies in a repeat, where other placements give the same sequences |
| `first_coordinate_shift_aa` | First residue (annotated numbering) from which a genome/mRNA difference moves the annotated codons away from `map`'s coordinates |
| `mrna_unaligned_terminal_nt` | mRNA bases before the first / after the last aligned base, coding or not, poly(A) excluded |
| `n_placements` | Placements of the transcript besides the queried one; `0` without other placements, `NA` when placements were not checked |
| `n_placements_matching_protein`, `n_placements_unchecked_protein` | Placements whose CDS translates to the protein; placements whose protein could not be checked (`not_mapped`, `no_reference`, `contig_not_in_genome`, `unreadable_cds`) |
| `n_placements_matching_cds`, `n_placements_unchecked_cds` | Placements with the mRNA's CDS, every coding base aligned (`identical` / `utr_only`); placements whose mRNA could not be checked (`not_mapped`, `unalignable`, `no_transcript`, `contig_not_in_genome`) |

`fasta_protein_id`, `genome_vs_protein` to `notes` and the `_protein` placement counts need `--proteins`; `fasta_transcript_id`, `genome_vs_mrna` to `mrna_unaligned_terminal_nt` and the `_cds` placement counts need `--transcripts` and/or `--alignments` (`mrna_vs_protein` needs both). For each kind, matching + not matching + unchecked = `n_placements`.

## `validation_differences.tsv`: one row per genome/mRNA difference

| Column | Meaning |
|---|---|
| `transcript_id`, `gene_name`, `chrom`, `strand` | The transcript |
| `region` | `5'UTR`, `CDS`, `3'UTR`, or `5'UTR+CDS` / `CDS+3'UTR` for an event with coding and UTR bases; the stop codon is 3'UTR |
| `kind` | `substitution`, `transcript_insertion` (mRNA bases the genome lacks), `transcript_deletion` (genome bases the mRNA lacks) |
| `genomic_start`, `genomic_end` | Genomic extent of the event; for an insertion, the two genome bases it falls between |
| `genome_allele`, `transcript_allele` | The bases, in the transcript's orientation; `-` for the empty side of an insertion or deletion |
| `transcript_position` | 1-based mRNA position of the event's first base (for a deletion, of the first mRNA base after it) |
| `residue` | First coding residue the event touches, in the protein's numbering when its frame is verified; `NA` outside the CDS |
| `ambiguous_repeat` | `true` when the indel can be placed elsewhere with the same sequences |
| `equivalent_start`, `equivalent_end` | Genomic span of every placement that gives the same sequences (`NA` for substitutions) |

## Other placements: `validation_summary_placements.tsv` and `validation_transcripts_placements.tsv`

RefSeq places some transcripts on more than one contig (`_1`, `_2` suffixes; GENCODE `_PAR_Y`). validate maps the run's queries onto every other placement and checks each like the run's own.

- `validation_summary_placements.tsv` has the columns of `validation_summary.tsv`, one row per query and other placement (`transcript_id`, `chrom`, `strand` of the placement). `map_*` is the `--proteins` check at `map`'s coordinates on the placement. A query repeated identically in the input is mapped once onto each placement.
- `validation_transcripts_placements.tsv` has the columns of `validation_transcripts.tsv` plus `placement_of` (the run's transcript), one row per other placement, with the placement's own checks. `genome_vs_mrna` / `genome_vs_protein` are `not_mapped` when `map` does not place the queries on the placement (its other columns are then `NA`, with the run's `protein_id` and `gene_name` and the placement's contig from the annotation). The `n_placements*` columns are `NA` here: they count the other placements of the run's transcripts. The run's own checks are its row in `validation_transcripts.tsv` (`placement_of` = `transcript_id`).
