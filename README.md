<p align="center">
  <img alt="fastCDS" width="300"
       src="https://raw.githubusercontent.com/SotoLF/fastCDS/main/wiki/images/fastcds_icon.png">
</p>

<h3 align="center">Fast protein-to-genome coordinate mapping</h3>
<p align="center"><em>Map protein features to their genomic CDS, exon, and intron structure.</em></p>

<p align="center">
  <a href="https://pypi.org/project/fastCDS/"><img alt="PyPI"
      src="https://img.shields.io/pypi/v/fastCDS?logo=pypi&logoColor=white&color=3775A9"></a>
  <a href="https://bioconda.github.io/recipes/fastCDS/README.html"><img alt="Bioconda"
      src="https://img.shields.io/conda/vn/bioconda/fastCDS?label=bioconda&logo=anaconda&logoColor=white&color=3C7E22"></a>
  <a href="https://pixi.sh/"><img alt="pixi"
      src="https://img.shields.io/badge/pixi-add%20fastCDS-yellow?logo=python&logoColor=white"></a>
  <a href="https://github.com/SotoLF/fastCDS/wiki"><img alt="Docs"
      src="https://img.shields.io/badge/docs-wiki-blueviolet?logo=gitbook&logoColor=white"></a>
  <a href="LICENSE"><img alt="License"
      src="https://img.shields.io/github/license/SotoLF/fastCDS?color=success"></a>
</p>

<p align="center">
  <img alt="fastCDS interactive isoform viewer"
       src="https://raw.githubusercontent.com/SotoLF/fastCDS/main/wiki/images/plot_isoform_stack.gif"
       width="840">
  <br>
  <em>The TP53 DNA-binding domain mapped across four isoforms on a shared genomic axis (self-contained interactive viewer).</em>
</p>

Map protein-domain amino-acid coordinates to genomic CDS, UTR, and intron structure from Ensembl, GENCODE, or NCBI RefSeq GTFs.

For each query, you can provide a `protein_id` or `transcript_id`, with an optional amino-acid range. fastCDS reports:

1. **Mapping** - *which exact genomic bases code this domain?*
2. **Structure** - *how is the whole transcript organised in 5'UTR / CDS / 3'UTR / intron, and where does the domain fall on it?*

The core mapper is written in C++17. Once the index is loaded, mapping takes about 1 µs per query. In practice, end-to-end performance is therefore dominated by output generation: ~5,800 queries/s for `--output isoform` and ~2,800 queries/s for `--output all` (measured before 2.5.0, whose new files cost about 3–5%). 

Output includes:

- BED12 tracks for IGV and UCSC
- Static figures in PDF, PNG, or SVG
- Interactive HTML viewers using vanilla JavaScript or Plotly

The Python API also returns pandas DataFrames.

**[Full documentation](https://github.com/SotoLF/fastCDS/wiki)**

## Install

```bash
pip install fastCDS                                 # pre-built wheel: binary + wrapper (Linux/macOS)
mamba install -c bioconda -c conda-forge fastCDS    # or via conda/mamba
pixi add -c bioconda -c conda-forge fastCDS         # or via pixi
```

The PyPI package includes the compiled binary on supported Linux/macOS platforms. On platforms without a pre-built wheel, such as Windows, pip builds from source. See [Installation](https://github.com/SotoLF/fastCDS/wiki/Installation) for requirements and build instructions.

Upgrading from 2.4.0: the output tables, some values and the index format changed (rebuild indexes); see [docs/MIGRATING_FROM_2.4.0.md](docs/MIGRATING_FROM_2.4.0.md).

## Quickstart

The basic workflow is:
- Build an index from a GTF or download a pre-built one.
- Map your domain queries.
- Plot the results.

```mermaid
flowchart TB
    GTF[GTF annotation] --> INDEX([fastCDS index])
    ZEN[Zenodo] --> FETCH([fastCDS fetch])
    INDEX --> IDX[index<br/>human.idx]
    FETCH --> IDX
    BED[query BED<br/>protein + aa range] --> MAP([fastCDS map])
    IDX --> MAP
    MAP --> TSV[isoform_structure.tsv]
    MAP --> BEDS[BED tracks<br/>coding / introns<br/>span / isoform + bed12]
    MAP --> TAB[feature + summary TSVs<br/>coding / introns<br/>mapping_summary]
    TSV --> PLOT([fastCDS plot])
    PLOT --> STATIC[static figure<br/>.pdf / .png / .svg]
    PLOT --> INTER[interactive viewer<br/>.html: js or plotly]
    BEDS --> IGV[genome browser<br/>IGV / UCSC]
    TAB --> AN[your analysis<br/>pandas / stats]

    classDef cmd fill:#2f6db0,color:#ffffff,stroke:#1c4a7d,stroke-width:1px;
    classDef file fill:#eef2ff,color:#111111,stroke:#9aa7d0,stroke-width:1px;
    class INDEX,FETCH,MAP,PLOT cmd;
    class GTF,ZEN,IDX,BED,TSV,BEDS,TAB,STATIC,INTER,IGV,AN file;
```

```bash
# 1. Build an index (once per annotation)
fastCDS index --gtf my.gtf --out human.idx   # build from a GTF you already have
# Or download a pre-built index from Zenodo
fastCDS fetch human --out human.idx

# 2. Map your domain queries
fastCDS map \
    --index human.idx \
    --bed queries.bed --out-dir results --output all --threads 8

# 3. Plot a single domain - the --out extension picks the format
fastCDS plot \
    --isoform results/isoform_structure.tsv \
    --input-id TP53_DBD \
    --out tp53_dbd.pdf              # static figure (.pdf/.png/.svg)
#   --out tp53_dbd.html            # interactive viewer (vanilla JS by default)
#   --out tp53_dbd.html --engine plotly
```

Run `fastCDS fetch list` to see every target and source.

The same workflow from Python:

```python
import fastCDS as fc

# 1. Get an index (one-time)
idx = fc.build_index("my.gtf", out="human.idx")    # build from a GTF; Path-returning
# idx = fc.fetch_index("human")                    # or grab a pre-built one from Zenodo

# 2. Map queries
mapper = fc.Mapper(index=str(idx))
result = mapper.map_batch([
    {"protein_id": "ENSP00000269305", "aa_start": 102, "aa_end": 292, "domain_id": "TP53_DBD"},
])
result.summary       # one-row DataFrame
result.isoform       # plot-ready DataFrame

# 3. Plot - the out extension picks the format; engine picks the HTML renderer
fc.plot(result, input_id="TP53_DBD", out="tp53_dbd.pdf")                    # static figure
fc.plot(result, input_id="TP53_DBD", out="tp53_dbd.html")                   # interactive (vanilla JS)
fc.plot(result, input_id="TP53_DBD", out="tp53_dbd.html", engine="plotly")  # interactive (plotly)
```

Full reference: [Building an index](https://github.com/SotoLF/fastCDS/wiki/Index), [Mapping](https://github.com/SotoLF/fastCDS/wiki/Mapping), [Plotting](https://github.com/SotoLF/fastCDS/wiki/Plotting), [Python API](https://github.com/SotoLF/fastCDS/wiki/Python-API).

## Checking a run against sequence

fastCDS places residues using only the annotation. That is exact when the domain coordinates come from the same annotation's proteins (Ensembl/GENCODE ENSPs of the same release), because those proteins are translated from the reference genome. With other sources (RefSeq, whose transcripts follow the mRNA, or UniProt) the reference genome can disagree with the protein. `fastCDS validate` checks a finished run (any `--output`) against the genome plus the sequences you have.

Which inputs do what:

```
fastCDS validate --results RUN --genome genome.fa             (always)
├── + --proteins ................. detect: does the genome at map's coordinates encode the protein?
├── + --transcripts .............. detect and correct: align each mRNA to its exons
│   └── + --alignments ........... use NCBI's alignment (validate's own when a record does not fit)
├── + --alignments only .......... NCBI's alignment, mRNA sequences read from the BAM
├── proteins + transcripts/BAM ... verify each correction: corrected_vs_protein (sequence encoded at the corrected coordinates vs the protein)
└── annotation known (--index) ... also check other placements (patches, alt loci, PAR)
```

| Annotation | Inputs |
|---|---|
| Ensembl / GENCODE | genome + proteins |
| RefSeq | genome + proteins + transcripts (+ NCBI BAMs for NCBI-identical coordinates) |
| UniProt | genome + proteins, with `--id-map` |

```bash
# proteins: detect and report
fastCDS validate --results results/ --genome GRCh38.fa --proteins protein.faa.gz

# transcripts: detect, report and correct the coordinates
fastCDS validate --results results/ --genome GRCh38.fa --transcripts rna.fna.gz

# both: also check that each protein matches its transcript's translation
fastCDS validate --results results/ --genome GRCh38.fa --proteins protein.faa.gz --transcripts rna.fna.gz

# RefSeq: use NCBI's own transcript-genome alignments instead of validate's
fastCDS validate --results results/ --genome GRCh38.fa --transcripts rna.fna.gz \
    --alignments GCF_000001405.40_GRCh38.p14_knownrefseq_alns.bam GCF_000001405.40_GRCh38.p14_modelrefseq_alns.bam
```

| Input | Tables | What they say |
|---|---|---|
| `--proteins` | `validation_transcripts.tsv`, `validation_summary.tsv` | translation of the reported bases vs the protein, for the whole annotated CDS (`genome_vs_protein`, per transcript) and for each domain at `map`'s coordinates (`map_vs_protein`, with `map_n_residue_diffs`, `map_diff_positions`, `map_notes`): `ok`, `substitution` (`R175W` = reference residue, position, genome residue; any number of residues of a same-length sequence), `indel` (the translation and the protein differ in length, whatever the cause; `diff_window_*` brackets the difference. It describes the proteins, not a nucleotide event: genome/mRNA indels are `cds_indels` in `validation_transcripts.tsv` and `transcript_insertion` / `transcript_deletion` in `validation_differences.tsv`) |
| `--transcripts` | `validation_transcripts.tsv`, `validation_differences.tsv`, `validation_summary.tsv`, `validation_summary.bed` | each mRNA aligned to its exons (`genome_vs_mrna`: `cds_indel` / `cds_substitution` for a difference in the CDS, `cds_unaligned` when no difference is found but the CDS is not shown to be compared whole, `utr_only` / `identical` only when it is, `identical` also needing the whole mRNA aligned; `cds_unaligned_nt` counts the coding bases not compared; `mrna_vs_protein` says whether the mRNA encodes the protein: its translation where it encodes the whole protein in one frame (the annotated start or the position the numbering check finds), whatever the annotation, the alignment or its coverage, and otherwise its annotated CDS (differences from the protein, programmed frameshifts); `first_coordinate_shift_aa` is the first residue, in the annotated CDS numbering, from which a genome/mRNA indel moves the coordinates of the annotated codons away from `map`'s (not the renumbering; NA when none moves)): every nucleotide difference placed on the genome (position, + strand genome and mRNA alleles, CDS/UTR, residue), and each domain's genomic blocks recomputed through the alignment: `coordinate_status` is `unchanged`, `adjusted` (moved) or `no_coordinates`, `substituted_nt` counts the domain bases where the mRNA and the genome differ, `mrna_vs_genome_aa_changes` lists the residues they encode differently, and `unresolved_aa_positions` the residues with a base without genomic coordinate (absent from the genome, unplaced, or past the annotated CDS), as ranges. With `--proteins` too, `corrected_vs_protein` describes the sequence the genome encodes at `corrected_blocks` compared with the protein: `ok` (identical), `substitution` (same length; any number of residues differ), `indel` (different length), `not_compared` (no residue could be compared); `NA` means no protein was given. It describes sequence agreement, not whether the coordinates are right or certain: the residues that differ are usually real differences between the mRNA and the genome (listed in `mrna_vs_genome_aa_changes`), and a domain inside a tandem repeat can translate correctly on a different copy of the repeat unit than the one another aligner chooses (protein agreement is not positional equivalence). BED colours follow the same values: red, adjusted and `ok`/`substitution` (or no `--proteins`); orange, `indel` (the genome there encodes a sequence of another length: a frame change, sequence divergence or another placement; check `mrna_vs_genome_aa_changes`) or `not_compared` (no comparison was made), to be looked at before use; grey, unchanged. Neither colour establishes the position in tandem repeats (`ambiguous_repeat`, and `cds_ambiguous_repeat` in `validation_transcripts`). With an `--alignments` record (`alignment_source` = `file`), a domain whose annotated CDS numbers the residues differently from the protein is renumbered from the protein's unique position in the mRNA; with validate's own alignment it is not. `validate_completeness` (`complete` / `partial` / `unmapped`) says how many of the requested bases have a coordinate in `corrected_blocks`, whatever the status; `validate_incomplete_reason` says why some have none: `gtf_incomplete` (residues the annotated CDS does not number, or numbers differently and that are not renumbered), `bam_unaligned` (left unplaced by the `--alignments` record), `internal_unaligned` (by validate's own alignment), `no_transcript`, `contig_not_in_genome` (the transcript or its contig is missing from the inputs), `unknown` |
| either, with the annotation known | `validation_transcripts_placements.tsv`, `validation_summary_placements.tsv`, columns `n_placements*` | the same checks on every other placement of the run's transcripts (see below) |

The tables merge what each input checks: `validation_summary.tsv` has one row per query with a range (`input_id`, `protein_id`, `transcript_id`, `aa_start`, `aa_end`, in input order: `input_id` is a label and may repeat), with `map`'s coordinates (`original_blocks`), the `--proteins` check at them (`map_*`) and the `--transcripts` correction; `validation_transcripts.tsv` has one row per placed transcript (`transcript_id` + `protein_id`), with its protein (`--proteins`) and its mRNA (`--transcripts` / `--alignments`). Every column is always present and is `NA` when the input that gives it was not passed, so the same reader works for any combination. Queries without a range (structure only) have a transcript row and no summary row. The `map` runs validate makes itself (structure, placements, recovered queries) are kept in `<out-dir>/validate_work/`.

Every column of these tables, and how `--max-positions` (default 20) caps the lists of differences, is described in [docs/VALIDATE_TABLES.md](docs/VALIDATE_TABLES.md).

**Domains past the annotated CDS (recovered automatically with `--proteins` and `--alignments`).** When the protein is longer than the annotated CDS (the mRNA carries codons the genome lacks), `map` refuses the queries that start past its end (`domain_beyond_protein_length`). Whenever `--proteins` and `--alignments` are both given, validate places them through the transcript's `--alignments` record: rows in `validation_summary.tsv` with `coordinate_status` = `recovered` (blue in the BED; orange when `corrected_vs_protein` is `indel` or `not_compared`), `original_blocks` and `map_*` `NA`. validate's own alignment is never used for this: without a usable record the row is `no_coordinates` with `validate_incomplete_reason` = `requires_alignments`. When the numbering is verified (the mRNA encodes the whole protein from the annotated start), residues past the annotated CDS are read in the mRNA and placed by the record, also in exons the annotation calls 3′ UTR; with a numbering that is not verified only the annotated CDS is read. `map`'s own queries are never read past the annotated CDS. `corrected_blocks` gives the bases placed, `unresolved_aa_positions` the residues without all three bases, and `validate_completeness` the domain. `no_reference`: the protein is not in `--proteins`; `beyond_protein`: residues past the end of the protein (all of them, unmapped; or the tail of the range, unresolved, the rest placed). `map`'s files are only read; a transcript with no accepted query is mapped without residues from the run's annotation into `<out-dir>/validate_work/recover_structure` (without the annotation those queries are not recovered, with a warning that counts them). Without `--proteins` or without `--alignments` nothing is recovered and validate says how many queries that leaves out; `recovery` in `validation_metadata.json` records whether it ran and how many queries were refused, recovered and left out. `validation_transcripts.tsv` (and `validation_transcripts_placements.tsv`) also has the protein of a transcript, or of another placement, with recovered queries only. The recovered queries are also mapped onto the other placements of their transcripts (`validation_summary_placements.tsv`); where `map` refuses them there too, they are recovered on that placement the same way (placements with no accepted query: `<out-dir>/validate_work/recover_placements_structure`).

The original outputs are never modified; corrected coordinates go to `validation_summary.tsv` / `.bed`. Alternative start codons, selenocysteine and `X` residues are tolerated and noted.

**Other placements.** RefSeq places some transcripts on more than one contig: PAR genes on chrX and chrY, genes on alternate loci, and genes whose region the GRC corrected in a fix patch (SHANK3 is on chr22 and on `NW_015148969.2`; NCBI names these placements `NM_x.2_1`, `NM_x.2_2`, ...). A query by protein id is mapped to the first placement, the one on the primary chromosome. When validate knows the annotation of the run (`--index` / `--gtf`, or the one recorded in `run_metadata.json`), it lists the other placements of each transcript of the run, maps the same queries onto them and checks them like the run's own: `validation_transcripts.tsv` counts them (`n_placements`: the placements besides the queried one; `0` without other placements, `NA` when they were not checked), those that match (`n_placements_matching_protein`: the placement's CDS translates to the protein; `n_placements_matching_cds`: the placement's CDS is the mRNA's, every coding base aligned) and those that could not be evaluated (`n_placements_unchecked_protein`, `n_placements_unchecked_cds`); `validation_transcripts_placements.tsv` has each other placement as a row with the columns of `validation_transcripts.tsv` plus `placement_of` (the run's transcript; `not_mapped` when `map` does not place the queries on it), and `validation_summary_placements.tsv` the domains on each placement with the columns of `validation_summary.tsv`. A transcript that differs from chr22 but matches the patch shows `cds_indel` with `n_placements_matching_cds` = 1, and `validation_transcripts_placements.tsv` names the patch (`NW_015148969.2`, `identical`). A placement on a contig missing from the genome FASTA (a primary-assembly FASTA with an annotation that has patches) is reported as `contig_not_in_genome`. Placements are linked by accession (RefSeq `_1`, `_2` suffixes, GENCODE `_PAR_Y`); Ensembl gives patch and alternate-locus transcripts their own ids, so those are not linked. `--no-placements` skips the check.

How a transcript is aligned to its exons: identical stretches are extended as far as they go; where the sequences stop agreeing, the next 20 bases they share again anchor the alignment, and the stretch in between is aligned with affine gap costs (match +1, mismatch -3, gap open -10, gap extend -1; `--align-scoring`; chosen against NCBI's own alignments of the RefSeq transcripts, and among equally good alignments gaps go 3', as in NCBI's). A block of unrelated bases is therefore described by the insertion, deletion and substitutions that explain it, as NCBI does (SHANK3 exon 12 on GRCh38: 39 mRNA-only bases, 1 substitution, 2 genome-only bases), not paired off base by base. The start needs the same evidence: when the first identical stretch is shorter than 20 bases and the sequences realign after mRNA-only bases (an mRNA 5' end the annotated exons do not cover), the alignment starts after those bases if that scores better (an unaligned mRNA end costs nothing, so the stretch's matches must outweigh the gap they avoid). 1-2 bases matching by chance then do not turn that end into an insertion (they are `mrna_unaligned_terminal_nt`, as with an `--alignments` soft clip), while a real identical start followed by an insertion, also in a repeat, is kept. The 3' end likewise: when fewer than 20 shared bases follow a difference near the end of the exons, the rest of the exons is aligned with the same costs if that scores above 0 (leaving it unaligned scores 0), so a substitution or an indel there is described and the bases after it placed (TAS2R42 on GRCh37: 2 substituted bases, 14 before the end); bases nothing supports, and genome-only bases at the very end, stay unplaced (`cds_unaligned_nt`). Limitations of validate's own alignment (use `--alignments` where they matter, e.g. RefSeq on alternate loci and patches): an mRNA 5' end the exons do not cover combined with substitutions in the first genomic bases can still leave a spurious insertion at the start (without `--proteins` the domains then shift; with it they are usually discarded as not numbered like the protein); in tandem repeats (VNTRs such as mucins, NBPF, FCGBP) where the mRNA has many bases the genome lacks, where those bases go is arbitrary, so domains there can land on another copy of the repeat unit than with another aligner, or stay unplaced; when the bases one sequence lacks add up to more than 5,000 at the point the alignment stops, it does not resume and the transcript may be `unalignable`; an indel within the last 20 bases of the mRNA is reached only when the bases after it outweigh its cost (otherwise those bases count in `mrna_unaligned_terminal_nt`); and a placement shifted inside a short repeat is possible (NBPF8, DMRTC1). A lone indel inside a repeat is placed at its 3'-most position (HGVS) and flagged `ambiguous_repeat`; `equivalent_start` / `equivalent_end` in `validation_differences.tsv` span every placement that gives the same sequences, so a placement chosen by another aligner can be recognised as the same event. Spaces between exons shorter than 30 nt are aligned with the exons, since the annotation often splits an exon around a transcript/genome indel; genome-only bases of the same length nearby are placed on the space when that gives the same sequence, or aligns the mRNA with no more mismatches than where the alignment put them (the annotation breaks the tie, never a better alignment: SYN2's 26-nt space on GRCh37); when an `--alignments` record skips exactly such a space with an `N` (a real short intron, e.g. XBP1's 26 nt), it is left out instead and not reported as a deletion. `D` (POLR2A), aligned bases and insertions are kept, and without a usable record the 30-nt rule applies.

`validation_differences.tsv` places each difference relative to the protein's CDS in the mRNA when `--proteins` verifies the numbering, or the shifted numbering is renumbered through an `--alignments` record, and relative to the annotated CDS otherwise. The stop codon is outside the CDS, as in the GTF. `residue` is then in the protein's numbering, that of the queries. An event with both coding and UTR bases stays one row, with `region` `5'UTR+CDS` or `CDS+3'UTR`, and only its coding bases count in `cds_transcript_only_nt` / `cds_substituted_nt`. mRNA bases before the first or after the last aligned base are not differences: `mrna_unaligned_terminal_nt` counts them, at the 5' and 3' ends (a soft or hard clip or a terminal insertion of an `--alignments` record, an mRNA end the annotated exons do not cover, or the end of the mRNA after the point where validate's own alignment stops before the end of the exons). Unaligned A bases at the 3' end (a poly(A) tail) are not counted, and unaligned bases inside the alignment are insertions, not counted here. It is NA with `aligned_on` = `cds` (only the CDS is aligned) or when the transcript was not aligned. Unlike `cds_unaligned_nt` (bases of the reference CDS not compared), it counts every unaligned terminal mRNA base, coding or not. `validation_transcripts_placements.tsv` reports it per placement. It was `mrna_outside_exons_nt` in fastCDS 2.4.0. `first_coordinate_shift_aa` uses the annotated CDS numbering by definition: it is the first residue, numbered as `map` numbers the queries, from which a genome/mRNA difference (an mRNA-only insertion entering the CDS, a deleted coding base, a coding base left unplaced, or bases of an annotated gap the mRNA has) moves the coordinates of the annotated codons. It excludes the renumbering: when the annotated CDS numbers the residues differently from the protein, the output coordinates differ from `map`'s from residue 1 (`coordinate_status`) whatever the column says. It marks the first residue that moves, not every later one (a later indel can bring the coordinates back), can be one residue before an indel in a repeat, and is NA when no difference moves an annotated codon (none in the CDS, or the GTF already models the indels) or the transcript was not aligned.

`genome_vs_mrna` reports a difference found in the CDS (`cds_indel`, `cds_substitution`) whatever the coverage; `utr_only` and `identical` say there is none, so they need the whole reference CDS compared (the protein's CDS when its frame is verified, the annotated one otherwise), and `identical` the whole mRNA as well (`mrna_unaligned_terminal_nt` = 0; with `aligned_on` = `cds` the UTRs are not evaluated and it is `NA`). Otherwise the status is `cds_unaligned`. `cds_unaligned_nt` has two frames: with the protein's, its coding bases outside the aligned span, counted on the mRNA (so `mrna_unaligned_terminal_nt` − `cds_unaligned_nt` is UTR); in the annotated frame, annotated coding bases left unplaced, counted on the genome. It is `NA` when the transcript could not be aligned, or when, without the protein's frame, an unaligned mRNA end may be coding: a 5' end (the protein can start before the annotated CDS) or a 3' end unless the annotated stop codon reads as a stop in the mRNA, in the frame of the annotated start. `n_placements_matching_cds` counts the `identical` / `utr_only` placements.

`--alignments` takes precomputed transcript-genome alignments (BAM, SAM or gzipped SAM; no index or samtools needed) and uses them instead of validate's own. NCBI publishes the alignments behind each RefSeq annotation release, for every placement including patches and alternate loci, in `RefSeq_transcripts_alignments/` of the release directory (for human GRCh38.p14: `https://ftp.ncbi.nlm.nih.gov/genomes/all/annotation_releases/9606/<release>/RefSeq_transcripts_alignments/`, `*_knownrefseq_alns.bam` for NM_/NR_ and `*_modelrefseq_alns.bam` for XM_/XR_); use the release of your GTF and `rna.fna`. Any spliced aligner's output works too (for example `minimap2 -ax splice --eqx`). For each transcript validate takes the record on the run's contig that overlaps the annotated exons; it falls back to its own alignment, and says why in `alignment_source` (`internal:not_in_file`, `other_contig`, `sequence_differs`, `exon_mismatch`, ...), when there is no record, when the record's sequence is not the `--transcripts` sequence (another version), or when the record aligns bases outside the annotated exons. Without `--transcripts`, the mRNA sequences are read from the records. RefSeq patch and PAR placements (`NM_x.2_1`) are matched to the sequence and alignments of `NM_x.2`.

For `--transcripts`, use the real mRNA sequences (RefSeq `rna.fna`, MANE `refseq_rna.fna`). `*_rna_from_genomic.fna` and Ensembl `cdna.all` are derived from the genome and will always agree with it. The mRNA is always aligned to the whole transcript (UTRs included). Runs made with `--output isoform` or `all` carry that structure; for the other outputs validate regenerates it from the run's annotation: `--index` / `--gtf`, or the one `run_metadata.json` records, used only while it is still at that path with the recorded size (the size flags a moved or replaced file; it does not prove the file is the same). When the annotation is unknown, validate stops and asks for `--index`. `--proteins` alone needs no annotation.

Inputs from different sources are checked before anything runs. If none of the run's chromosomes are in the genome (`chr1` vs `NC_000001.11`), pass `--chrom-alias` with NCBI's `*_assembly_report.txt` or a two-column name map. If none of the protein or transcript ids are in the FASTA, map them with `--id-map` / `--transcript-id-map`. A disagreement rate far above what real annotations show triggers a warning that the genome, GTF and sequences are probably from different assemblies or releases. The genome must be uncompressed (a `samtools faidx` index is used if present). For millions of domains, run `map` with `--batch-size` to bound its memory; `validate` writes its tables as it goes.

`fastCDS map` also explains queries it cannot resolve: when most query ids are missing from the index it reports what kind of ids the BED and the index contain (Ensembl, RefSeq, UniProt), and it exits with status 3 when nothing maps because the ids come from another annotation.

The summary also reports `cds_start_phase` and `cds_incomplete` (which end of the CDS the GTF says is missing: GENCODE's `cds_start_NF` / `cds_end_NF` tags, RefSeq's `partial "true"` with its `start_codon` / `stop_codon` lines - `internal` when both codons are there - and the first-CDS frame; `NA` when the GTF records neither). `map` follows the exon structure of the GTF: every space between two exon lines is an `intron`, whatever its length, in the structure tables, `domain_introns.*` and the intron counts. A few-nt space can be a transcript/genome indel the annotation models by splitting the exon (POLR2A, 2 nt) or a real short intron (XBP1, 26 nt); the GTF does not tell them apart, `validate` does by alignment (see the wiki, *Short introns, split exons and programmed frameshifts*). `n_coding_segments`, `is_single_cds_segment` and `fraction_domain_in_largest_cds_segment` count CDS segments (CDS lines of the GTF), which are not always exons: at a programmed frameshift RefSeq writes two CDS lines in one exon line. `validate` aligns the genome bases of the spaces under 30 nt with the exons (they may be indels). The exception: when the whole transcript is aligned through its `--alignments` record (`alignment_source` `file`, `aligned_on` `exons`), a space the record skips as an intron (an `N` operation spanning exactly that space) stays an intron; if the record cannot be used, the 30-nt rule applies.

## Validation + benchmarks

- **100% agreement with ensembldb** on 5,000 stratified queries (9 strata covering single/multi-exon, both strands, codon-split, selenoproteins, incomplete CDS) - zero off-by-ones, zero structural mismatches.
- **~980x faster than ensembldb and ~4,560× faster than Ensembl REST** - measured *end-to-end*: total wall time from process start to all results written, including the one-time index load, over N = 10,000 queries on one thread (fastCDS 5,886 q/s vs ensembldb 6.0 q/s; REST at N = 1,000, the largest it finishes). The gap grows with N because fastCDS amortizes its ~1.5 s index load; the per-query mapping itself, once loaded, is faster still.
- See [Performance and benchmarking](https://github.com/SotoLF/fastCDS/wiki/Performance-and-Benchmarking) for the full benchmark details and scaling results. Reproduce via [`reproduce_benchmarking_figures/benchmarks/README.md`](reproduce_benchmarking_figures/benchmarks/README.md).

## Notebooks

Worked examples under [`tutorial/`](tutorial/) - each opens in [Colab](https://colab.research.google.com/github/SotoLF/fastCDS) or [nbviewer](https://nbviewer.org/github/SotoLF/fastCDS). They reproduce the manuscript's example analyses; see [`reproduce_benchmarking_figures/README.md`](reproduce_benchmarking_figures/README.md) and [`reproduce_isoform_figures/README.md`](reproduce_isoform_figures/README.md) for run order.

| Notebook | What it covers |
|---|---|
| [`walkthrough_end_to_end.ipynb`](tutorial/walkthrough_end_to_end.ipynb) ([view on nbviewer](https://nbviewer.org/github/SotoLF/fastCDS/blob/main/tutorial/walkthrough_end_to_end.ipynb)) | Zero-to-figure tour: `fetch_index` -> BED prep -> `map_batch` -> all plot styles. The interactive HTML viewers only render on **nbviewer**, not GitHub. |
| [`reproduce_isoform_figures/`](reproduce_isoform_figures/) | Maps Pfam domains from each source isoform onto alternative isoforms and measures domain retention (intact, skipped, or trimmed). This reproduces **Figure 1C-F**. |
| [`software_comparison.ipynb`](reproduce_benchmarking_figures/notebooks/software_comparison.ipynb) | **Accuracy + speed**: per-category agreement vs `ensembldb` / GenomicFeatures / TransVar / Ensembl REST (Table S1), and throughput + RSS vs ensembldb / GenomicFeatures / geneplot / REST (Table S2), on the same human set. |
| [`scaling_and_ram.ipynb`](reproduce_benchmarking_figures/notebooks/scaling_and_ram.ipynb) | fastCDS measured against itself (not other tools): wall-clock + peak-RSS scaling curves, OpenMP speedup, and the `--batch-size` RAM cap at N = 1 M. |

## Citation

A formal citation will land when the accompanying manuscript is posted. Until then, please cite the repository URL: <https://github.com/SotoLF/fastCDS>. See also [`CITATION.cff`](CITATION.cff).

## License

MIT - see [LICENSE](LICENSE).

## Maintainers

- **Owner**: Luis F. Soto Ugaldi ([@SotoLF](https://github.com/SotoLF))
- **Collaborator**: George D. Muñoz Esquivel ([@george123ya](https://github.com/george123ya))

Issues and pull requests welcome.
