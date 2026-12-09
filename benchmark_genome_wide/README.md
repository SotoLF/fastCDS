# fastCDS 2.5.0 genome-wide accuracy benchmark (GRCh37 and GRCh38)

This repository contains the data, scripts and results of the genome-wide accuracy benchmark of
[fastCDS](https://github.com/SotoLF/fastCDS) 2.5.0. It lets you:

- rebuild the accuracy tables from the published results in about a minute, with no external data;
- rerun the whole benchmark from NCBI's public files.

**What the benchmark measures.** fastCDS projects protein residue ranges onto genome coordinates. The
benchmark compares those coordinates with a ground truth taken from NCBI's own alignments of the RefSeq
mRNAs to the genome (`knownrefseq_alns.bam`). The truth is built without any fastCDS code. Two query sets
are used:

- **Discordant transcripts.** These are transcripts whose official alignment has an event in the CDS:
  substitution, insertion, deletion or clipped end. Every protein is cut into tiles of 20 aa, one every 10
  aa, so consecutive tiles overlap by 10 residues.
- **Concordant transcripts.** One query per transcript covers the whole protein.

**Scope.** This benchmark evaluates fastCDS 2.5.0 (index format v6) across all human RefSeq coding transcripts on GRCh38 and GRCh37 (zero transcripts excluded). Four modes are tested:

- **Map**: maps directly from the gene annotation file.
- **Internal**: checks and adjusts coordinates using fastCDS's built-in alignment against the transcript sequence (no BAM file, main chromosome only).
- **BAM (no placements)**: uses NCBI's official transcript-to-genome alignment on the main chromosome only (does not check patches or alternate regions).
- **BAM + placements**: uses NCBI's official alignment on the main chromosome and also checks genome patches and alternate regions when part of a transcript is missing from the main chromosome.

## Contents

```
README.md                 this file
MANIFEST.tsv              NCBI input files: archived URL, release, size, md5, sha256, preparation
environment/
  software_versions.tsv   fastCDS commit/tree and binary sha256, compiler, Python, samtools, OS
  machine.txt             hardware and system of the published runs
  index_SHA256SUMS        sha256 of the two fastCDS indexes used by the published runs (provenance)
scripts/
  config.sh               paths and parameters shared by every step (sourced, not run)
  s1_build_truth.sh       transcript selection, discordance classes, ground truth, tiles
  s2_build_index.sh       fastCDS index of each NCBI GTF (sha256 compared with the published one, for information)
  s3_run_tiles.sh         fastCDS map + validate (internal, bam, bamplacements) on the 20/10 tiles
  s4_evaluate_tiles.sh    scoring of the tiles against the truth
  s5_run_concordant.sh    fastCDS on the concordant transcripts (whole proteins) and scoring
  s6_tables.sh            accuracy tables T1-T16
  s7_compare.sh           compares regenerated files with the published ones
  lib/                    Python helpers called by the steps (standard library only)
grch38/  grch37/          one directory per assembly, same layout
  inputs/                 fastCDS queries and sha256 of the NCBI files used
  truth/                  ground truth
  results/tiles/          evaluation of the 20/10 tiles
  results/concordant/     evaluation of the concordant whole proteins
tables/                   accuracy tables (TSV) and TABLES.md (all tables, with titles)
```

Per assembly:

| File | Content |
|---|---|
| `inputs/queries_discordant_w20_s10.tsv.gz` | 20/10 tiles of the discordant transcripts (`protein_id aa_start aa_end domain_id`); the input of step 3 |
| `inputs/queries_concordant.tsv.gz` | one whole-protein query per concordant transcript; the input of step 5 |
| `inputs/input_sha256.tsv` | sha256 of the NCBI files as used (genome and GTF uncompressed) |
| `truth/transcripts.tsv.gz` | every RefSeq NM_ transcript examined: status (concordant / discordant / excluded:reason), CDS offset, event classes, CIGAR operations |
| `truth/events.tsv.gz` | alignment events (CIGAR operations) of the discordant transcripts, in mRNA coordinates |
| `truth/residues.tsv.gz` | truth per residue: three genome positions per codon (0 = base not placed by NCBI), primary contig |
| `truth/placement_residues.tsv.gz` | the same on every other contig the transcript aligns to (alternative placements) |
| `truth/expected_w20_s10.tsv.gz` | expected genome blocks per query: tiles and `concordant_whole` proteins |
| `results/tiles/tile_results.tsv.gz` | one row per tile: truth state, map acceptance, discordance type, and per mode the class, blocks, status, completeness and placements |
| `results/tiles/residue_results.tsv.gz` | one row per residue, class per mode |
| `results/tiles/transcript_results.tsv.gz` | one row per transcript, tiles and residues correct per mode |
| `results/tiles/summary.json` | totals of the evaluation (tile, residue and placement classes per mode) |
| `results/tiles/overlap_inconsistencies.tsv` | residues shared by two overlapping tiles with different codons (empty: none) |
| `results/tiles/placements_tables/` | fastCDS `validation_summary_placements.tsv` of each bamplacements batch |
| `results/tiles/step_times.tsv` | wall time, maximum RSS and exit code of every fastCDS step |
| `results/concordant/summary_by_category.tsv` | exact / seq_equivalent / alt_placement / wrong / missing per mode |
| `results/concordant/query_results.tsv.gz`, `transcript_results.tsv.gz` | per query and per transcript |
| `results/concordant/placements_tables/`, `validate_logs/`, `step_times.tsv` | placements tables, validate messages and step times |

## Main results

### How the test set is built

Not every protein segment exists in the genome assembly. When a transcript has extra bases that are missing from both the main chromosome and every genome patch, even NCBI cannot place those bases anywhere in the assembly. Those unresolvable tiles are removed before scoring so that accuracy is measured only on tiles that actually exist in the genome (on the main chromosome or on a patch).

```text
GRCh38: 69,633 human RefSeq coding transcripts (0 excluded)
├── 69,457 matching the genome (99.75%) ──► 1 whole-protein check each (69,456 / 69,457 exact)
└── 176 with differences (0.25%) [A1=88, A2=18, B=56, C=3, D=11] ──► 20,649 tiles (20 aa, step 10 aa)
    ├── 83 unresolvable tiles (0.40%) [missing from main chromosome and every patch: 20 partial, 63 completely absent]
    │   └── excluded from test (even NCBI has no complete coordinates in GRCh38.p14)
    └── 20,566 resolvable tiles (99.60%) ◄── test set (all 176 transcripts have ≥1 resolvable tile)
        ├── 19,232 complete on the main chromosome
        └──  1,334 complete only on a genome patch or alternate region (283 partial + 1,051 absent on main chromosome)

GRCh37: 67,161 human RefSeq coding transcripts (0 excluded)
├── 64,908 matching the genome (96.65%) ──► 1 whole-protein check each (64,907 / 64,908 exact)
└── 2,253 with differences (3.35%) [A1=1,669, A2=158, B=369, C=46, D=11] ──► 188,629 tiles (20 aa, step 10 aa)
    ├── 2,779 unresolvable tiles (1.47%) [missing from main chromosome and every patch: 780 partial, 1,999 completely absent]
    │   └── excluded from test (includes 3 transcripts with 0 resolvable tiles anywhere in GRCh37.p13)
    └── 185,850 resolvable tiles (98.53%) ◄── test set (2,250 of 2,253 transcripts have ≥1 resolvable tile)
        ├── 184,076 complete on the main chromosome
        └──   1,774 complete only on a genome patch or alternate region (427 partial + 1,347 absent on main chromosome)
```

### Accuracy by category and mode (resolvable tiles)

Transcripts with differences are grouped into five exclusive categories:
- **A1**: single-letter sequence differences only (substitutions).
- **A2**: extra bases in the genome that are absent from the transcript.
- **B**: extra bases in the transcript that are absent from the main chromosome.
- **C**: coding sequence starts outside the main chromosome.
- **D**: special translation rules (11 transcripts: programmed frameshifts in OAZ1, OAZ2, OAZ3, PEG10, and stop-codon readthrough in VEGFA).

#### GRCh38 (20,566 resolvable tiles; 83 unresolvable tiles excluded)

| Category | Resolvable tiles (excluded) | Map | Internal | BAM (no placements) | BAM + placements |
|---|---:|---:|---:|---:|---:|
| **A1** (substitutions only) | 5,722 *(0)* | 5,722 (100.00%) | 5,722 (100.00%) | 5,722 (100.00%) | 5,722 (100.00%) |
| **A2** (extra bases in genome) | 1,361 *(0)* | 1,228 (90.23%) | 1,361 (100.00%) | 1,361 (100.00%) | 1,361 (100.00%) |
| **B** (extra bases in transcript) | 13,033 *(83)* | 8,442 (64.77%) | 10,346 (79.38%) | 11,708 (89.83%) | 13,033 (100.00%) |
| **C** (coding start outside chromosome) | 66 *(0)* | 0 (0.00%) | 0 (0.00%) | 57 (86.36%) | 66 (100.00%) |
| **D** (special translation rules) | 384 *(0)* | 384 (100.00%) | 384 (100.00%) | 384 (100.00%) | 384 (100.00%) |
| **All resolvable tiles** | **20,566** *(83)* | **15,776 (76.71%)** | **17,813 (86.61%)** | **19,232 (93.51%)** | **20,566 (100.00%)** |
| **Transcripts (all resolvable tiles exact)** | **176** *(0)* | **113 (64.20%)** | **123 (69.89%)** | **124 (70.45%)** | **176 (100.00%)** |

#### GRCh37 (185,850 resolvable tiles; 2,779 unresolvable tiles and 3 fully unresolvable transcripts excluded)

| Category | Resolvable tiles (excluded) | Map | Internal | BAM (no placements) | BAM + placements |
|---|---:|---:|---:|---:|---:|
| **A1** (substitutions only) | 134,491 *(0)* | 134,491 (100.00%) | 134,491 (100.00%) | 134,491 (100.00%) | 134,491 (100.00%) |
| **A2** (extra bases in genome) | 11,015 *(0)* | 9,971 (90.52%) | 11,004 (99.90%) | 11,015 (100.00%) | 11,015 (100.00%) |
| **B** (extra bases in transcript) | 37,672 *(2,583)* | 18,643 (49.49%) | 34,270 (90.97%) | 36,423 (96.68%) | 37,672 (100.00%) |
| **C** (coding start outside chromosome) | 2,288 *(196)* | 0 (0.00%) | 0 (0.00%) | 1,763 (77.05%) | 2,288 (100.00%) |
| **D** (special translation rules) | 384 *(0)* | 384 (100.00%) | 384 (100.00%) | 384 (100.00%) | 384 (100.00%) |
| **All resolvable tiles** | **185,850** *(2,779)* | **163,489 (87.97%)** | **180,149 (96.93%)** | **184,076 (99.05%)** | **185,850 (100.00%)** |
| **Transcripts (all resolvable tiles exact)** | **2,250** *(3)* | **1,815 (80.67%)** | **2,030 (90.22%)** | **2,111 (93.82%)** | **2,250 (100.00%)** |

- **Why each step improves:** `Internal` fixes nearly all cases where bases differ or are deleted from the transcript without needing a BAM file. `BAM (no placements)` resolves every tile that exists on the main chromosome (19,232 / 19,232 in GRCh38; 184,076 / 184,076 in GRCh37), but cannot reach tiles that only exist on genome patches (categories B and C). `BAM + placements` also checks patches and alternate regions, resolving 100% of resolvable tiles.
- **Note on the BAM modes:** Both BAM modes use the same NCBI alignment as the reference truth, so their scores measure how faithfully fastCDS projects coordinates from that alignment rather than independent alignment accuracy. `Map` and `Internal` do not use the BAM.
- **Matching (concordant) transcripts:** Every mode gets **69,456 / 69,457 (99.999%)** exact on GRCh38 and **64,907 / 64,908 (99.998%)** exact on GRCh37. The single difference in each genome is the same transcript (`NM_001424184.1`), whose stop codon is completed by a poly-A tail (1 base shorter in the gene annotation).
- Full breakdown tables (primary-only strict metrics, extended metrics, residue counts, and placement details) are in `tables/` (`t15e_resolvable_by_mode.tsv` holds the resolvable-tile table above).

## Definitions

- **Transcript status (step 1).** A RefSeq NM_ transcript is examined when:
  - its CDS lies on one NC_ contig;
  - it has exactly one usable record in `knownrefseq_alns.bam` (`samtools view -F 0x904`, no `M`/`H`
    operations, same strand and length);
  - its mRNA translates to the RefSeq protein.

  A transcript is *discordant* if the alignment has an `X`, `I`, `D` or soft clip within the CDS, and
  *concordant* otherwise. Transcripts failing a condition are *excluded* with a reason.
- **Discordance type** (assigned by the evaluator, exclusive):
  - **A1**: substitutions only;
  - **A2**: bases only in the genome (deletions in the mRNA);
  - **B**: bases only in the mRNA (insertions or clipped ends);
  - **C**: the CDS starts outside the chromosome sequence;
  - **D**: translation exceptions (programmed ribosomal frameshifts in OAZ1–3 and PEG10, or `transl_except` stop-codon readthrough in VEGFA).
- **Truth state of a tile.** *Complete* when NCBI places every base of the requested residues on the
  primary contig. *Partial* when it places only some of them. *Empty* when it places none.
- **Tile classes** (first rule that applies):
  1. *not_evaluable*: the reference is not complete;
  2. *no_result*: fastCDS returns no blocks;
  3. *incorrect*: wrong contig, or a returned position is not a truth position; subtype
     `seq_equivalent` when the genomic sequence is identical;
  4. *partial*: every returned position is right but some are missing;
  5. *correct*: exactly the truth positions.

  A tile with an empty or partial reference is never counted correct.
- **Strict metric (main).** Evaluable = complete reference; accuracy = correct / evaluable;
  coverage = tiles with returned blocks / evaluable.
- **Extended metric (T13, complementary).** Partial references are also evaluable. A tile is correct
  when its blocks equal NCBI's available blocks.
- **Accepted / refused.** These refer to `map`. A tile is refused when it starts beyond the protein length
  of the GTF CDS (`domain_beyond_protein_length`). With `--proteins` and `--alignments`, validate 2.5.0
  recovers refused tiles in the `bam` and `bamplacements` modes. `map` and `internal` return nothing for them.
- **Placements.** In `bamplacements`, validate also places each query on the other contigs the transcript aligns
  to, such as alternative loci and patches. Each of these other placements is scored against the placement
  truth and reported separately; a correct one never changes the class of the primary placement.
- **Residues.** A residue is scored when every covering tile that returns blocks can be split into codons.
  Overlapping tiles must give the same codon for each shared residue; `overlap_inconsistencies.tsv` is
  empty in both assemblies.

## Tables

`tables/TABLES.md` gives every table with its title; each table is also a TSV. The numbering (T1–T14)
follows the definitive 2.5.0 report; T15 and T16 complete it.

| Table | Content |
|---|---|
| T1, T1b, T1c | transcripts by status and discordance type; event classes |
| T2 | transcript-level accuracy by type and mode, with residues |
| T3 | tiles: accepted / refused by map, truth state |
| T4, T4b | strict tile accuracy and coverage; returned blocks on not-evaluable tiles |
| T5, T5b | recovery of refused tiles; alternative placements |
| T8–T11 | partial references, causes of unplaced bases, residue denominators, partial placements |
| T12a–d | summary: tiles, residues, transcripts, not-evaluable tiles (four columns: Map, Internal, BAM, Placements) |
| T13a–d | extended metric, placements contribution, strict versus extended |
| T14a–d | whole-transcript resolution with placements; unresolved tiles |
| T15a–e | breakdown by type A1 / A2 / B / C / D: reference state, map acceptance, primary-only accuracy, placements, and resolvable-tile accuracy across all four modes (`t15e_resolvable_by_mode.tsv`) |
| T16 | concordant transcripts, whole proteins |

## Quick reproduction: tables from the published results

This needs only this repository and Python 3.8 or later, with no other packages:

```bash
scripts/s6_tables.sh                 # -> rerun/tables (about 1 minute)
scripts/s7_compare.sh                # -> "identical" for every table
```

## Full reproduction

### Requirements

The published runs used the versions below (`environment/software_versions.tsv`):

- **OS:** Linux x86_64, run on Ubuntu 20.04.
- **Build tools:** a C++17 compiler (g++ 9.4.0) and CMake ≥ 3.16 (3.16.3), to build fastCDS.
- **Python:** 3.8 or later, standard library only. fastCDS validate ran with Python 3.9.12; truth,
  evaluation and tables with Python 3.8.
- **samtools:** 1.25 (step 1 and genome indexing).
- **GNU time:** `/usr/bin/time` (step times).

Expected resources:

| Item | Requirement |
|---|---|
| Disk for the NCBI files | about 11 GB, prepared |
| Disk for raw fastCDS outputs (`WORK_DIR`) | about 2 GB (GRCh38) and 11 GB (GRCh37); removed after each evaluation |
| RAM | below 2 GB per fastCDS step (8 GB cap) |
| RAM for truth and evaluation | below 1 GB |

### 1. fastCDS

The benchmark runs with the fastCDS of the repository it is in, so one clone of `main` is enough:

```bash
git clone https://github.com/SotoLF/fastCDS.git
cd fastCDS
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build -j8
build/fastCDS --version              # fastCDS 2.5.0 (index format v5)
cd benchmark_genome_wide             # the steps below run from here
```

`FASTCDS_SRC` defaults to that repository; set it to use another built checkout. The steps that run
fastCDS (s2, s3, s5) compare its code (`src/`, `include/`, `CMakeLists.txt` and
`python/fastCDS/validate.py`, committed and local changes) with the code of the published runs (commit
`426694e`). Only that code is compared, so commits that change only the documentation or this benchmark run
the same fastCDS. When it differs, the steps still run and warn that the results may differ;
`scripts/s7_compare.sh` then says whether they do. With g++ 9.4.0 and CMake 3.16.3, the build of the
published runs had sha256 `4a0feb3f…910101d0`. Validate is `python/fastCDS/validate.py`; it is run with the
build's binary through `FASTCDS_BIN`.

### 2. Input data (NCBI, downloaded manually)

The NCBI files are not in this repository. `MANIFEST.tsv` lists each one with:

- its archived URL;
- the RefSeq annotation release;
- its size and NCBI md5 (the archive's `md5checksums.txt`);
- the sha256 of the file as used.

The URLs point to NCBI's archive of each annotation release, which does not change when a newer release
is published:

- GRCh38.p14, RefSeq annotation `GCF_000001405.40-RS_2025_08`:
  `https://ftp.ncbi.nlm.nih.gov/genomes/all/annotation_releases/9606/GCF_000001405.40-RS_2025_08/`
- GRCh37.p13, RefSeq annotation `GCF_000001405.25-RS_2024_09`:
  `https://ftp.ncbi.nlm.nih.gov/genomes/all/annotation_releases/9606/GCF_000001405.25-RS_2024_09/`

Five files are needed per assembly, under the accession prefix `GCF_000001405.40_GRCh38.p14` or
`GCF_000001405.25_GRCh37.p13`:

- `_genomic.fna.gz`;
- `_genomic.gtf.gz`;
- `_rna.fna.gz`;
- `_protein.faa.gz`;
- `RefSeq_transcripts_alignments/_knownrefseq_alns.bam`.

On 2026-12-08, the md5 listed by NCBI at these URLs was identical to the md5 of the files used, for all
ten files.

Place and prepare them as follows (`DATA_DIR` defaults to `./data`):

```bash
for a in grch38 grch37; do
  case $a in grch38) R=GCF_000001405.40-RS_2025_08; P=GCF_000001405.40_GRCh38.p14 ;;
             grch37) R=GCF_000001405.25-RS_2024_09; P=GCF_000001405.25_GRCh37.p13 ;; esac
  U=https://ftp.ncbi.nlm.nih.gov/genomes/all/annotation_releases/9606/$R
  mkdir -p data/$a && cd data/$a
  for f in ${P}_genomic.fna.gz ${P}_genomic.gtf.gz ${P}_rna.fna.gz ${P}_protein.faa.gz; do wget -nv $U/$f; done
  wget -nv $U/RefSeq_transcripts_alignments/${P}_knownrefseq_alns.bam
  wget -qO- $U/md5checksums.txt | grep -E "_(genomic.fna|genomic.gtf|rna.fna|protein.faa).gz$|knownrefseq_alns.bam$" \
    | sed 's#\./RefSeq_transcripts_alignments/#./#' | md5sum -c -     # every line: OK
  gunzip ${P}_genomic.fna.gz ${P}_genomic.gtf.gz       # rna and protein stay compressed
  samtools faidx ${P}_genomic.fna
  cd ../..
  (cd data/$a && sha256sum -c ../../$a/inputs/input_sha256.tsv)  # every line: OK
done
```

### 3. Steps

Each step takes the assembly as its argument. This is the flow that was verified end to end
(2026-12-08, tree `25e86f96`). Steps 3–5 read the truth and queries regenerated by step 1:

```bash
# FASTCDS_SRC defaults to the fastCDS repository this benchmark is in (built as in step 1)
export SAMTOOLS=/path/to/samtools          # samtools 1.25
for a in grch38 grch37; do
  scripts/s1_build_truth.sh $a                                                   # ~2 min
  scripts/s2_build_index.sh $a                                                   # ~15 s
  QUERIES=rerun/$a/inputs/queries_discordant_w20_s10.tsv.gz scripts/s3_run_tiles.sh $a   # GRCh38 ~2 min, GRCh37 ~13 min
  TRUTH_DIR=rerun/$a/truth scripts/s4_evaluate_tiles.sh $a                       # ~0.2-2 min
  QUERIES=rerun/$a/inputs/queries_concordant.tsv.gz TRUTH_DIR=rerun/$a/truth \
    scripts/s5_run_concordant.sh $a                                              # ~15-18 min
done
scripts/s6_tables.sh rerun         # tables from the regenerated results
scripts/s7_compare.sh              # regenerated files versus the published ones
```

The times are those of the verified rerun on the machine in `environment/machine.txt` (56 min in total).

**Where things go:**
- Every step writes under `OUT_DIR` (default `./rerun`), never over the published files.
- Raw fastCDS outputs go to `WORK_DIR` (default `./work`). They are removed after each evaluation unless
  `KEEP=1`.
- Without `QUERIES` and `TRUTH_DIR`, steps 3–5 read the published `inputs/` and `truth/` instead.

**Environment variables** (`scripts/config.sh`):
- `DATA_DIR`, `WORK_DIR`, `OUT_DIR` and `INDEX_DIR`: data, scratch, output and index directories;
- `FASTCDS_SRC`: the built fastCDS checkout (default: the repository this benchmark is in);
- `PYTHON`: Python for truth, evaluation and tables;
- `VALIDATE_PYTHON`: Python for fastCDS validate;
- `SAMTOOLS`: the samtools binary;
- `KEEP`: set to 1 to keep raw outputs.

### Exact fastCDS commands and parameters

These are run for each batch (`scripts/s3_run_tiles.sh`, `scripts/s5_run_concordant.sh`). Each step runs
under `ulimit -v` of 8 GB and `/usr/bin/time -v`.

```bash
fastCDS index --gtf <asm>_genomic.gtf --out <asm>_v5.idx
fastCDS map --index <asm>_v5.idx --bed bNNNN.tsv --out-dir bNNNN_map --output coding --threads 8 --batch-size 5000
python validate.py --results bNNNN_map --genome GENOME --transcripts RNA --proteins PROTEIN --index IDX --out-dir bNNNN_internal  --no-placements
python validate.py --results bNNNN_map --genome GENOME --transcripts RNA --proteins PROTEIN --index IDX --out-dir bNNNN_bam       --alignments BAM --no-placements
python validate.py --results bNNNN_map --genome GENOME --transcripts RNA --proteins PROTEIN --index IDX --out-dir bNNNN_bamplacements --alignments BAM
```

| Parameter | Value |
|---|---|
| Tiles | 20 aa, step 10 aa (`build_truth_tiles.py --tilings 20:10`) |
| Batches | single batch by default (`TILE_TX_PER_BATCH=0`, `CONC_TX_PER_BATCH=0`; override with a positive number on low-RAM machines) |
| `map` | `--output coding --threads 8 --batch-size 5000` |
| Memory cap | off by default (`MEM_LIMIT_GB=0`; set `MEM_LIMIT_GB=8` to cap virtual memory per step) |
| Truth | `samtools view -F 0x904` of `knownrefseq_alns.bam`; primary contig and placement contigs |

## Verification of this repository

This package was assembled from the definitive runs of 2026-12-07 (tree `25e86f96`). Its results and tables
were then regenerated with tree `622fa849`, which renames copies to placements (see below).

**Rerun with tree `622fa849` (2026-12-09).** fastCDS commit `426694e` renames the validate option, files and
columns about copies to placements (`--no-placements`, `validation_summary_placements.tsv`). The scripts,
the `bamplacements` mode, the result columns and the tables were renamed the same way; `copy_residues.tsv.gz`
became `placement_residues.tsv.gz` (same rows). Steps s2–s7 were run with a fresh Release build of that tree,
on the published truth and queries. After renaming copy/copies to placement/placements in the earlier
files, all 89 regenerated files (tile, residue, transcript, placement and concordant results, and tables
T1–T16) are identical to those of tree `25e86f96`, and both indexes have the same sha256. The published
`results/` and `tables/` come from this rerun.

**Full rerun (2026-12-08, tree `25e86f96`).** Steps s1–s7 were run from scratch for both assemblies, with the flow above:
- fastCDS was a fresh clone at tree `25e86f96`, built with g++ 9.4.0; its binary sha256 is identical to
  that of the published runs;
- samtools 1.25;
- the NCBI files were decompressed and indexed again.

Every regenerated file is identical to the published one:
- truth and queries;
- both indexes (sha256);
- tile, residue, transcript, placement and concordant results, compared row by row with the definitive files;
- tables T1–T16.

The earlier checks below were made when the package was assembled:

- **Tables.** `scripts/s6_tables.sh`, applied to the files of this repository, reproduces the definitive
  2.5.0 tables:
  - T1–T14: identical row by row, once the definitive tables are restricted to 2.5.0 and their labels
    are translated. Only T9 lists its rows in another order.
  - T15: identical to the per-type counts extracted earlier from the same evaluation.
  - T16: identical to the definitive concordant summary.
- **Evaluator.** `lib/evaluate_tiles.py`, run with the truth of this repository, gives byte-identical
  output to the original evaluator run with the original truth. The test used a set of GRCh38 20/10
  validate outputs.
- **Helper scripts.** The other files in `lib/` (except `accuracy_tables.py`) are copies of the original
  scripts. The only code changes are the import path and the placement names.
- **Batches.** The batch files built by `scripts/config.sh` (`split_batches`) are byte-identical to the
  published batches: 2 batches for GRCh38 and 23 for GRCh37.
- **NCBI files.** The ten files match the md5 in NCBI's archived `md5checksums.txt`.
- **Indexes.** The published runs used indexes whose sha256 is in `environment/index_SHA256SUMS`. They
  were built on 2026-12-07 with a fastCDS binary of an intermediate development tree (`8ddd6537`). A
  clean Release build of trees `25e86f96` and `622fa849`, with the same compiler (g++ 9.4.0) on the same
  machine, rebuilt both indexes byte for byte. This is not a universal guarantee: another compiler, version or set of
  flags may write an index with a different sha256. `s2_build_index.sh` therefore reports a different
  sha256 without failing, and the check that matters is `s7_compare.sh` on the results.
- **Truth.** When it was first built, the truth builder (`lib/build_truth_tiles.py`) reproduced the
  original 10/10 truth byte for byte, as a control.

## Notes and limitations

- **Validate tables in the results.** The published `results/` were produced by those commands. Their raw
  fastCDS outputs were not kept, apart from the placements tables.
- **Edited files.** `results/tiles/summary.json` records the batch directory. In the published copy, its
  local path was replaced by `$WORK_DIR`; `s7_compare.sh` ignores that entry. Local paths in
  `validate_logs/` and `environment/machine.txt` were replaced in the same way.
- **BAM modes.** `bam` and `bamplacements` use the same NCBI alignment as the truth, so their 100 % reflects
  projection fidelity rather than independent accuracy. `map` and `internal` do not read the BAM.
