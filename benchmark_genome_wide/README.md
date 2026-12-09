# fastCDS genome-wide accuracy benchmark (GRCh38 and GRCh37)

Accuracy benchmark of [fastCDS](https://github.com/SotoLF/fastCDS) across all human RefSeq coding transcripts on **GRCh38** and **GRCh37** (zero transcripts excluded). fastCDS coordinates are compared against a ground truth built directly from NCBI's official transcript-to-genome alignments (`knownrefseq_alns.bam`), using no fastCDS code.

Four modes are compared:
- **Map**: maps directly from the gene annotation file (GTF).
- **Internal**: checks and corrects coordinates using fastCDS's built-in alignment against the transcript sequence (no BAM file, main chromosome only).
- **BAM (no placements)**: uses NCBI's alignment on the main chromosome only (no patches or alternate regions).
- **BAM + placements**: uses NCBI's alignment on the main chromosome and also checks genome patches and alternate regions when part of a transcript is missing from the main chromosome.

## Results

### How the test set is built

Not every protein segment exists in the genome assembly. When a transcript has extra bases that are missing from both the main chromosome and every genome patch, even NCBI cannot place those bases anywhere in the assembly. Those unresolvable tiles are excluded before scoring so accuracy is measured only on tiles that actually exist in the genome.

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

### Accuracy by category and mode

Transcripts with differences are grouped into five exclusive categories:
- **A1**: single-letter differences only (substitutions).
- **A2**: extra bases in the genome (absent from the transcript).
- **B**: extra bases in the transcript (absent from the main chromosome).
- **C**: coding sequence starts outside the main chromosome.
- **D**: special translation rules (11 transcripts: programmed frameshifts in OAZ1–3 and PEG10, plus stop-codon readthrough in VEGFA).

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

- **Why each mode improves:** `Internal` fixes nearly all mismatches and deletions without a BAM file. `BAM (no placements)` resolves every tile on the main chromosome, while `BAM + placements` also resolves tiles that exist only on genome patches (categories B and C).
- **BAM modes note:** Both BAM modes read the same NCBI alignment used for the reference truth, so their scores measure projection fidelity rather than independent alignment accuracy. `Map` and `Internal` do not use the BAM.
- **Matching transcripts:** Every mode gets **69,456 / 69,457 (99.999%)** exact on GRCh38 and **64,907 / 64,908 (99.998%)** exact on GRCh37. The single exception in both assemblies is `NM_001424184.1`, whose stop codon is completed by a poly-A tail.

Full tables are in [`tables/TABLES.md`](tables/TABLES.md) (including [`tables/t15e_resolvable_by_mode.tsv`](tables/t15e_resolvable_by_mode.tsv)).

## Repository layout

- `grch38/`, `grch37/`: query inputs, ground truth, and evaluated results per assembly.
- `tables/`: all summary tables (`T1`–`T16`) and `TABLES.md`.
- `scripts/`: end-to-end scripts (`s1`–`s7`) and Python helpers (`scripts/lib/`, standard library only).
- `MANIFEST.tsv`: archived NCBI URLs, releases, sizes, and checksums for all 10 input files.

## Quick reproduction (tables only)

Rebuilds all tables from the published results in under a minute (Python ≥ 3.8, standard library only):

```bash
scripts/s6_tables.sh          # writes rerun/tables
scripts/s7_compare.sh         # checks every table matches published files
```

## Full reproduction (from NCBI files)

Requires a built `fastCDS` binary (`cmake -S . -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build -j8`), Python ≥ 3.8, and `samtools`.

### 1. Download and verify NCBI files

```bash
for a in grch38 grch37; do
  case $a in grch38) R=GCF_000001405.40-RS_2025_08; P=GCF_000001405.40_GRCh38.p14 ;;
             grch37) R=GCF_000001405.25-RS_2024_09; P=GCF_000001405.25_GRCh37.p13 ;; esac
  U=https://ftp.ncbi.nlm.nih.gov/genomes/all/annotation_releases/9606/$R
  mkdir -p data/$a && cd data/$a
  for f in ${P}_genomic.fna.gz ${P}_genomic.gtf.gz ${P}_rna.fna.gz ${P}_protein.faa.gz; do wget -nv $U/$f; done
  wget -nv $U/RefSeq_transcripts_alignments/${P}_knownrefseq_alns.bam
  gunzip ${P}_genomic.fna.gz ${P}_genomic.gtf.gz
  samtools faidx ${P}_genomic.fna
  cd ../..
  (cd data/$a && sha256sum -c ../../$a/inputs/input_sha256.tsv)
done
```

### 2. Run the benchmark

By default each step runs in a single batch (`TILE_TX_PER_BATCH=0`, `CONC_TX_PER_BATCH=0`) and writes to `./rerun` without modifying published files. Override paths or batch sizes via environment variables in `scripts/config.sh` (`DATA_DIR`, `PYTHON`, `SAMTOOLS`, `THREADS`, `TILE_TX_PER_BATCH`, `CONC_TX_PER_BATCH`, `MEM_LIMIT_GB`).

```bash
for a in grch38 grch37; do
  scripts/s1_build_truth.sh $a
  scripts/s2_build_index.sh $a
  QUERIES=rerun/$a/inputs/queries_discordant_w20_s10.tsv.gz scripts/s3_run_tiles.sh $a
  TRUTH_DIR=rerun/$a/truth scripts/s4_evaluate_tiles.sh $a
  QUERIES=rerun/$a/inputs/queries_concordant.tsv.gz TRUTH_DIR=rerun/$a/truth scripts/s5_run_concordant.sh $a
done
scripts/s6_tables.sh rerun
scripts/s7_compare.sh
```
