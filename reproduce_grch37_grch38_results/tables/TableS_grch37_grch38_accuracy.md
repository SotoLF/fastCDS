# Supplementary Table — Genome-wide RefSeq validation accuracy (GRCh38.p14 and GRCh37.p13)

Percentages are rounded half-up to 1 decimal place (`ROUND_HALF_UP`). Concordant queries show `100.0%*` because 1 transcript in each assembly (`NM_001424184.1`, whose stop codon is completed by a poly-A tail) is the sole exception (GRCh38: 69,456 / 69,457 = 99.999%; GRCh37: 64,907 / 64,908 = 99.998%).

## GRCh38.p14 (69,633 coding transcripts: 69,457 concordant, 176 discordant)

| Category | Resolvable (excluded) | Map | Internal | BAM (no patches) | BAM + patches |
|---|---:|---:|---:|---:|---:|
| Concordant (whole-protein) | 69,457 *(0)* | 69,456 (100.0%*) | 69,456 (100.0%*) | 69,456 (100.0%*) | 69,456 (100.0%*) |
| A (substitutions only) | 5,722 *(0)* | 5,722 (100.0%) | 5,722 (100.0%) | 5,722 (100.0%) | 5,722 (100.0%) |
| B (extra bases in genome) | 1,361 *(0)* | 1,228 (90.2%) | 1,361 (100.0%) | 1,361 (100.0%) | 1,361 (100.0%) |
| C (extra bases in transcript) | 13,033 *(83)* | 8,442 (64.8%) | 10,346 (79.4%) | 11,708 (89.8%) | 13,033 (100.0%) |
| D (CDS start outside chromosome) | 66 *(0)* | 0 (0.0%) | 0 (0.0%) | 57 (86.4%) | 66 (100.0%) |
| E (special translation rules) | 384 *(0)* | 384 (100.0%) | 384 (100.0%) | 384 (100.0%) | 384 (100.0%) |
| **All resolvable discordant tiles (A-E)** | **20,566** *(83)* | **15,776 (76.7%)** | **17,813 (86.6%)** | **19,232 (93.5%)** | **20,566 (100.0%)** |
| **Discordant transcripts (all resolvable tiles exact)** | **176** *(0)* | **113 (64.2%)** | **123 (69.9%)** | **124 (70.5%)** | **176 (100.0%)** |

## GRCh37.p13 (67,161 coding transcripts: 64,908 concordant, 2,253 discordant)

| Category | Resolvable (excluded) | Map | Internal | BAM (no patches) | BAM + patches |
|---|---:|---:|---:|---:|---:|
| Concordant (whole-protein) | 64,908 *(0)* | 64,907 (100.0%*) | 64,907 (100.0%*) | 64,907 (100.0%*) | 64,907 (100.0%*) |
| A (substitutions only) | 134,491 *(0)* | 134,491 (100.0%) | 134,491 (100.0%) | 134,491 (100.0%) | 134,491 (100.0%) |
| B (extra bases in genome) | 11,015 *(0)* | 9,971 (90.5%) | 11,004 (99.9%) | 11,015 (100.0%) | 11,015 (100.0%) |
| C (extra bases in transcript) | 37,672 *(2,583)* | 18,643 (49.5%) | 34,270 (91.0%) | 36,423 (96.7%) | 37,672 (100.0%) |
| D (CDS start outside chromosome) | 2,288 *(196)* | 0 (0.0%) | 0 (0.0%) | 1,763 (77.1%) | 2,288 (100.0%) |
| E (special translation rules) | 384 *(0)* | 384 (100.0%) | 384 (100.0%) | 384 (100.0%) | 384 (100.0%) |
| **All resolvable discordant tiles (A-E)** | **185,850** *(2,779)* | **163,489 (88.0%)** | **180,149 (96.9%)** | **184,076 (99.0%)** | **185,850 (100.0%)** |
| **Discordant transcripts (all resolvable tiles exact)** | **2,250** *(3)* | **1,815 (80.7%)** | **2,030 (90.2%)** | **2,111 (93.8%)** | **2,250 (100.0%)** |
