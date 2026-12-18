# fastCDS

fastCDS maps protein-domain amino-acid coordinates onto their genomic CDS, UTR, and intron structure using any GENCODE, Ensembl, or NCBI RefSeq annotation (GTF or GFF3, plain or `.gz`).

Given a `protein_id` or `transcript_id` (optionally with an amino-acid range), fastCDS answers two questions:

1. **Mapping** — which exact genomic bases code this domain?
2. **Structure** — how are the 5' UTR, CDS, introns, and 3' UTR laid out, and where does the domain sit?

## Workflow

Get an index (`index` or `fetch`), run `map`, then visualize with `plot` or check and correct coordinates with `validate`.

```mermaid
flowchart TB
    subgraph S1["1. Get an index (pick one)"]
        direction LR
        GTF["GTF / GFF3 file"] --> INDEX(["fastCDS index"])
        ZEN["Zenodo"] --> FETCH(["fastCDS fetch"])
    end

    INDEX -. "build once" .-> IDX["human.idx"]
    FETCH -. "or download" .-> IDX

    BED["Queries<br/>(id + aa range)"] --> MAP(["fastCDS map"])
    IDX --> MAP

    MAP --> TSV["isoform_structure.tsv"]
    MAP --> BEDS["BED tracks"]
    MAP --> TAB["TSV tables"]

    TSV --> PLOT(["fastCDS plot"])
    PLOT --> FIG["Static and interactive figures<br/>(PDF / PNG / SVG / HTML)"]
    BEDS --> IGV["Genome browsers<br/>(IGV / UCSC)"]
    TAB --> AN["Downstream analysis<br/>(pandas / R)"]

    subgraph S2["Optional: check and fix coordinates"]
        direction TB
        SEQ["Genome + protein / mRNA<br/>(and optional BAM)"] --> VAL(["fastCDS validate"])
        VAL --> CHK["Checked and corrected<br/>TSV + BED"]
    end

    MAP -. "results/" .-> VAL

    classDef cmd fill:#2f6db0,color:#ffffff,stroke:#1c4a7d,stroke-width:1px;
    classDef file fill:#eef2ff,color:#111111,stroke:#9aa7d0,stroke-width:1px;
    class INDEX,FETCH,MAP,PLOT,VAL cmd;
    class GTF,ZEN,IDX,BED,TSV,BEDS,TAB,FIG,IGV,AN,SEQ,CHK file;
    style S1 fill:none,stroke:#cbd5e1,stroke-dasharray:4 4,color:#475569;
    style S2 fill:none,stroke:#cbd5e1,stroke-dasharray:4 4,color:#475569;
```

## Commands

| Command | What it does | Guide |
|---|---|---|
| `fastCDS fetch` | Download a pre-built index from Zenodo | [Building an index](Index) |
| `fastCDS index` | Build a binary index from a local GTF or GFF3 | [Building an index](Index) |
| `fastCDS map` | Map protein/domain queries to genomic coordinates | [Mapping](Mapping) |
| `fastCDS validate` | Check and correct mapped coordinates using genome, protein, or mRNA sequences | [Validating coordinates](Validate) |
| `fastCDS plot` | Draw static (PDF/PNG/SVG) or interactive (HTML) transcript figures | [Plotting](Plotting) |

## Quickstart

```bash
# 1. Get an index (pick one)
fastCDS fetch hsapiens_grch38_gencode49 --out human.idx   # download pre-built (`fastCDS fetch list`)
fastCDS index --gtf annotation.gtf.gz --out human.idx     # or build from any GTF/GFF3

# 2. Map queries
fastCDS map --index human.idx --bed queries.bed --out-dir results --threads 8

# 3. Plot a query
fastCDS plot --isoform results/isoform_structure.tsv --input-id TP53_DBD --out tp53.pdf
fastCDS plot --isoform results/isoform_structure.tsv --input-id TP53_DBD --out tp53.html

# 4. Optional: check and correct coordinates against sequences
fastCDS validate --results results/ --genome GRCh38.fa --proteins protein.faa.gz --transcripts rna.fna.gz
```

The same run in Python:

```python
import fastCDS as fc

idx = fc.fetch_index("hsapiens_grch38_gencode49")
mapper = fc.Mapper(index=idx, threads=8)
result = mapper.map_batch([
    {"protein_id": "ENSP00000269305", "aa_start": 102, "aa_end": 292, "domain_id": "TP53_DBD"},
])
result.summary          # pandas DataFrame, one row per query
fc.plot(result, input_id="TP53_DBD", out="tp53.pdf")
```

## Where to start

1. Install fastCDS: [Installation](Installation).
2. Follow the sidebar in order (steps 2 to 5), or run the copy-paste example in [Tutorials and notebooks](Tutorials-and-Notebooks).
