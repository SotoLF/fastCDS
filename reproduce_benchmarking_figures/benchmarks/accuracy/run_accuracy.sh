#!/usr/bin/env bash
# Table S1 accuracy benchmark, end to end, after setup.sh.
# Each tool is compared with fastCDS indexed on the tool's own Ensembl release:
#   ensembldb, GenomicFeatures -> Ensembl 86 | TransVar -> 95 | REST, UniProt -> 116
#
# Usage: bash run_accuracy.sh <data_dir> [own_queries_dir]
#   own_queries_dir (optional) holds strat_v86.bed/.._meta.tsv, strat_v95.*,
#   strat_v116.* to use instead of the 5,000 sampled queries (same columns as
#   sample_validation_queries.py writes: BED = protein_id aa_start aa_end
#   query_id; meta = query_id category protein_id transcript_id strand
#   n_cds_exons gene_name aa_start aa_end).
set -euo pipefail
D=${1:?usage: run_accuracy.sh <data_dir> [own_queries_dir]}
Q=${2:-}
REPO=$(cd "$(dirname "$0")/../../.." && pwd)
S=$REPO/reproduce_benchmarking_figures/benchmarks
FC=$REPO/build/fastCDS
source "$(conda info --base)/etc/profile.d/conda.sh"
R() { conda run -n fcds_r Rscript "$@"; }
cd "$D"

# 1) fastCDS indexes, queries, mappings
for v in 86 95 116; do
  gtf=Homo_sapiens.GRCh38.$v.gtf; [ $v = 86 ] && gtf=Homo_sapiens.GRCh38.86.chr.gtf
  [ -s human_v$v.idx ] || $FC index --gtf $gtf --out human_v$v.idx
  if [ -n "$Q" ]; then cp "$Q"/strat_v$v.bed "$Q"/strat_v${v}_meta.tsv .
  elif [ ! -s strat_v$v.bed ]; then
    python3 $S/sample_validation_queries.py --gtf $gtf --out-bed strat_v$v.bed --out-meta strat_v${v}_meta.tsv
  fi
  rm -rf fc_v$v
  $FC map --index human_v$v.idx --bed strat_v$v.bed --out-dir fc_v$v --output coding
done

# 2) ensembldb and GenomicFeatures (Ensembl 86)
ENSDB=$(R -e 'cat(system.file("extdata/EnsDb.Hsapiens.v86.sqlite", package="EnsDb.Hsapiens.v86"))' | tail -1)
cut -f1-4 strat_v86.bed > q_v86_ensp.tsv
awk -F'\t' 'NR>1{print $4"\t"$8"\t"$9"\t"$1}' strat_v86_meta.tsv > q_v86_enst.tsv
[ -s cds_by_tx_v86.rds ] || R -e 'suppressPackageStartupMessages(library(EnsDb.Hsapiens.v86));
  saveRDS(cdsBy(EnsDb.Hsapiens.v86, by="tx"), "cds_by_tx_v86.rds")'
R $S/ensembldb_query.R "$ENSDB" q_v86_ensp.tsv ensembldb_v86_raw.tsv
R $S/genomicfeatures_query.R cds_by_tx_v86.rds q_v86_enst.tsv gf_v86_raw.tsv

# 3) TransVar (Ensembl 95). HGVS endpoints come from the Ensembl 95 peptides.
python3 - <<'PY'
import gzip, re, sqlite3
con = sqlite3.connect("ensdb_v95_protein.sqlite")
con.execute("drop table if exists protein")
con.execute("create table protein(tx_id text, protein_id text, protein_sequence text)")
rows, pid, tx, seq = [], None, None, []
for l in gzip.open("Homo_sapiens.GRCh38.95.pep.all.fa.gz", "rt"):
    if l[0] == ">":
        if pid: rows.append((tx, pid, "".join(seq)))
        pid = l[1:].split()[0].split(".")[0]
        tx = re.search(r"transcript:(\S+)", l).group(1).split(".")[0]; seq = []
    else: seq.append(l.strip())
rows.append((tx, pid, "".join(seq)))
con.executemany("insert into protein values(?,?,?)", rows); con.commit()
PY
TRANSVAR_DOWNLOAD_DIR=$D/tvdb conda run -n fcds_transvar python3 $S/run_transvar.py \
    strat_v95.bed tv_v95_raw.tsv --ensdb ensdb_v95_protein.sqlite --queries-meta strat_v95_meta.tsv

# 4) Ensembl REST and UniProt (release 116 / 2026_04), live
python3 $S/run_ensembl_rest.py strat_v116.bed rest_v116_raw.tsv --limit 100000 --workers 12
# ENSP -> chromosome, CDS span, first-exon phase, cds_start_NF (for UniProt)
awk -F'\t' '$3=="CDS"{ if (match($9,/protein_id "[^"]+"/)) { p=substr($9,RSTART+12,RLENGTH-13);
  sub(/\..*/,"",p); nf=($9 ~ /cds_start_NF/)?1:0;
  if(!(p in c)){c[p]=$1; s[p]=$7; lo[p]=$4; hi[p]=$5; ph[p]=$8; nfs[p]=nf}
  else { if($4<lo[p]) lo[p]=$4; if($5>hi[p]) hi[p]=$5;
         if($7=="+" && $4<=lo[p]) ph[p]=$8; if($7=="-" && $5>=hi[p]) ph[p]=$8 } } }
  END{for(p in c) print p"\t"c[p]"\t"s[p]"\t"lo[p]"\t"hi[p]"\t"ph[p]"\t"nfs[p]}' \
  Homo_sapiens.GRCh38.116.gtf > ensp_v116_cds.tsv
python3 $S/run_uniprot_api.py strat_v116.bed uniprot_api_v116_raw.tsv \
    --idmap HUMAN_9606_idmapping.dat.gz --ensp-cds ensp_v116_cds.tsv
python3 $S/run_uniprot_tracks.py strat_v116.bed uniprot_trk_v116_raw.tsv \
    --track UP000005640_9606_proteome.bed --idmap HUMAN_9606_idmapping.dat.gz \
    --ensp-cds ensp_v116_cds.tsv

# 5) Score at exon and span level, build Table S1
for spec in "ensembldb ensembldb_v86_raw.tsv v86" "genomicfeatures gf_v86_raw.tsv v86" \
            "transvar tv_v95_raw.tsv v95" "rest rest_v116_raw.tsv v116" \
            "uniprot uniprot_api_v116_raw.tsv v116" "uniprot_track uniprot_trk_v116_raw.tsv v116"; do
  set -- $spec
  for lvl in exon span; do
    extra=""; [ $lvl = span ] && extra=--envelope-only
    python3 $S/classify_external.py --external $2 --fastcds-cds fc_$3/domain_cds_segments.tsv \
        --queries-meta strat_$3_meta.tsv --tool-name $1 $extra --out agree_$1_$lvl.tsv >/dev/null
  done
done
python3 $S/make_table_s1.py \
  --tool ensembldb agree_ensembldb_exon.tsv agree_ensembldb_span.tsv \
  --tool GenomicFeatures agree_genomicfeatures_exon.tsv agree_genomicfeatures_span.tsv \
  --tool TransVar agree_transvar_exon.tsv agree_transvar_span.tsv --span-only TransVar \
  --tool "Ensembl REST" agree_rest_exon.tsv agree_rest_span.tsv \
  --tool "UniProt API" agree_uniprot_exon.tsv agree_uniprot_span.tsv \
  --out table_S1_agreement.tsv --out-detail table_S1_detail.tsv
