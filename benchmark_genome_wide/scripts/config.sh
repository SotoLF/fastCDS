# Shared settings of the benchmark scripts (sourced by s1-s7; nothing to run).
# Every path can be overridden with an environment variable of the same name.

ROOT=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)    # this repository
DATA_DIR=${DATA_DIR:-$ROOT/data}       # NCBI files, prepared as in README: $DATA_DIR/<assembly>/<file>
WORK_DIR=${WORK_DIR:-$ROOT/work}       # raw fastCDS outputs (tens of GB for GRCh37; removed after evaluation unless KEEP=1)
OUT_DIR=${OUT_DIR:-$ROOT/rerun}        # everything the scripts regenerate (never the published files)
INDEX_DIR=${INDEX_DIR:-$OUT_DIR/indexes}
FASTCDS_SRC=${FASTCDS_SRC:-}           # fastCDS 2.5.0 checkout, built (build/fastCDS); needed by s2, s3, s5
PYTHON=${PYTHON:-python3}              # truth, evaluation and tables: Python >= 3.8, standard library only
VALIDATE_PYTHON=${VALIDATE_PYTHON:-$PYTHON}   # runs fastCDS validate (python/fastCDS/validate.py)
SAMTOOLS=${SAMTOOLS:-samtools}         # s1 only (samtools view of NCBI's BAM)
KEEP=${KEEP:-0}

# Parameters of the published runs
EXPECTED_TREE=622fa849ce28bd1796885d079ad1e29d8194ce25   # git tree of fastCDS 2.5.0 (commit 426694e on main)
WINDOW=20; STEP=10; TILING=w${WINDOW}_s${STEP}          # tiles of 20 aa every 10 aa
TILE_TX_PER_BATCH=100        # discordant transcripts per batch (all tiles of a transcript in one batch)
CONC_TX_PER_BATCH=10000      # concordant proteins per batch
THREADS=8                    # fastCDS map --threads
MAP_BATCH_SIZE=5000          # fastCDS map --batch-size
MEM_LIMIT_GB=8               # ulimit -v of every fastCDS step
ASSEMBLIES="grch38 grch37"

die() { echo "error: $*" >&2; exit 1; }

# set_assembly grch38|grch37: NCBI accession and input files of one assembly
set_assembly() {
  ASM=$1
  case $ASM in
    grch38) ACC=GCF_000001405.40_GRCh38.p14 ;;
    grch37) ACC=GCF_000001405.25_GRCh37.p13 ;;
    *) die "unknown assembly '$ASM' (grch38 or grch37)" ;;
  esac
  D=$DATA_DIR/$ASM
  GTF=$D/${ACC}_genomic.gtf
  GENOME=$D/${ACC}_genomic.fna            # with GENOME.fai
  RNA=$D/${ACC}_rna.fna.gz
  PROT=$D/${ACC}_protein.faa.gz
  BAM=$D/${ACC}_knownrefseq_alns.bam
  INDEX=$INDEX_DIR/${ASM}_v5.idx
}

need() { for f in "$@"; do [ -s "$f" ] || die "missing $f (see README, Input data)"; done; }

# check_fastcds: FASTCDS_SRC is fastCDS 2.5.0 at tree EXPECTED_TREE, clean, built
check_fastcds() {
  [ -n "$FASTCDS_SRC" ] || die "set FASTCDS_SRC to a fastCDS 2.5.0 checkout (see README)"
  BIN=$FASTCDS_SRC/build/fastCDS
  VALIDATE=$FASTCDS_SRC/python/fastCDS/validate.py
  [ -x "$BIN" ] && [ -s "$VALIDATE" ] || die "no $BIN or $VALIDATE (build fastCDS first)"
  "$BIN" --version | grep -q '^fastCDS 2\.5\.0 ' || die "$BIN is not fastCDS 2.5.0"
  if git -C "$FASTCDS_SRC" rev-parse --git-dir > /dev/null 2>&1; then
    [ "$(git -C "$FASTCDS_SRC" rev-parse 'HEAD^{tree}')" = "$EXPECTED_TREE" ] || die "$FASTCDS_SRC is not at tree $EXPECTED_TREE"
    [ -z "$(git -C "$FASTCDS_SRC" status --porcelain --untracked-files=no)" ] || die "$FASTCDS_SRC has local changes"
  fi
  export FASTCDS_BIN=$BIN
}

# timed LOG CMD...: run CMD under /usr/bin/time -v and the memory cap; output in LOG
timed() {
  local log=$1; shift
  ( ulimit -v $(( MEM_LIMIT_GB * 1024 * 1024 )); exec /usr/bin/time -v "$@" ) > "$log" 2>&1
}

# step_time LOG: "elapsed_s<TAB>max_rss_mb" from a /usr/bin/time -v log
step_time() {
  local el rss
  el=$(grep 'Elapsed' "$1" | awk '{print $NF}' | LC_ALL=C awk -F: '{ if (NF==3) print $1*3600+$2*60+$3; else print $1*60+$2 }')
  rss=$(grep 'Maximum resident' "$1" | awk '{print int($NF/1024)}')
  printf "%s\t%s" "$el" "$rss"
}

# split_batches PER DIR < QUERIES: one file per PER consecutive proteins (column 1), header kept
split_batches() {
  mkdir -p "$2"
  awk -v per="$1" -v dir="$2" '
    /^#/ {hdr=$0; next}
    $1 != last {n++; last=$1; k=int((n-1)/per)}
    {f=sprintf("%s/b%04d.tsv", dir, k); if (!(f in seen)) {print hdr > f; seen[f]=1}; print >> f}'
}
