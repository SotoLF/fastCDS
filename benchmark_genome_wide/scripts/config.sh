# Shared settings of the benchmark scripts (sourced by s1-s7; nothing to run).
# Every path can be overridden with an environment variable of the same name.

ROOT=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)    # this repository
DATA_DIR=${DATA_DIR:-$ROOT/data}       # NCBI files, prepared as in README: $DATA_DIR/<assembly>/<file>
WORK_DIR=${WORK_DIR:-$ROOT/work}       # raw fastCDS outputs (tens of GB for GRCh37; removed after evaluation unless KEEP=1)
OUT_DIR=${OUT_DIR:-$ROOT/rerun}        # everything the scripts regenerate (never the published files)
INDEX_DIR=${INDEX_DIR:-$OUT_DIR/indexes}
# fastCDS checkout, built (build/fastCDS); needed by s2, s3, s5. Default: the
# fastCDS repository this benchmark is part of.
if [ -z "${FASTCDS_SRC:-}" ] && [ -s "$ROOT/../src/main.cpp" ] && [ -s "$ROOT/../python/fastCDS/validate.py" ]; then
  FASTCDS_SRC=$(cd -- "$ROOT/.." && pwd)
fi
FASTCDS_SRC=${FASTCDS_SRC:-}
PYTHON=${PYTHON:-python3}              # truth, evaluation and tables: Python >= 3.8, standard library only
VALIDATE_PYTHON=${VALIDATE_PYTHON:-$PYTHON}   # runs fastCDS validate (python/fastCDS/validate.py)
SAMTOOLS=${SAMTOOLS:-samtools}         # s1 only (samtools view of NCBI's BAM)
KEEP=${KEEP:-0}

# Parameters of the published runs
# The fastCDS code they ran (index format v6): git ids of what
# builds the binary and of validate. Only this code is compared, not the whole
# repository, so any later commit that leaves it unchanged (docs, this
# benchmark) runs the same fastCDS.
PUBLISHED_CODE="src:6a577021a69636528d9b7ed16580f2f60234da63
include:270830ee317ed15348817c3222c80a3aee44d25c
CMakeLists.txt:e914709fda0309e7c7f5ed089011c9463e0ec938
python/fastCDS/validate.py:a151e4bdda76a7c8abd8be2f5fea74a1908a3d9c"
WINDOW=20; STEP=10; TILING=w${WINDOW}_s${STEP}          # tiles of 20 aa every 10 aa
TILE_TX_PER_BATCH=${TILE_TX_PER_BATCH:-0}   # 0 = single batch (all discordant transcripts); >0 = transcripts per batch
CONC_TX_PER_BATCH=${CONC_TX_PER_BATCH:-0}   # 0 = single batch (all concordant proteins); >0 = proteins per batch
THREADS=${THREADS:-8}                       # fastCDS map --threads
MAP_BATCH_SIZE=${MAP_BATCH_SIZE:-5000}      # fastCDS map --batch-size
MEM_LIMIT_GB=${MEM_LIMIT_GB:-0}             # 0 = no ulimit -v; >0 = virtual memory cap in GB per step
ASSEMBLIES="grch38 grch37"

die() { echo "error: $*" >&2; exit 1; }
warn() { echo "warning: $*" >&2; }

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

# check_fastcds: FASTCDS_SRC is a built fastCDS checkout. Its code is compared
# with PUBLISHED_CODE (committed and local changes); when it differs the step
# still runs, with a warning: s7_compare.sh then says whether the results differ
# from the published ones.
check_fastcds() {
  [ -n "$FASTCDS_SRC" ] || die "set FASTCDS_SRC to a fastCDS checkout (see README)"
  BIN=$FASTCDS_SRC/build/fastCDS
  VALIDATE=$FASTCDS_SRC/python/fastCDS/validate.py
  [ -x "$BIN" ] && [ -s "$VALIDATE" ] || die "no $BIN or $VALIDATE (build fastCDS first)"
  echo "fastCDS: $("$BIN" --version) ($FASTCDS_SRC)" >&2
  if git -C "$FASTCDS_SRC" rev-parse --git-dir > /dev/null 2>&1; then
    local entry path paths="" differ=""
    for entry in $PUBLISHED_CODE; do
      path=${entry%%:*}
      paths="$paths $path"
      [ "$(git -C "$FASTCDS_SRC" rev-parse "HEAD:$path" 2> /dev/null)" = "${entry#*:}" ] \
        || differ="$differ $path"
    done
    # shellcheck disable=SC2086
    [ -z "$(git -C "$FASTCDS_SRC" status --porcelain --untracked-files=no -- $paths)" ] \
      || differ="$differ (local changes)"
    if [ -n "$differ" ]; then
      warn "fastCDS code differs from the published runs' (commit 426694e):$differ;" \
           "results may differ from the published ones (check with s7_compare.sh)"
    fi
  else
    warn "$FASTCDS_SRC is not a git checkout: its code is not compared with the published runs'"
  fi
  export FASTCDS_BIN=$BIN
}

# timed LOG CMD...: run CMD under /usr/bin/time -v (when available) and the memory cap; output in LOG
timed() {
  local log=$1; shift
  if [ -x /usr/bin/time ]; then
    ( [ "$MEM_LIMIT_GB" -gt 0 ] && ulimit -v $(( MEM_LIMIT_GB * 1024 * 1024 )); exec /usr/bin/time -v "$@" ) > "$log" 2>&1
  else
    ( [ "$MEM_LIMIT_GB" -gt 0 ] && ulimit -v $(( MEM_LIMIT_GB * 1024 * 1024 )); exec "$@" ) > "$log" 2>&1
  fi
}

# step_time LOG: "elapsed_s<TAB>max_rss_mb" from a /usr/bin/time -v log (or 0\t0 if absent)
step_time() {
  local el rss
  el=$(grep 'Elapsed' "$1" 2>/dev/null | awk '{print $NF}' | LC_ALL=C awk -F: '{ if (NF==3) print $1*3600+$2*60+$3; else print $1*60+$2 }')
  rss=$(grep 'Maximum resident' "$1" 2>/dev/null | awk '{print int($NF/1024)}')
  printf "%s\t%s" "${el:-0}" "${rss:-0}"
}

# split_batches PER DIR < QUERIES: one file per PER consecutive proteins (column 1),
# header kept; PER=0 puts all queries in a single batch (b0000.tsv).
split_batches() {
  mkdir -p "$2"
  if [ "$1" -le 0 ] 2>/dev/null; then
    cat > "$2/b0000.tsv"
    return
  fi
  awk -v per="$1" -v dir="$2" '
    /^#/ {hdr=$0; next}
    $1 != last {n++; last=$1; k=int((n-1)/per)}
    {f=sprintf("%s/b%04d.tsv", dir, k); if (!(f in seen)) {print hdr > f; seen[f]=1}; print >> f}'
}
