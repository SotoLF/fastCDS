#!/usr/bin/env bash
# Step 3: fastCDS 2.5.0 on the 20/10 tiles of the discordant transcripts, four modes:
#   map        fastCDS map --output coding
#   internal   validate, its own aligner, --no-placements
#   bam        validate --alignments NCBI BAM, --no-placements
#   bamplacements  validate --alignments NCBI BAM (alternative placements checked)
# validate gets --proteins and --alignments in bam / bamplacements, so it also recovers
# the tiles map refuses as domain_beyond_protein_length (fastCDS 2.5.0 behaviour).
# Single batch by default (set TILE_TX_PER_BATCH>0 to split); THREADS threads.
#
#   scripts/s3_run_tiles.sh grch38|grch37
# Queries: <asm>/inputs/queries_discordant_w20_s10.tsv.gz (QUERIES=... to use another file).
# Raw outputs: WORK_DIR/tiles_<asm>/b*_{map,internal,bam,bamplacements}; step times:
# OUT_DIR/<asm>/results/tiles/step_times.tsv.
set -euo pipefail
source "$(dirname -- "$0")/config.sh"
set_assembly "${1:?usage: s3_run_tiles.sh grch38|grch37}"
check_fastcds
need "$GENOME" "$GENOME.fai" "$BAM" "$RNA" "$PROT" "$INDEX"
QUERIES=${QUERIES:-$ROOT/$ASM/inputs/queries_discordant_$TILING.tsv.gz}
W=$WORK_DIR/tiles_$ASM; R=$OUT_DIR/$ASM/results/tiles
[ -e "$W" ] && die "$W exists (remove it to run again)"
mkdir -p "$W" "$R"
gzip -dc "$QUERIES" | split_batches "$TILE_TX_PER_BATCH" "$W"
TIMES=$R/step_times.tsv
printf "asm\ttiling\tversion\tbatch\tstep\tqueries\telapsed_s\tmax_rss_mb\trc\n" > "$TIMES"
for Q in "$W"/b*.tsv; do
  K=$(basename "$Q" .tsv); NQ=$(grep -vc '^#' "$Q"); M=$W/${K}_map
  rc=0; timed "$M.log" "$BIN" map --index "$INDEX" --bed "$Q" --out-dir "$M" --output coding \
      --threads "$THREADS" --batch-size "$MAP_BATCH_SIZE" || rc=$?
  printf "%s\t%s\tv250\t%s\tmap\t%s\t%s\t%s\n" "$ASM" "$TILING" "$K" "$NQ" "$(step_time "$M.log")" "$rc" >> "$TIMES"
  for mode in internal bam bamplacements; do
    case $mode in internal) extra=(--no-placements) ;; bam) extra=(--alignments "$BAM" --no-placements) ;; bamplacements) extra=(--alignments "$BAM") ;; esac
    V=$W/${K}_$mode
    rc=0; timed "$V.log" "$VALIDATE_PYTHON" "$VALIDATE" --results "$M" --genome "$GENOME" --transcripts "$RNA" \
        --proteins "$PROT" --index "$INDEX" --out-dir "$V" "${extra[@]}" || rc=$?
    printf "%s\t%s\tv250\t%s\t%s\t%s\t%s\t%s\n" "$ASM" "$TILING" "$K" "$mode" "$NQ" "$(step_time "$V.log")" "$rc" >> "$TIMES"
  done
  echo "$ASM $K done"
done
awk -F'\t' 'NR > 1 && $9 != 0 {print "failed step:", $0; bad=1} END {exit bad}' "$TIMES" || die "some steps failed ($TIMES)"
