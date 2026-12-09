#!/usr/bin/env bash
# Step 5: concordant transcripts, one whole-protein query each: fastCDS map and
# validate (internal, bam, bamplacements), then scored against the concordant_whole rows
# of the truth (exact / seq_equivalent / alt_placement / wrong / missing).
# Single batch by default (set CONC_TX_PER_BATCH>0 to split); same options as step 3.
#
#   scripts/s5_run_concordant.sh grch38|grch37
# Queries: <asm>/inputs/queries_concordant.tsv.gz; truth: <asm>/truth (TRUTH_DIR=...).
# Writes OUT_DIR/<asm>/results/concordant/; raw outputs in WORK_DIR/conc_<asm>
# (removed unless KEEP=1).
set -euo pipefail
source "$(dirname -- "$0")/config.sh"
set_assembly "${1:?usage: s5_run_concordant.sh grch38|grch37}"
check_fastcds
need "$GENOME" "$GENOME.fai" "$BAM" "$RNA" "$PROT" "$INDEX"
QUERIES=${QUERIES:-$ROOT/$ASM/inputs/queries_concordant.tsv.gz}
TRUTH_DIR=${TRUTH_DIR:-$ROOT/$ASM/truth}
W=$WORK_DIR/conc_$ASM; R=$OUT_DIR/$ASM/results/concordant
[ -e "$W" ] && die "$W exists (remove it to run again)"
mkdir -p "$W" "$R/placements_tables" "$R/validate_logs"
gzip -dc "$QUERIES" | split_batches "$CONC_TX_PER_BATCH" "$W"
TIMES=$R/step_times.tsv
printf "asm\tbatch\tstep\tqueries\telapsed_s\tmax_rss_mb\trc\n" > "$TIMES"
for Q in "$W"/b*.tsv; do
  K=$(basename "$Q" .tsv); NQ=$(grep -vc '^#' "$Q"); M=$W/${K}_map
  rc=0; timed "$M.log" "$BIN" map --index "$INDEX" --bed "$Q" --out-dir "$M" --output coding \
      --threads "$THREADS" --batch-size "$MAP_BATCH_SIZE" || rc=$?
  printf "%s\t%s\tmap\t%s\t%s\t%s\n" "$ASM" "$K" "$NQ" "$(step_time "$M.log")" "$rc" >> "$TIMES"
  for mode in internal bam bamplacements; do
    case $mode in internal) extra=(--no-placements) ;; bam) extra=(--alignments "$BAM" --no-placements) ;; bamplacements) extra=(--alignments "$BAM") ;; esac
    V=$W/${K}_$mode
    rc=0; timed "$V.log" "$VALIDATE_PYTHON" "$VALIDATE" --results "$M" --genome "$GENOME" --transcripts "$RNA" \
        --proteins "$PROT" --index "$INDEX" --out-dir "$V" "${extra[@]}" || rc=$?
    printf "%s\t%s\t%s\t%s\t%s\t%s\n" "$ASM" "$K" "$mode" "$NQ" "$(step_time "$V.log")" "$rc" >> "$TIMES"
    [ $mode = bamplacements ] && [ -s "$V/validation_summary_placements.tsv" ] && \
      gzip -c "$V/validation_summary_placements.tsv" > "$R/placements_tables/${K}_bamplacements.validation_summary_placements.tsv.gz"
    grep '^\[validate\]' "$V.log" > "$R/validate_logs/${K}_$mode.validate_log.txt" || true
  done
  echo "$ASM $K done"
done
awk -F'\t' 'NR > 1 && $7 != 0 {print "failed step:", $0; bad=1} END {exit bad}' "$TIMES" || die "some steps failed ($TIMES)"
gzip -dc "$TRUTH_DIR/expected_$TILING.tsv.gz" | awk -F'\t' 'NR == 1 || $8 == "concordant_whole"' > "$W/expected_concordant.tsv"
gzip -dc "$TRUTH_DIR/transcripts.tsv.gz" > "$W/transcripts.tsv"
runs() { ls -d "$W"/b*_"$1" | paste -sd, -; }
"$PYTHON" -I "$ROOT/scripts/lib/evaluate_concordant.py" --expected "$W/expected_concordant.tsv" --genome "$GENOME" \
    --out-dir "$W/evaluation" --transcripts "$W/transcripts.tsv" --rna "$RNA" \
    --run "internal=$(runs internal)" --run "bam=$(runs bam)" --run "bamplacements=$(runs bamplacements)" \
    > "$R/evaluation.log" 2>&1 || { tail -5 "$R/evaluation.log"; exit 1; }
cp "$W/evaluation/summary_by_category.tsv" "$R/"
gzip -9nc "$W/evaluation/transcript_results.tsv" > "$R/transcript_results.tsv.gz"
gzip -9nc "$W/evaluation/query_results.tsv" > "$R/query_results.tsv.gz"
[ "$KEEP" = 1 ] || rm -rf -- "${W:?}"
echo "$ASM concordant evaluated: $R"
