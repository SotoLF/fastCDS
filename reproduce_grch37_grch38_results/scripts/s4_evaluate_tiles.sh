#!/usr/bin/env bash
# Step 4: score the tiles of step 3 against the truth of step 1 (no fastCDS code):
# tile classes (not_evaluable / no_result / incorrect / partial / correct), residues,
# transcripts, discordance type (A, B, C, D, E), alternative placements, overlaps.
#
#   scripts/s4_evaluate_tiles.sh grch38|grch37
# Truth: <asm>/truth (TRUTH_DIR=... for the one of s1); runs: WORK_DIR/tiles_<asm>.
# Writes OUT_DIR/<asm>/results/tiles/; removes WORK_DIR/tiles_<asm> unless KEEP=1.
set -euo pipefail
source "$(dirname -- "$0")/config.sh"
set_assembly "${1:?usage: s4_evaluate_tiles.sh grch38|grch37}"
need "$GENOME" "$GENOME.fai"
TRUTH_DIR=${TRUTH_DIR:-$ROOT/$ASM/truth}
W=$WORK_DIR/tiles_$ASM; R=$OUT_DIR/$ASM/results/tiles; X=$WORK_DIR/truth_eval_$ASM
ls -d "$W"/b*_map > /dev/null 2>&1 || die "no runs in $W (run s3 first)"
# the evaluator reads the truth in the layout written by lib/build_truth_tiles.py
rm -rf -- "$X"; mkdir -p "$X/$TILING" "$R/placements_tables"
for f in transcripts events; do gzip -dc "$TRUTH_DIR/$f.tsv.gz" > "$X/$f.tsv"; done
cp "$TRUTH_DIR/residues.tsv.gz" "$TRUTH_DIR/placement_residues.tsv.gz" "$X/"
gzip -dc "$TRUTH_DIR/expected_$TILING.tsv.gz" > "$X/$TILING/expected.tsv"
"$PYTHON" -I "$ROOT/scripts/lib/evaluate_tiles.py" --truth "$X" --tiling "$TILING" --batches "$W" \
    --genome "$GENOME" --out-dir "$R" > "$R/evaluation.log" 2>&1 || { tail -5 "$R/evaluation.log"; exit 1; }
# the evaluator writes residue_results.tsv.gz itself; compress what is still plain text
# (the definitive run_benchmark_250.sh did the same, ignoring the missing file)
for f in tile_results.tsv residue_results.tsv; do [ -e "$R/$f" ] && gzip -f "$R/$f"; done
gzip -9nf "$R/transcript_results.tsv"
for d in "$W"/b*_bamplacements; do
  [ -s "$d/validation_summary_placements.tsv" ] && gzip -c "$d/validation_summary_placements.tsv" \
    > "$R/placements_tables/$(basename "$d").validation_summary_placements.tsv.gz"
done
grep -l Traceback "$W"/*.log > "$R/step_errors.txt" 2>/dev/null || true
rm -rf -- "${X:?}"
[ -s "$R/step_errors.txt" ] && die "validate errors, see $R/step_errors.txt"
[ "$KEEP" = 1 ] || rm -rf -- "${W:?}"
echo "$ASM tiles evaluated: $R"
