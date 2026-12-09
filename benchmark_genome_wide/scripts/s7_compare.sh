#!/usr/bin/env bash
# Step 7: compare everything regenerated in OUT_DIR with the published files of this
# repository (content of .gz files, i.e. decompressed). Timings and logs are not compared;
# summary.json is compared without its "batches" entry (a local path).
#
#   scripts/s7_compare.sh            -> one line per file: identical / DIFFERENT / missing
set -uo pipefail
source "$(dirname -- "$0")/config.sh"
[ -d "$OUT_DIR" ] || die "nothing regenerated in $OUT_DIR"
content() {
  case $1 in
    *.gz) gzip -dc "$1" ;;
    *summary.json) grep -v '"batches"' "$1" ;;
    *) cat "$1" ;;
  esac | md5sum | cut -d' ' -f1
}
n=0; bad=0
while IFS= read -r f; do
  rel=${f#"$OUT_DIR"/}
  case $rel in indexes/*|*.log|*step_times.tsv|*validate_logs/*|*step_errors.txt) continue ;; esac
  pub=$ROOT/$rel; n=$((n + 1))
  if [ ! -e "$pub" ]; then echo "missing in the repository  $rel"; bad=$((bad + 1))
  elif [ "$(content "$f")" = "$(content "$pub")" ]; then echo "identical  $rel"
  else echo "DIFFERENT  $rel"; bad=$((bad + 1)); fi
done < <(find "$OUT_DIR" -type f | sort)
echo "$n files compared, $bad differ or are missing"
[ $bad -eq 0 ]
