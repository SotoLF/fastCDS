#!/usr/bin/env bash
# Step 6: accuracy tables T1-T16 (TSV + TABLES.md) from the evaluated results.
# Needs only this repository and Python (no fastCDS, no NCBI files; ~1 min).
#
#   scripts/s6_tables.sh [DATA_ROOT] [OUT]
# DATA_ROOT: directory with <asm>/truth and <asm>/results [this repository, i.e. the
# published results; use OUT_DIR after a full rerun]. OUT [OUT_DIR/tables].
set -euo pipefail
source "$(dirname -- "$0")/config.sh"
DATA_ROOT=${1:-$ROOT}; OUT=${2:-$OUT_DIR/tables}
"$PYTHON" -I "$ROOT/scripts/lib/accuracy_tables.py" --data-root "$DATA_ROOT" --out-dir "$OUT" \
    --assemblies "$(echo $ASSEMBLIES | tr ' ' ,)"
