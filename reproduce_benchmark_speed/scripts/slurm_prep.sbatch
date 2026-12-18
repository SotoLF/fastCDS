#!/bin/bash
#SBATCH --job-name=fcds_sprep
#SBATCH --partition=cpushort
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=00:45:00
#SBATCH --output=work/logs/prep.%j.log

set -euo pipefail
ROOT="${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"

echo "== Prep start $(date) on $(hostname) =="
python "$ROOT/scripts/01_prepare_speed_inputs.py"

LOCAL_DB="/tmp/ensdb_v113_prep_${SLURM_JOB_ID}.sqlite"
trap 'rm -f "$LOCAL_DB"' EXIT
cp "${ENSDB_SQLITE:-$ROOT/../reproduce_benchmark_accuracy/data/ah_cache/b10ae5fc19f76_126071}" "$LOCAL_DB"
Rscript "$ROOT/scripts/02_build_gf_rds.R" "$LOCAL_DB" "$ROOT/work/cds_by_tx_v113.rds"
echo "== Prep done $(date) =="
