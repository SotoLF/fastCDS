#!/bin/bash
#SBATCH --job-name=spd_lap_edb
#SBATCH --partition=cpushort
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=01:30:00
#SBATCH --output=work/logs/laptop_ensembldb.%j.log

set -euo pipefail
ROOT="${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"

LOCAL_DB="/tmp/ensdb_v113_lap_${SLURM_JOB_ID}.sqlite"
trap 'rm -f "$LOCAL_DB"' EXIT
cp "${ENSDB_SQLITE:-$ROOT/../reproduce_benchmark_accuracy/data/ah_cache/b10ae5fc19f76_126071}" "$LOCAL_DB"

echo "== Laptop (4 CPUs, 16 GB RAM) ensembldb on $(hostname) $(date) =="
rm -f "$ROOT/results/laptop_ensembldb.tsv"
python "$ROOT/scripts/03_run_tool_timing.py" \
    --profile laptop_16g --tool ensembldb --sizes 100 1000 10000 \
    --ensdb-sqlite "$LOCAL_DB" --out "$ROOT/results/laptop_ensembldb.tsv"
echo "== Done $(date) =="
