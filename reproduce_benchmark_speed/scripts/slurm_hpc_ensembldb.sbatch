#!/bin/bash
#SBATCH --job-name=spd_hpc_edb
#SBATCH --partition=cpushort
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=01:30:00
#SBATCH --output=work/logs/hpc_ensembldb.%j.log

set -euo pipefail
ROOT="${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"

LOCAL_DB="/tmp/ensdb_v113_hpc_${SLURM_JOB_ID}.sqlite"
trap 'rm -f "$LOCAL_DB"' EXIT
cp "${ENSDB_SQLITE:-$ROOT/../reproduce_benchmark_accuracy/data/ah_cache/b10ae5fc19f76_126071}" "$LOCAL_DB"

echo "== HPC (16 CPUs, 64 GB RAM) ensembldb on $(hostname) $(date) =="
rm -f "$ROOT/results/hpc_ensembldb.tsv"
python "$ROOT/scripts/03_run_tool_timing.py" \
    --profile hpc_normal --tool ensembldb --sizes 100 1000 10000 \
    --ensdb-sqlite "$LOCAL_DB" --out "$ROOT/results/hpc_ensembldb.tsv"
echo "== Done $(date) =="
