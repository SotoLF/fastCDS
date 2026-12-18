#!/bin/bash
#SBATCH --job-name=spd_lap_rest
#SBATCH --partition=cpushort
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=work/logs/laptop_rest.%j.log

set -euo pipefail
ROOT="${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"

rm -f "$ROOT/results/laptop_rest.tsv"
python "$ROOT/scripts/03_run_tool_timing.py" \
    --profile laptop_16g --tool rest --sizes 100 1000 \
    --out "$ROOT/results/laptop_rest.tsv"
