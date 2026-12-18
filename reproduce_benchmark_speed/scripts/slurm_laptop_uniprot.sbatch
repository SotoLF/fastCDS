#!/bin/bash
#SBATCH --job-name=spd_lap_up
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=work/logs/laptop_uniprot.%j.log

set -euo pipefail
ROOT="${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"

rm -f "$ROOT/results/laptop_uniprot.tsv"
python "$ROOT/scripts/03_run_tool_timing.py" \
    --profile laptop_16g --tool uniprot --sizes 100 1000 \
    --out "$ROOT/results/laptop_uniprot.tsv"
