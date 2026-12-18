#!/bin/bash
#SBATCH --job-name=spd_lap_val
#SBATCH --partition=cpushort
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=work/logs/laptop_val_scaling.%j.log

set -euo pipefail
ROOT="${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"

python "$ROOT/scripts/05b_run_fastcds_validate_scaling.py" \
    --profile laptop_16g --threads 4 --sizes 100 1000 10000 100000 \
    --out "$ROOT/results/laptop_fastcds_validate.tsv"
