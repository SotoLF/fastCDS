#!/bin/bash
#SBATCH --job-name=spd_hpc_val
#SBATCH --partition=cpushort
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=01:00:00
#SBATCH --output=work/logs/hpc_val_scaling.%j.log

set -euo pipefail
ROOT="${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"

python "$ROOT/scripts/05b_run_fastcds_validate_scaling.py" \
    --profile hpc_normal --threads 16 --sizes 100 1000 10000 100000 \
    --out "$ROOT/results/hpc_fastcds_validate.tsv"
