#!/bin/bash
#SBATCH --job-name=spd_hpc_up
#SBATCH --partition=cpushort
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=01:00:00
#SBATCH --output=work/logs/hpc_uniprot.%j.log

set -euo pipefail
ROOT="${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"

rm -f "$ROOT/results/hpc_uniprot.tsv"
python "$ROOT/scripts/03_run_tool_timing.py" \
    --profile hpc_normal --tool uniprot --sizes 100 1000 \
    --out "$ROOT/results/hpc_uniprot.tsv"
