#!/bin/bash
#SBATCH --job-name=spd_hpc_loc
#SBATCH --partition=cpushort
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=01:30:00
#SBATCH --output=work/logs/hpc_local.%j.log

set -euo pipefail
ROOT="${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"

echo "== HPC (16 CPUs, 64 GB RAM) local tools on $(hostname) $(date) =="
rm -f "$ROOT/results/hpc_local_tools.tsv"

python "$ROOT/scripts/03_run_tool_timing.py" \
    --profile hpc_normal --tool genomicfeatures --sizes 100 1000 10000 \
    --out "$ROOT/results/hpc_local_tools.tsv"

python "$ROOT/scripts/03_run_tool_timing.py" \
    --profile hpc_normal --tool geneplot --sizes 100 1000 \
    --out "$ROOT/results/hpc_local_tools.tsv"

python "$ROOT/scripts/03_run_tool_timing.py" \
    --profile hpc_normal --tool transvar --sizes 100 1000 \
    --out "$ROOT/results/hpc_local_tools.tsv"
echo "== Done $(date) =="
