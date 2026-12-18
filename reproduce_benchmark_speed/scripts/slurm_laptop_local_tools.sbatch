#!/bin/bash
#SBATCH --job-name=spd_lap_loc
#SBATCH --partition=cpushort
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=01:30:00
#SBATCH --output=work/logs/laptop_local.%j.log

set -euo pipefail
ROOT="${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"

echo "== Laptop (4 CPUs, 16 GB RAM) local tools on $(hostname) $(date) =="
rm -f "$ROOT/results/laptop_local_tools.tsv"

python "$ROOT/scripts/03_run_tool_timing.py" \
    --profile laptop_16g --tool genomicfeatures --sizes 100 1000 10000 \
    --out "$ROOT/results/laptop_local_tools.tsv"

python "$ROOT/scripts/03_run_tool_timing.py" \
    --profile laptop_16g --tool geneplot --sizes 100 1000 10000 \
    --out "$ROOT/results/laptop_local_tools.tsv"

python "$ROOT/scripts/03_run_tool_timing.py" \
    --profile laptop_16g --tool transvar --sizes 100 1000 10000 \
    --out "$ROOT/results/laptop_local_tools.tsv"
echo "== Done $(date) =="
