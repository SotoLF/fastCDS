#!/bin/bash
#SBATCH --job-name=spd_lap_fcds
#SBATCH --partition=cpushort
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=work/logs/laptop_fastcds.%j.log

set -euo pipefail
ROOT="${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"

echo "== Laptop (4 CPUs, 16 GB RAM) fastCDS benchmark on $(hostname) $(date) =="
rm -f "$ROOT/results/laptop_fastcds.tsv" "$ROOT/results/laptop_fastcds_mt.tsv"

python "$ROOT/scripts/03_run_tool_timing.py" \
    --profile laptop_16g --tool fastCDS --sizes 100 1000 10000 100000 1000000 \
    --batch-size 50000 --out "$ROOT/results/laptop_fastcds.tsv"

python "$ROOT/scripts/03_run_tool_timing.py" \
    --profile laptop_16g --tool fastCDS_mt --threads 4 --sizes 100 1000 10000 100000 1000000 \
    --batch-size 50000 --out "$ROOT/results/laptop_fastcds_mt.tsv"

python "$ROOT/scripts/04_run_fastcds_grid.py" \
    --profile laptop_16g --threads 1 2 4 --batches 10000 50000 100000 0 \
    --n 1000000 --out "$ROOT/results/laptop_grid.tsv"

python "$ROOT/scripts/05_run_fastcds_modes_20k.py" \
    --profile laptop_16g --threads 4 --out "$ROOT/results/laptop_modes20k.tsv"
echo "== Done $(date) =="
