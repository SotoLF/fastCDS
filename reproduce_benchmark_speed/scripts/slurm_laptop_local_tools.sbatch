#!/bin/bash
#SBATCH --job-name=spd_lap_loc
#SBATCH --partition=cpushort
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=01:30:00
#SBATCH --output=/data1/peerd/sotougl/fastCDS/reproduce_benchmark_speed/work/logs/laptop_local.%j.log

set -euo pipefail
ROOT=/data1/peerd/sotougl/fastCDS/reproduce_benchmark_speed
export PATH="/usersoftware/peerd/sotougl/.conda/envs/samtools_env/bin:/usersoftware/peerd/sotougl/.conda/envs/fastcds_bench/bin:$PATH"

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
