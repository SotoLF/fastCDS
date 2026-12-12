#!/bin/bash
#SBATCH --job-name=spd_hpc_rest
#SBATCH --partition=cpushort
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=01:00:00
#SBATCH --output=/data1/peerd/sotougl/fastCDS/reproduce_benchmark_speed/work/logs/hpc_rest.%j.log

set -euo pipefail
ROOT=/data1/peerd/sotougl/fastCDS/reproduce_benchmark_speed
export PATH="/usersoftware/peerd/sotougl/.conda/envs/fastcds_bench/bin:$PATH"

rm -f "$ROOT/results/hpc_rest.tsv"
python "$ROOT/scripts/03_run_tool_timing.py" \
    --profile hpc_normal --tool rest --sizes 100 1000 \
    --out "$ROOT/results/hpc_rest.tsv"
