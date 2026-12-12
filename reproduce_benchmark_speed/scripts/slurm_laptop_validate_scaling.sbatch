#!/bin/bash
#SBATCH --job-name=spd_lap_val
#SBATCH --partition=cpushort
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=/data1/peerd/sotougl/fastCDS/reproduce_benchmark_speed/work/logs/laptop_val_scaling.%j.log

set -euo pipefail
ROOT=/data1/peerd/sotougl/fastCDS/reproduce_benchmark_speed
export PATH="/usersoftware/peerd/sotougl/.conda/envs/samtools_env/bin:/usersoftware/peerd/sotougl/.conda/envs/fastcds_bench/bin:$PATH"

python "$ROOT/scripts/05b_run_fastcds_validate_scaling.py" \
    --profile laptop_16g --threads 4 --sizes 100 1000 10000 100000 \
    --out "$ROOT/results/laptop_fastcds_validate.tsv"
