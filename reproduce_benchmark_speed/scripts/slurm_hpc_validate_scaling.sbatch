#!/bin/bash
#SBATCH --job-name=spd_hpc_val
#SBATCH --partition=cpushort
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=01:00:00
#SBATCH --output=/data1/peerd/sotougl/fastCDS/reproduce_benchmark_speed/work/logs/hpc_val_scaling.%j.log

set -euo pipefail
ROOT=/data1/peerd/sotougl/fastCDS/reproduce_benchmark_speed
export PATH="/usersoftware/peerd/sotougl/.conda/envs/samtools_env/bin:/usersoftware/peerd/sotougl/.conda/envs/fastcds_bench/bin:$PATH"

python "$ROOT/scripts/05b_run_fastcds_validate_scaling.py" \
    --profile hpc_normal --threads 16 --sizes 100 1000 10000 100000 \
    --out "$ROOT/results/hpc_fastcds_validate.tsv"
