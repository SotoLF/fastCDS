#!/bin/bash
#SBATCH --job-name=spd_hpc_fcds
#SBATCH --partition=cpushort
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=01:00:00
#SBATCH --output=/data1/peerd/sotougl/fastCDS/reproduce_benchmark_speed/work/logs/hpc_fastcds.%j.log

set -euo pipefail
ROOT=/data1/peerd/sotougl/fastCDS/reproduce_benchmark_speed
export PATH="/usersoftware/peerd/sotougl/.conda/envs/samtools_env/bin:/usersoftware/peerd/sotougl/.conda/envs/fastcds_bench/bin:$PATH"

echo "== HPC (16 CPUs, 64 GB RAM) fastCDS benchmark on $(hostname) $(date) =="
rm -f "$ROOT/results/hpc_fastcds.tsv" "$ROOT/results/hpc_fastcds_mt.tsv"

python "$ROOT/scripts/03_run_tool_timing.py" \
    --profile hpc_normal --tool fastCDS --sizes 100 1000 10000 100000 1000000 \
    --batch-size 50000 --out "$ROOT/results/hpc_fastcds.tsv"

python "$ROOT/scripts/03_run_tool_timing.py" \
    --profile hpc_normal --tool fastCDS_mt --threads 16 --sizes 100 1000 10000 100000 1000000 \
    --batch-size 50000 --out "$ROOT/results/hpc_fastcds_mt.tsv"

python "$ROOT/scripts/04_run_fastcds_grid.py" \
    --profile hpc_normal --threads 1 2 4 8 16 --batches 10000 50000 100000 0 \
    --n 1000000 --out "$ROOT/results/hpc_grid.tsv"

python "$ROOT/scripts/05_run_fastcds_modes_20k.py" \
    --profile hpc_normal --threads 16 --out "$ROOT/results/hpc_modes20k.tsv"
echo "== Done $(date) =="
