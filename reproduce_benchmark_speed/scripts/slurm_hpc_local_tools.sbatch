#!/bin/bash
#SBATCH --job-name=spd_hpc_loc
#SBATCH --partition=cpushort
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=01:30:00
#SBATCH --output=/data1/peerd/sotougl/fastCDS/reproduce_benchmark_speed/work/logs/hpc_local.%j.log

set -euo pipefail
ROOT=/data1/peerd/sotougl/fastCDS/reproduce_benchmark_speed
export PATH="/usersoftware/peerd/sotougl/.conda/envs/samtools_env/bin:/usersoftware/peerd/sotougl/.conda/envs/fastcds_bench/bin:$PATH"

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
