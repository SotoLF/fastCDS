#!/bin/bash
#SBATCH --job-name=fcds_sprep
#SBATCH --partition=cpushort
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=00:45:00
#SBATCH --output=/data1/peerd/sotougl/fastCDS/reproduce_benchmark_speed/work/logs/prep.%j.log

set -euo pipefail
ROOT=/data1/peerd/sotougl/fastCDS/reproduce_benchmark_speed
export PATH="/usersoftware/peerd/sotougl/.conda/envs/samtools_env/bin:/usersoftware/peerd/sotougl/.conda/envs/fastcds_bench/bin:$PATH"

echo "== Prep start $(date) on $(hostname) =="
python "$ROOT/scripts/01_prepare_speed_inputs.py"

LOCAL_DB="/tmp/ensdb_v113_prep_${SLURM_JOB_ID}.sqlite"
trap 'rm -f "$LOCAL_DB"' EXIT
cp /data1/peerd/sotougl/fastCDS/reproduce_benchmark_accuracy/data/ah_cache/b10ae5fc19f76_126071 "$LOCAL_DB"
Rscript "$ROOT/scripts/02_build_gf_rds.R" "$LOCAL_DB" "$ROOT/work/cds_by_tx_v113.rds"
echo "== Prep done $(date) =="
