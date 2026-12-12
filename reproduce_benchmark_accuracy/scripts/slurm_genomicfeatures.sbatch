#!/bin/bash
#SBATCH --job-name=fcds_gf
#SBATCH --partition=cpushort
#SBATCH --cpus-per-task=16
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --output=/data1/peerd/sotougl/fastCDS/reproduce_benchmark_accuracy/work/logs/gf.%j.log

set -euo pipefail
ROOT=/data1/peerd/sotougl/fastCDS/reproduce_benchmark_accuracy
export PATH="/usersoftware/peerd/sotougl/.conda/envs/fastcds_bench/bin:$PATH"

echo "== GenomicFeatures start $(date) on $(hostname) (CPUs=$SLURM_CPUS_PER_TASK) =="
Rscript "$ROOT/scripts/04_run_genomicfeatures.R" \
    "$ROOT/work/discordant_refseq.gtf" \
    "$ROOT/work/discordant_tiles_tx.tsv" \
    "$ROOT/results/genomicfeatures_raw.tsv"
echo "== GenomicFeatures done $(date) =="
