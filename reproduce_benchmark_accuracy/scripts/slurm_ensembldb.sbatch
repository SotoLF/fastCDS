#!/bin/bash
#SBATCH --job-name=fcds_edb
#SBATCH --partition=cpushort
#SBATCH --array=1-16
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=00:30:00
#SBATCH --output=work/logs/edb.%A_%a.log

set -euo pipefail
ROOT="${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"

SHARD=$SLURM_ARRAY_TASK_ID
NSHARDS=16
LOCAL_DB="/tmp/ensdb_v113_${SLURM_JOB_ID}_${SHARD}.sqlite"
trap 'rm -f "$LOCAL_DB"' EXIT

cp "$ROOT/data/ah_cache/b10ae5fc19f76_126071" "$LOCAL_DB"
mkdir -p "$ROOT/work/ensembldb_shards"

echo "== ensembldb shard $SHARD/$NSHARDS start $(date) on $(hostname) =="
Rscript "$ROOT/scripts/05_run_ensembldb.R" \
    "$LOCAL_DB" \
    "$ROOT/work/discordant_tiles_ensp.tsv" \
    "$ROOT/work/ensembldb_shards/shard_${SHARD}.tsv" \
    "$SHARD" "$NSHARDS"
echo "== ensembldb shard $SHARD/$NSHARDS done $(date) =="
