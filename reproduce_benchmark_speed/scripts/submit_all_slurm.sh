#!/usr/bin/env bash
# Submit all Laptop (4 CPUs, 16 GB RAM) and HPC (16 CPUs, 64 GB RAM) speed/memory
# benchmark jobs to SLURM. Optional first arg: dependency job ID from slurm_prep.sbatch.
set -euo pipefail
SDIR=$(cd -- "$(dirname -- "$0")" && pwd)
DEP_FLAG=()
if [ -n "${1:-}" ]; then
  DEP_FLAG=(--dependency="afterok:$1")
fi

for s in \
  slurm_laptop_fastcds.sbatch \
  slurm_laptop_validate_scaling.sbatch \
  slurm_laptop_local_tools.sbatch \
  slurm_laptop_ensembldb.sbatch \
  slurm_laptop_rest.sbatch \
  slurm_laptop_uniprot.sbatch \
  slurm_hpc_fastcds.sbatch \
  slurm_hpc_validate_scaling.sbatch \
  slurm_hpc_local_tools.sbatch \
  slurm_hpc_ensembldb.sbatch \
  slurm_hpc_rest.sbatch \
  slurm_hpc_uniprot.sbatch
do
  sbatch "${DEP_FLAG[@]}" "$SDIR/$s"
done
