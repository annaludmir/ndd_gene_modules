#!/bin/bash
#SBATCH --mail-user=annaludmir@mail.tau.ac.il
#SBATCH --mail-type=END,FAIL
#SBATCH --job-name=inspect_atac
#SBATCH --mem=32G
#SBATCH --account=miridan-users_v2
#SBATCH --output=/miridan-data/annaludmir/jobs_output/%j.out
#SBATCH --error=/miridan-data/annaludmir/jobs_output/%j.err
#SBATCH --time=0-01:00:00
#SBATCH --partition=power-general-shared-pool
#SBATCH --qos=public
#SBATCH --exclude=compute-0-201

# What an ATAC h5ad holds (peaks, obs columns, ...) and whether its cells are the
# RNA h5ad's (multiome): see modules/inspect_atac_h5ad.py. Fill ATAC_H5AD (and
# FRAGMENTS if there is one), then:
#
#   sbatch running_scripts/python_inspect_atac_h5ad.sh
#   (or: sbatch running_scripts/python_inspect_atac_h5ad.sh <atac.h5ad> [fragments.tsv.bgz])

set -euo pipefail

module load mamba/mamba-1.5.8
cd /miridan-data/annaludmir/ndd_gene_modules

ATAC_H5AD="${1:-}"                    # e.g. /miridan-storage/annaludmir/atac-seq/wang_et_al_atac.h5ad
FRAGMENTS="${2:-}"                    # optional
RNA_H5AD="data/datasets/processed/wang_et_al_dataset_prenatal_ccp.h5ad"

if [[ -z "$ATAC_H5AD" ]]; then
  echo "Usage: sbatch running_scripts/python_inspect_atac_h5ad.sh <atac.h5ad> [fragments.tsv.bgz]"; exit 1
fi
ARGS=(--atac "$ATAC_H5AD" --rna "$RNA_H5AD")
if [[ -n "$FRAGMENTS" ]]; then ARGS+=(--fragments "$FRAGMENTS"); fi

mamba run -p /miridan-data/annaludmir/conda-envs/jupyter-scanpy_new \
  python -u modules/inspect_atac_h5ad.py "${ARGS[@]}"
