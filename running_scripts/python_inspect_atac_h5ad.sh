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

# What the Wang ATAC data holds and whether its nuclei are the Wang RNA's
# (multiome): see modules/inspect_atac_h5ad.py. With fragments only (CELLxGENE
# multiome: the dataset's h5ad is the RNA), the fragment barcodes are compared
# with the RNA cells.
#
#   sbatch running_scripts/python_inspect_atac_h5ad.sh                  # the fragments below
#   ATAC_H5AD=<atac.h5ad> sbatch running_scripts/python_inspect_atac_h5ad.sh   # an ATAC h5ad too
#   RNA_H5AD=<rna.h5ad> FRAGMENTS=<f.tsv.bgz> sbatch ...                      # other files

set -euo pipefail

module load mamba/mamba-1.5.8
cd /miridan-data/annaludmir/ndd_gene_modules

ATAC_H5AD="${ATAC_H5AD:-}"            # optional: a cells x peaks h5ad
FRAGMENTS="${FRAGMENTS:-/miridan-storage/annaludmir/wang-et-al-atac-seq/46b43994-2af5-4359-bf75-3314a0d3a7a5-fragment.tsv.bgz}"
RNA_H5AD="${RNA_H5AD:-data/datasets/processed/wang_et_al_dataset_prenatal_ccp.h5ad}"

ARGS=(--rna "$RNA_H5AD")
if [[ -n "$ATAC_H5AD" ]]; then ARGS+=(--atac "$ATAC_H5AD"); fi
if [[ -n "$FRAGMENTS" ]]; then ARGS+=(--fragments "$FRAGMENTS"); fi

mamba run -p /miridan-data/annaludmir/conda-envs/jupyter-scanpy_new \
  python -u modules/inspect_atac_h5ad.py "${ARGS[@]}"
