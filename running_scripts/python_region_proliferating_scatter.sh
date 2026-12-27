#!/bin/bash
#SBATCH --mail-user=annaludmir@mail.tau.ac.il
#SBATCH --mail-type=END,FAIL
#SBATCH --job-name=region_prolif
#SBATCH --mem=128G
#SBATCH --account=miridan-users_v2
#SBATCH --output=/miridan-data/annaludmir/jobs_output/%j.out
#SBATCH --error=/miridan-data/annaludmir/jobs_output/%j.err
#SBATCH --time=0-06:00:00
#SBATCH --partition=power-general-shared-pool
#SBATCH --qos=public
#SBATCH --exclude=compute-0-201

# Proliferating cells (Radial glia / Neuronal IPC / Glioblast, cell-cycle score
# > 0.004), all layers V3: Forebrain vs Midbrain vs Hindbrain, median expression
# and % expressing (raw, depth-matched) of the microcephaly_genes leading genes in
# CellCyclePhase S / G2M (S only / G2M only / both). See
# modules/region_proliferating_scatter.py.
# Outputs: results/additional_analyses/region_proliferating_scatter/<LABEL>/
#
#   sbatch running_scripts/python_region_proliferating_scatter.sh

set -euo pipefail

module load mamba/mamba-1.5.8
cd /miridan-data/annaludmir/ndd_gene_modules

# the all-layers cell-phase runs: the same dataset as the regions
SUMMARY="results/enrichment_results/batch_summary_20261224_final_genes_to_run_on.csv::All Layers Cell Phase"
H5AD="data/human_dev_without_week_5.h5ad"
GENE_LIST="microcephaly_genes"
TARGETS=(NDE1)            # highlighted in green when among the leading genes
LABEL="all_layers_v3_${GENE_LIST}_S_G2M"

ARGS=(--batch-summary "$SUMMARY" --gene-list "$GENE_LIST" --h5ad "$H5AD" --label "$LABEL"
      --column CellCyclePhase --condition-a S --condition-b G2M
      --chemistry v3 --target-genes "${TARGETS[@]}")
# ARGS+=(--all-proliferating)        # the proliferating classes, cycling or not
# ARGS+=(--median-over all)          # median over every cell, not only the expressing ones
# ARGS+=(--cycle-col cell_cycle_score)   # default: CellCycleFraction, else cell_cycle_score

mamba run -p /miridan-data/annaludmir/conda-envs/jupyter-scanpy_new \
  python -u modules/region_proliferating_scatter.py "${ARGS[@]}"
