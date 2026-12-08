#!/bin/bash
#SBATCH --mail-user=annaludmir@mail.tau.ac.il
#SBATCH --mail-type=END,FAIL
#SBATCH --job-name=heatmap_follow
#SBATCH --mem=8G
#SBATCH --account=miridan-users_v2
#SBATCH --output=/miridan-data/annaludmir/jobs_output/%j.out
#SBATCH --error=/miridan-data/annaludmir/jobs_output/%j.err
#SBATCH --time=0-00:30:00
#SBATCH --partition=power-general-shared-pool
#SBATCH --qos=public

# Per gene list group (config_files/gsea_heatmap_gene_list_groups.yaml):
# 1. primary/<group>/: cortex and human_dev (all layers) V3, one heatmap per column.
# 2. followup/<group>/: one heatmap per gene list with a significant result in 1.
#    (FDR < 0.05, NES > 1.5): its significant column: conditions (rows) in V3, V2,
#    Wang et al. T1 and T2+3 and Lattke et al. T1 (columns).
# See modules/gsea_heatmap_followup.py.
# Outputs: results/additional_analyses/gsea_heatmap_followup/
#
#   sbatch running_scripts/python_gsea_heatmap_followup.sh

set -euo pipefail

module load mamba/mamba-1.5.8
cd /miridan-data/annaludmir/ndd_gene_modules
D=results/enrichment_results

# Block order in the follow-up heatmaps = this order; =Label under each block.
SUMMARIES=(
  "$D/batch_summary_20261115_final_genes_to_run_on_cortex.csv=Cortex V3"
  "$D/batch_summary_20261115_final_genes_to_run_on_cortex_v2.csv=Cortex V2"
  "$D/batch_summary_20261101_core_cortex_cell_phase.csv=CellPhase V3"
  "$D/batch_summary_20261101_core_cortex_cell_phase_v2.csv=CellPhase V2"
  "$D/batch_summary_20261115_final_genes_to_run_on_all_layers.csv=All V3"
  "$D/batch_summary_20261115_final_genes_to_run_on_all_layers_v2.csv=All V2"
  "$D/wang_et_al_first_tri_0610/kim_et_al_2024/batch_summary_20261208_final_genes_to_run_on_wang_et_al_first_tri.csv=Wang T1"
  "$D/wang_et_al_tri23_0610/batch_summary_20261208_final_genes_to_run_on_wang_et_al_tri23.csv=Wang T2+3"
  "$D/lattke_et_al_first_tri_1110/batch_summary_20261208_final_genes_to_run_on_lattke_et_al_first_tri_1110.csv=Lattke T1"
)
printf 'Summary: %s\n' "${SUMMARIES[@]}"

# Only these columns, in this order; empty = all columns of the V3 summaries.
COLUMNS=(
)

# Substitutes where a dataset lacks a column / condition (keyed by the labels above,
# e.g. Wang T2+3 has no CellClass: its Subclass instead); marked with a dagger.
ARGS=(--batch-summaries "${SUMMARIES[@]}" --primary "Cortex V3" "CellPhase V3" "All V3"
      --substitutes config_files/gsea_heatmap_substitutes.yaml
      --gene-list-groups config_files/gsea_heatmap_gene_list_groups.yaml
      --output-dir results/additional_analyses/gsea_heatmap_followup)
[[ ${#COLUMNS[@]}    -gt 0 ]] && ARGS+=(--columns "${COLUMNS[@]}")
# ARGS+=(--sig-q 0.05 --sig-nes 1.5)

mamba run -p /miridan-data/annaludmir/conda-envs/jupyter-scanpy_new \
  python -u modules/gsea_heatmap_followup.py "${ARGS[@]}"

rc=$?
echo "Python exit code: $rc"
exit $rc
