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

# 1. GSEA heatmap of cortex and human_dev (all layers), V3 only.
# 2. For every column with a significant result there (FDR < 0.05, NES > 1.5):
#    its significant gene lists x conditions in V3, V2 and the Wang et al.
#    datasets (first trimester, 2nd+3rd trimesters) and Lattke et al. (first
#    trimester), one heatmap per column.
# See modules/gsea_heatmap_followup.py.
# Outputs: results/additional_analyses/gsea_heatmap_followup/
#
#   sbatch running_scripts/python_gsea_heatmap_followup.sh

set -euo pipefail

module load mamba/mamba-1.5.8
cd /miridan-data/annaludmir/ndd_gene_modules
D=results/enrichment_results

newest() {   # newest batch summary matching a pattern, e.g. newest "*_wang_et_al_first_tri"
  ls -t $D/batch_summary_$1.csv 2>/dev/null | head -1
}
WANG_T1=$(newest "*_wang_et_al_first_tri")
WANG_T23=$(newest "*_wang_et_al_tri23")
LATTKE_T1=$(newest "*_lattke_et_al_first_tri_1110")

# Block order in the follow-up heatmaps = this order; =Label under each block.
SUMMARIES=(
  "$D/batch_summary_20261115_final_genes_to_run_on_cortex.csv=Cortex V3"
  "$D/batch_summary_20261115_final_genes_to_run_on_cortex_v2.csv=Cortex V2"
  "$D/batch_summary_20261115_final_genes_to_run_on_all_layers.csv=All V3"
  "$D/batch_summary_20261115_final_genes_to_run_on_all_layers_v2.csv=All V2"
  "wang_et_al_first_tri_0610/batch_summary_20261208_final_genes_to_run_on_wang_et_al_first_tri.csv=Wang T1"
  "wang_et_al_tri23_0610/batch_summary_20261208_final_genes_to_run_on_wang_et_al_tri23.csv=Wang T2+3"
  "lattke_et_al_first_tri_1110/batch_summary_20261208_final_genes_to_run_on_lattke_et_al_first_tri_1110.csv=Lattke T1"
)
[[ -n "$WANG_T1" ]]  && SUMMARIES+=("$WANG_T1=Wang T1")    || echo "[warning] no Wang T1 batch summary"
[[ -n "$WANG_T23" ]] && SUMMARIES+=("$WANG_T23=Wang T2-3") || echo "[warning] no Wang T2+3 batch summary"
[[ -n "$LATTKE_T1" ]] && SUMMARIES+=("$LATTKE_T1=Lattke T1") || echo "[warning] no Lattke T1 batch summary"
printf 'Summary: %s\n' "${SUMMARIES[@]}"

# Gene lists, top to bottom (file name, optionally =Row label); empty = all.
GENE_LISTS=(
)
# Only these columns, in this order; empty = all columns of the V3 summaries.
COLUMNS=(
)

# Substitutes where a dataset lacks a column / condition (keyed by the labels above,
# e.g. Wang T2+3 has no CellClass: its Subclass instead); marked with a dagger.
ARGS=(--batch-summaries "${SUMMARIES[@]}" --primary "Cortex V3" "All V3"
      --substitutes config_files/gsea_heatmap_substitutes.yaml
      --output-dir results/additional_analyses/gsea_heatmap_followup)
[[ ${#GENE_LISTS[@]} -gt 0 ]] && ARGS+=(--gene-lists "${GENE_LISTS[@]}")
[[ ${#COLUMNS[@]}    -gt 0 ]] && ARGS+=(--columns "${COLUMNS[@]}")
# ARGS+=(--sig-q 0.05 --sig-nes 1.5)

mamba run -p /miridan-data/annaludmir/conda-envs/jupyter-scanpy_new \
  python -u modules/gsea_heatmap_followup.py "${ARGS[@]}"

rc=$?
echo "Python exit code: $rc"
exit $rc
