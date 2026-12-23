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
# 3. opposite/<group>/: the other way round: one heatmap per gene list with a
#    significant result in Wang T1, Lattke T1 or Wang T2+3: those conditions (rows)
#    in every dataset, ours included.
# See modules/gsea_heatmap_followup.py.
# Outputs: results/additional_analyses/gsea_heatmap_followup/
#
#   sbatch running_scripts/python_gsea_heatmap_followup.sh

set -euo pipefail

module load mamba/mamba-1.5.8
cd /miridan-data/annaludmir/ndd_gene_modules
D=results/enrichment_results

# Block order in the follow-up heatmaps = this order; =Label under each block.
# The folder scripts' summaries hold every scope (Cortex, Cell Phase, All Layers,
# All Layers Cell Phase): path::<scope>=Label keeps one. Entries may share a label
# (final_genes_to_run_on and ID_SYNDD: the same runs, other gene lists).
V3=("$D/batch_summary_20261217_final_genes_to_run_on.csv" "$D/batch_summary_20261217_ID_SYNDD.csv")
V2=("$D/batch_summary_20261217_final_genes_to_run_on_v2.csv" "$D/batch_summary_20261217_ID_SYNDD_v2.csv")
scoped() {   # scoped <scope> <label> <files...>
  local scope="$1" label="$2"; shift 2
  for f in "$@"; do printf '%s\n' "$f::$scope=$label"; done
}

SUMMARIES=()
while IFS= read -r x; do SUMMARIES+=("$x"); done < <(
  scoped "Cortex"     "Cortex V3"    "${V3[@]}"
  scoped "Cortex"     "Cortex V2"    "${V2[@]}"
  scoped "Cell Phase" "CellPhase V3" "${V3[@]}"
  scoped "Cell Phase" "CellPhase V2" "${V2[@]}"
  scoped "All Layers" "All V3"       "${V3[@]}"
  scoped "All Layers" "All V2"       "${V2[@]}"
  scoped "All Layers Cell Phase" "All CellPhase V3" "${V3[@]}"
  scoped "All Layers Cell Phase" "All CellPhase V2" "${V2[@]}"
)
SUMMARIES+=(
  "$D/wang_et_al_first_tri_0610/kim_et_al_2024/batch_summary_20261208_final_genes_to_run_on_wang_et_al_first_tri.csv=Wang T1"
  "$D/wang_et_al_first_tri_0610/kim_et_al_2024/batch_summary_20261217_ID_SYNDD_wang_et_al_first_tri.csv=Wang T1"
  "$D/lattke_et_al_first_tri_1110/batch_summary_20261208_final_genes_to_run_on_lattke_et_al_first_tri_1110.csv=Lattke T1"
  "$D/lattke_et_al_first_tri_1110/batch_summary_20261217_ID_SYNDD_lattke_et_al_first_tri_1110.csv=Lattke T1"
  "$D/wang_et_al_tri23_0610/batch_summary_20261208_final_genes_to_run_on_wang_et_al_tri23.csv=Wang T2+3"
  "$D/wang_et_al_tri23_0610/batch_summary_20261217_ID_SYNDD_wang_et_al_tri23.csv=Wang T2+3"
)
printf 'Summary: %s\n' "${SUMMARIES[@]}"

# Only these columns, in this order; empty = all columns of the V3 summaries.
COLUMNS=(
)

# Substitutes where a dataset lacks a column / condition (keyed by the labels above,
# e.g. Wang T2+3 has no CellClass: its Subclass instead); marked with a dagger.
ARGS=(--batch-summaries "${SUMMARIES[@]}" --primary "Cortex V3" "CellPhase V3" "All V3" "All CellPhase V3"
      --substitutes config_files/gsea_heatmap_substitutes.yaml
      --gene-list-groups config_files/gsea_heatmap_gene_list_groups.yaml
      --followup-exclude "All V3" "All V2"          # all layers: primary figures only
      --followup-separate CellCyclePhase             # its own follow-up figure
      --followup-exclude-columns Proliferation_CellCycle   # primary figures only
                                 InhibitorySubtype ExcitatorySubtype   # NeuronLineage only
      --opposite-from "Wang T1" "Lattke T1" "Wang T2+3"    # opposite/: their significant results in our data
      --output-dir results/additional_analyses/gsea_heatmap_followup)
[[ ${#COLUMNS[@]}    -gt 0 ]] && ARGS+=(--columns "${COLUMNS[@]}")
# ARGS+=(--sig-q 0.05 --sig-nes 1.5)

mamba run -p /miridan-data/annaludmir/conda-envs/jupyter-scanpy_new \
  python -u modules/gsea_heatmap_followup.py "${ARGS[@]}"

rc=$?
echo "Python exit code: $rc"
exit $rc
