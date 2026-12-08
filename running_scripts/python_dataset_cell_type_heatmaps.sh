#!/bin/bash
#SBATCH --mail-user=annaludmir@mail.tau.ac.il
#SBATCH --mail-type=END,FAIL
#SBATCH --job-name=ct_heatmaps
#SBATCH --mem=8G
#SBATCH --account=miridan-users_v2
#SBATCH --output=/miridan-data/annaludmir/jobs_output/%j.out
#SBATCH --error=/miridan-data/annaludmir/jobs_output/%j.err
#SBATCH --time=0-00:30:00
#SBATCH --partition=power-general-shared-pool
#SBATCH --qos=public

# GSEA NES heatmaps of the cell-type columns of the external datasets (gene
# lists x conditions; see modules/gsea_heatmap.py), from the batch summaries of
# the enrichment runs with enrichment_wang_et_al_* / enrichment_lattke_* configs:
#
#   neurons.png  NeuronType (excitatory vs inhibitory), ExcitatoryGroup,
#                ExcitatoryStage, InhibitoryGroup, InhibitoryStage, NeuronMaturity
#                (+ one figure per column: neurons_<Column>.png)
#   glia.png     RGType (vRG / oRG / tRG), AstrocyteType   (Wang et al. only)
#
# Each group is compared within its own kind (excitatory groups with the other
# excitatory neurons, RG types with the other RG, ...), so read a column on its own.
#
#   sbatch running_scripts/python_dataset_cell_type_heatmaps.sh <label> <summary.csv=Name> [<summary.csv=Name> ...]
#   e.g. sbatch running_scripts/python_dataset_cell_type_heatmaps.sh wang \
#          results/enrichment_results/batch_summary_<date>_<lists>_wang_et_al_first_tri.csv="Wang T1" \
#          results/enrichment_results/batch_summary_<date>_<lists>_wang_et_al_tri23.csv="Wang T2-3"
# Several summaries: each column is drawn once per summary, side by side.
# Outputs: results/additional_analyses/dataset_cell_type_heatmaps/<label>/
# Gene lists: all in the summaries; set GENE_LISTS below to choose and order them.

set -euo pipefail

module load mamba/mamba-1.5.8
cd /miridan-data/annaludmir/ndd_gene_modules

if [[ $# -lt 2 ]]; then
  echo "Usage: sbatch running_scripts/python_dataset_cell_type_heatmaps.sh <label> <summary.csv=Name> [...]"
  exit 1
fi
LABEL=$1; shift
SUMMARIES=("$@")
OUT=results/additional_analyses/dataset_cell_type_heatmaps/$LABEL

GENE_LISTS=(
  # "autism_strong=ASD_SFARI_1"
  # "ASD_SFARI_2"
)

heatmap() {   # heatmap <output.png> <title> <column> ...
  local out=$1 title=$2; shift 2
  local args=(--batch-summaries "${SUMMARIES[@]}" --columns "$@" --title "$title" --output "$out")
  [[ ${#GENE_LISTS[@]} -gt 0 ]] && args+=(--gene-lists "${GENE_LISTS[@]}")
  mamba run -p /miridan-data/annaludmir/conda-envs/jupyter-scanpy_new \
    python -u modules/gsea_heatmap.py "${args[@]}"
}

rc=0
heatmap "$OUT/neurons.png" "Neurons: excitatory vs inhibitory, groups and maturity" \
  NeuronType ExcitatoryGroup ExcitatoryStage InhibitoryGroup InhibitoryStage NeuronMaturity || rc=1
# Wang et al. only; a summary without these columns just has no glia figure
heatmap "$OUT/glia.png" "Radial glia and astrocyte types" RGType AstrocyteType \
  || echo "[note] no RGType / AstrocyteType in these summaries: no glia figure"

echo "Exit code: $rc"
exit $rc
