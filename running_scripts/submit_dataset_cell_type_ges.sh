#!/bin/bash
# GES of the external datasets with their cell-type columns: run this on the
# login node (it only calls sbatch), from the repo folder:
#
#   bash running_scripts/submit_dataset_cell_type_ges.sh
#
# 1. running_scripts/python_dataset_neuron_maturity.sh -> <file>_neuron_maturity.h5ad
#    (adds NeuronMaturity, Braun et al. 2023 markers; the GES configs read these files)
# 2. after it, one GES job per dataset (running_scripts/python_ges_score.sh):
#      config_files/ges_score_cortex_config_wang_et_al_first_tri.yaml
#      config_files/ges_score_cortex_config_wang_et_al_tri23.yaml
#      config_files/ges_score_cortex_config_lattke_et_al_first_tri_1110.yaml
# 3. then the enrichment, e.g.
#      sbatch running_scripts/python_gsea_enrichment_folder_one_config.sh \
#             <gene_list_dir> config_files/enrichment_wang_et_al_first_tri_config.yaml
#    (its ges_results_folder …_20* picks the newest GES run by itself)
#
# The annotation exists already: SKIP_MATURITY=true (GES jobs start at once).

set -euo pipefail
cd "$(dirname "$0")/.."

SKIP_MATURITY=${SKIP_MATURITY:-false}
# 64G ran out of memory for Wang T2+3 (65k cells, ~2,100 genes per cell); GES_MEM=... to change
GES_RES=(--mem="${GES_MEM:-200G}" --time=0-12:00:00)

dep=()
if [[ "$SKIP_MATURITY" != "true" ]]; then
  jid=$(sbatch --parsable running_scripts/python_dataset_neuron_maturity.sh)
  echo "maturity annotation: job $jid"
  dep=(--dependency="afterok:$jid")
fi

for pair in "w1:ges_score_cortex_config_wang_et_al_first_tri.yaml" \
            "w23:ges_score_cortex_config_wang_et_al_tri23.yaml" \
            "l1:ges_score_cortex_config_lattke_et_al_first_tri_1110.yaml"; do
  short=${pair%%:*}; cfg=config_files/${pair#*:}
  jid=$(sbatch --parsable "${GES_RES[@]}" ${dep[@]+"${dep[@]}"} --job-name="ges_${short}" \
        running_scripts/python_ges_score.sh "$cfg")
  echo "$cfg: job $jid ${dep[*]:-}"
done
