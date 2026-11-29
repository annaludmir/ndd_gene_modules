#!/bin/bash
#SBATCH --mail-user=annaludmir@mail.tau.ac.il
#SBATCH --mail-type=END,FAIL
#SBATCH --job-name=nes_barplot
#SBATCH --mem=4G
#SBATCH --account=miridan-users_v2
#SBATCH --output=/miridan-data/annaludmir/jobs_output/%j.out
#SBATCH --error=/miridan-data/annaludmir/jobs_output/%j.err
#SBATCH --time=0-00:15:00
#SBATCH --partition=power-general-shared-pool
#SBATCH --qos=public

# GSEA NES bar plot: autism gene lists in Neurons and Neuroblasts, All layers
# vs Cortex (V3). See modules/gsea_nes_barplot.py.

set -euo pipefail

module load mamba/mamba-1.5.8
cd /miridan-data/annaludmir/ndd_gene_modules

# =Label: shown under the condition name, e.g. "Neuron (Cortex)"
BATCH_SUMMARIES=(
  "results/enrichment_results/batch_summary_20261115_final_genes_to_run_on_all_layers.csv=All layers"
  "results/enrichment_results/batch_summary_20261115_final_genes_to_run_on_cortex.csv=Cortex"
)
# Bar / legend order; =Legend label
GENE_LISTS=(
  "ASD_HC"
  "autism_strong=ASD_SFARI_1"
  "ASD_SFARI_2"
  "ASD_SFARI_3"
  "ASD_SFARI_syndromic"
)

mamba run -p /miridan-data/annaludmir/conda-envs/jupyter-scanpy_new \
  python -u modules/gsea_nes_barplot.py \
    --batch-summaries "${BATCH_SUMMARIES[@]}" \
    --gene-lists "${GENE_LISTS[@]}" \
    --column CellClass \
    --conditions Neuron Neuroblast \
    --output results/additional_analyses/gsea_nes_barplot/autism_neuron_neuroblast_v3.png
    # --colors "#8b2a2e" "#b23b3b" "#cf6262" "#e9a7a7" "#4a72a8"   # one per gene list

rc=$?
echo "Python exit code: $rc"
exit $rc
