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

# GSEA NES bar plots: autism gene lists in Neurons and Neuroblasts, All layers
# vs Cortex: V3 only, and V3 + V2 (each chemistry its own group of bars). See modules/gsea_nes_barplot.py.

set -euo pipefail

module load mamba/mamba-1.5.8
cd /miridan-data/annaludmir/ndd_gene_modules

# Gene lists in bar / legend order; =Legend label
GENE_LISTS=(
  "autism_strong=ASD_SFARI_1"
  "ASD_SFARI_2"
  "ASD_SFARI_3"
  "ASD_SFARI_syndromic"
)
# One colour per gene list, same order: SFARI 1 -> 3 dark to light red, syndromic blue
COLORS=("#8b2a2e" "#cf6262" "#e9a7a7" "#4a72a8")
DIR=results/enrichment_results
OUT=results/additional_analyses/gsea_nes_barplot

plot() {   # plot <output.png> <summary=Label> ...
  local out=$1; shift
  mamba run -p /miridan-data/annaludmir/conda-envs/jupyter-scanpy_new \
    python -u modules/gsea_nes_barplot.py \
      --batch-summaries "$@" \
      --gene-lists "${GENE_LISTS[@]}" \
      --column CellClass \
      --conditions Neuron Neuroblast \
      --colors "${COLORS[@]}" \
      --output "$out"
}

rc=0
# V3 only. =Label: shown under the condition name, e.g. "Neuron (Cortex)"
plot "$OUT/autism_neuron_neuroblast_v3.png" \
  "$DIR/batch_summary_20261115_final_genes_to_run_on_all_layers.csv=All layers" \
  "$DIR/batch_summary_20261115_final_genes_to_run_on_cortex.csv=Cortex" || rc=1

# V3 and V2, each its own group of bars
plot "$OUT/autism_neuron_neuroblast_v3_v2.png" \
  "$DIR/batch_summary_20261115_final_genes_to_run_on_all_layers.csv=All layers, V3" \
  "$DIR/batch_summary_20261115_final_genes_to_run_on_all_layers_v2.csv=All layers, V2" \
  "$DIR/batch_summary_20261115_final_genes_to_run_on_cortex.csv=Cortex, V3" \
  "$DIR/batch_summary_20261115_final_genes_to_run_on_cortex_v2.csv=Cortex, V2" || rc=1

echo "Exit code: $rc"
exit $rc
