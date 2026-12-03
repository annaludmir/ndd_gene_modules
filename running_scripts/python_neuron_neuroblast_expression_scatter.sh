#!/bin/bash
#SBATCH --mail-user=annaludmir@mail.tau.ac.il
#SBATCH --mail-type=END,FAIL
#SBATCH --job-name=nrn_nb_scatter
#SBATCH --mem=64G
#SBATCH --account=miridan-users_v2
#SBATCH --output=/miridan-data/annaludmir/jobs_output/%j.out
#SBATCH --error=/miridan-data/annaludmir/jobs_output/%j.err
#SBATCH --time=0-06:00:00
#SBATCH --partition=power-general-shared-pool
#SBATCH --qos=public

# Neuron vs Neuroblast, per gene: % expressing and median expression, for the
# leading genes of the ASD lists + autism_strong (Neuroblast only / Neuron only /
# both), cortex V3 and all layers V3. See modules/neuron_neuroblast_expression_scatter.py.
# Outputs: results/additional_analyses/neuron_neuroblast_expression_scatter/{cortex_v3,all_layers_v3}/
#
#   sbatch running_scripts/python_neuron_neuroblast_expression_scatter.sh
#   MEDIAN_OVER=all sbatch --export=ALL ...   median over every cell, not only the expressing ones

set -euo pipefail

module load mamba/mamba-1.5.8
cd /miridan-data/annaludmir/ndd_gene_modules
ENV=/miridan-data/annaludmir/conda-envs/jupyter-scanpy_new
DIR=results/enrichment_results
MEDIAN_OVER=${MEDIAN_OVER:-expressing}

run() {   # run <label> <title> <batch summary> <h5ad>
  mamba run -p "$ENV" python -u modules/neuron_neuroblast_expression_scatter.py \
    --label "$1" --title "$2" --batch-summary "$3" --h5ad "$4" \
    --gene-lists "ASD*" autism_strong \
    --chemistry v3 --median-over "$MEDIAN_OVER"
}

rc=0
# the h5ad files the GES runs of these summaries used (ges_score_*_config.yaml)
run cortex_v3 "Cortex (V3)" \
  "$DIR/batch_summary_20261115_final_genes_to_run_on_cortex.csv" \
  data/Cortex_EMX1_louvain3_passedQC_PostM_rev1.h5ad || rc=1
run all_layers_v3 "All layers (V3)" \
  "$DIR/batch_summary_20261115_final_genes_to_run_on_all_layers.csv" \
  data/human_dev_without_week_5.h5ad || rc=1

echo "Exit code: $rc"
exit $rc
