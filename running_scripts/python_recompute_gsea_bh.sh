#!/bin/bash
#SBATCH --mail-user=annaludmir@mail.tau.ac.il
#SBATCH --mail-type=END,FAIL
#SBATCH --job-name=gsea_rebh
#SBATCH --mem=4G
#SBATCH --account=miridan-users_v2
#SBATCH --output=/miridan-data/annaludmir/jobs_output/%j.out
#SBATCH --error=/miridan-data/annaludmir/jobs_output/%j.err
#SBATCH --time=0-00:30:00
#SBATCH --partition=power-general-shared-pool
#SBATCH --qos=public

# Redo the GSEA BH FDR within each column for finished runs, without rerunning
# GSEA (see modules/recompute_gsea_bh.py). Updates the batch summaries given and
# their runs' GSEA_final_summary.csv; originals kept as *.before_bh_within_column.csv.
#
# Usage (default: the four 20261115 summaries used by the heatmap / bar plot):
#   sbatch running_scripts/python_recompute_gsea_bh.sh
#   sbatch running_scripts/python_recompute_gsea_bh.sh results/enrichment_results/batch_summary_X.csv ...

set -euo pipefail

module load mamba/mamba-1.5.8
cd /miridan-data/annaludmir/ndd_gene_modules

if [[ $# -gt 0 ]]; then
  SUMMARIES=("$@")
else
  SUMMARIES=(
    results/enrichment_results/batch_summary_20261115_final_genes_to_run_on_all_layers.csv
    results/enrichment_results/batch_summary_20261115_final_genes_to_run_on_all_layers_v2.csv
    results/enrichment_results/batch_summary_20261115_final_genes_to_run_on_cortex.csv
    results/enrichment_results/batch_summary_20261115_final_genes_to_run_on_cortex_v2.csv
  )
fi

mamba run -p /miridan-data/annaludmir/conda-envs/jupyter-scanpy_new \
  python -u modules/recompute_gsea_bh.py --batch-summaries "${SUMMARIES[@]}"

rc=$?
echo "Python exit code: $rc"
exit $rc
