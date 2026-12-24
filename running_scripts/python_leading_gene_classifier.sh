#!/bin/bash
#SBATCH --mail-user=annaludmir@mail.tau.ac.il
#SBATCH --mail-type=END,FAIL
#SBATCH --job-name=lead_classify
#SBATCH --mem=16G
#SBATCH --cpus-per-task=4
#SBATCH --account=miridan-users_v2
#SBATCH --output=/miridan-data/annaludmir/jobs_output/%j.out
#SBATCH --error=/miridan-data/annaludmir/jobs_output/%j.err
#SBATCH --time=0-02:00:00
#SBATCH --partition=power-general-shared-pool
#SBATCH --qos=public
#SBATCH --exclude=compute-0-201

# Leading gene classifier (modules/leading_gene_classifier.py):
# 1. train: the leading genes of GENE_LIST in CONDITIONS (one merged list) vs. all
#    other genes, described by their GES profiles; with / without the defining
#    conditions' GES files, logistic regression and random forest, 5-fold CV.
# 2. predict (optional): PREDICT_GENES and / or PREDICT_FILES scored by it.
#
#   sbatch running_scripts/python_leading_gene_classifier.sh

set -euo pipefail

module load mamba/mamba-1.5.8
cd /miridan-data/annaludmir/ndd_gene_modules
D=results/enrichment_results

GENE_LIST="microcephaly_genes"
# V3 only. path[::scope]: ::Cortex / ::Cell Phase keep those runs of a folder script's summary
SUMMARIES=(
  "$D/batch_summary_20261223_final_genes_to_run_on.csv::Cortex"
  "$D/batch_summary_20261223_final_genes_to_run_on.csv::Cell Phase"
)
CONDITIONS=("CellCyclePhase: S" "CellCyclePhase: G2M" "CellClass: Neuronal IPC")
OUT="results/additional_analyses/leading_gene_classifier/$GENE_LIST"

# Genes to score after training (empty: training only)
PREDICT_GENES=()
PREDICT_FILES=()          # CSVs with a 'gene' column (else the first column)
PREDICT_NAME="predict"

PY=(mamba run -p /miridan-data/annaludmir/conda-envs/jupyter-scanpy_new python -u modules/leading_gene_classifier.py)

"${PY[@]}" train --batch-summaries "${SUMMARIES[@]}" --gene-list "$GENE_LIST" \
  --conditions "${CONDITIONS[@]}" --output-dir "$OUT"

if [[ ${#PREDICT_GENES[@]} -gt 0 || ${#PREDICT_FILES[@]} -gt 0 ]]; then
  P=(predict --model-dir "$OUT" --name "$PREDICT_NAME")
  if [[ ${#PREDICT_GENES[@]} -gt 0 ]]; then P+=(--genes "${PREDICT_GENES[@]}"); fi
  if [[ ${#PREDICT_FILES[@]} -gt 0 ]]; then P+=(--gene-file "${PREDICT_FILES[@]}"); fi
  "${PY[@]}" "${P[@]}"
fi
