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
#    Also top_candidates.csv: the non-leading genes most like the leading genes.
# 2. predict: PREDICT_LISTS (gene list names, found under GENE_LIST_DIR, each
#    scored as its own list), PREDICT_FILES (any CSVs) and PREDICT_GENES (one list).
#
#   sbatch running_scripts/python_leading_gene_classifier.sh                       # train + predict
#   sbatch --export=ALL,TRAIN=0 running_scripts/python_leading_gene_classifier.sh  # predict only
#     (uses the model trained before; edit the PREDICT_* lists below first)

set -euo pipefail

module load mamba/mamba-1.5.8
cd /miridan-data/annaludmir/ndd_gene_modules
D=results/enrichment_results

GENE_LIST="microcephaly_genes"
# V3 only. path[::scope]: ::Cortex / ::Cell Phase keep those runs of a folder script's summary
SUMMARIES=(
  "$D/batch_summary_20261224_final_genes_to_run_on.csv::Cortex"
  "$D/batch_summary_20261224_final_genes_to_run_on.csv::Cell Phase"
)
CONDITIONS=("CellCyclePhase: S" "CellCyclePhase: G2M" "CellClass: Neuronal IPC")
OUT="results/additional_analyses/leading_gene_classifier/$GENE_LIST"

TRAIN="${TRAIN:-1}"        # 0: predict only, with the model already in $OUT

# Gene lists to score: names (file name without .csv) under GENE_LIST_DIR,
# subfolders included; each its own list. GENE_LIST itself: its non-leading
# genes vs. its leading ones.
GENE_LIST_DIR="data/genes/final_genes_to_run_on"
PREDICT_LISTS=(microcephaly_genes autism_strong ASD_HC NDD_Fu SCZ_GWAS AD_GWAS PD)
PREDICT_FILES=()          # other CSVs, with a 'gene' column (else the first column)
PREDICT_GENES=()          # single genes, scored as one list named PREDICT_NAME
PREDICT_NAME="genes"

PY=(mamba run -p /miridan-data/annaludmir/conda-envs/jupyter-scanpy_new python -u modules/leading_gene_classifier.py)

if [[ "$TRAIN" != "0" ]]; then
  "${PY[@]}" train --batch-summaries "${SUMMARIES[@]}" --gene-list "$GENE_LIST" \
    --conditions "${CONDITIONS[@]}" --output-dir "$OUT"
elif [[ ! -f "$OUT/model.joblib" ]]; then
  echo "Error: TRAIN=0 but no trained model in $OUT"; exit 1
fi

for name in "${PREDICT_LISTS[@]}"; do
  f="$(find "$GENE_LIST_DIR" -type f -name "$name.csv" | sort | head -1)"
  if [[ -n "$f" ]]; then
    PREDICT_FILES+=("$f")
  else
    echo "[warning] gene list $name not found under $GENE_LIST_DIR, skipped"
  fi
done

if [[ ${#PREDICT_GENES[@]} -gt 0 || ${#PREDICT_FILES[@]} -gt 0 ]]; then
  P=(predict --model-dir "$OUT" --name "$PREDICT_NAME")
  if [[ ${#PREDICT_GENES[@]} -gt 0 ]]; then P+=(--genes "${PREDICT_GENES[@]}"); fi
  if [[ ${#PREDICT_FILES[@]} -gt 0 ]]; then P+=(--gene-file "${PREDICT_FILES[@]}"); fi
  "${PY[@]}" "${P[@]}"
fi
