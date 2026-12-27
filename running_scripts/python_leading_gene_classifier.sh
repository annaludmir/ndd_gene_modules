#!/bin/bash
#SBATCH --mail-user=annaludmir@mail.tau.ac.il
#SBATCH --mail-type=END,FAIL
#SBATCH --job-name=lead_classify
#SBATCH --mem=48G
#SBATCH --cpus-per-task=8
#SBATCH --account=miridan-users_v2
#SBATCH --output=/miridan-data/annaludmir/jobs_output/%j.out
#SBATCH --error=/miridan-data/annaludmir/jobs_output/%j.err
#SBATCH --time=2-00:00:00
#SBATCH --partition=power-general-shared-pool
#SBATCH --qos=public
#SBATCH --exclude=compute-0-201

# Leading gene classifier (modules/leading_gene_classifier.py), per dataset
# (DATASETS: cortex, all_layers; each its own leading genes, GES data and h5ad,
# in $BASE/<dataset>/), three ways:
#   leading/      positives = the leading genes of GENE_LIST in CONDITIONS
#   full_list/    positives = every gene of GENE_LIST
#   non_leading/  positives = GENE_LIST's other genes; its leading genes left out
#                 of the training (scored only)
#   <mode>_h5ad/  the same, but the features straight from the raw expression in
#                 H5AD (per group of GROUP_COLUMNS: mean log1p CP10k, % expressing),
#                 no GES statistics; same genes as the GES models
# Same features (GES profiles; with / without the CONDITIONS' GES files),
# logistic regression and random forest, 5-fold CV. Each also writes
# top_candidates.csv (non-positive genes most like the positives).
# Then each scores PREDICT_LISTS (names under GENE_LIST_DIR), PREDICT_FILES and
# PREDICT_GENES, and compare_<A>_vs_<B>/ sets two side by side.
#
#   sbatch running_scripts/python_leading_gene_classifier.sh                       # train + predict + compare
#   MODES=non_leading sbatch running_scripts/python_leading_gene_classifier.sh     # only that one (+ compares)
#   DATASETS=all_layers sbatch running_scripts/python_leading_gene_classifier.sh   # one dataset
#   MODES="leading_h5ad full_list_h5ad non_leading_h5ad" sbatch running_scripts/python_leading_gene_classifier.sh
#   sbatch --export=ALL,TRAIN=0 running_scripts/python_leading_gene_classifier.sh  # predict + compare only
#     (uses the models trained before; edit the PREDICT_* lists below first)

set -euo pipefail

module load mamba/mamba-1.5.8
cd /miridan-data/annaludmir/ndd_gene_modules
D=results/enrichment_results

GENE_LIST="microcephaly_genes"
SUMMARY="$D/batch_summary_20261224_final_genes_to_run_on.csv"
CONDITIONS=("CellCyclePhase: S" "CellCyclePhase: G2M" "CellClass: Neuronal IPC")
DATASETS="${DATASETS:-cortex all_layers}"
# per dataset (V3 only): the summary's scopes (path::scope keeps those runs), the
# h5ad of the <mode>_h5ad features (raw counts) and its group columns
set_dataset() {
  case "$1" in
    cortex)
      SUMMARIES=("$SUMMARY::Cortex" "$SUMMARY::Cell Phase")
      H5AD="data/Cortex_EMX1_louvain3_passedQC_PostM_rev1.h5ad"
      GROUP_COLUMNS=(CellClass CellCyclePhase) ;;
    all_layers)
      SUMMARIES=("$SUMMARY::All Layers" "$SUMMARY::All Layers Cell Phase")
      H5AD="data/human_dev_without_week_5_cc_annotated.h5ad"
      GROUP_COLUMNS=(CellClass Region CellCyclePhase) ;;
    *) echo "Error: unknown dataset $1"; exit 1 ;;
  esac
}
# repeated 5-fold cross-validation (other random splits each time): metrics as
# mean +- SD, each gene's score the mean of its out-of-fold scores; ~REPEATS x time
REPEATS=10
ROOT="results/additional_analyses/leading_gene_classifier/$GENE_LIST"

TRAIN="${TRAIN:-1}"        # 0: predict + compare only, with the models already in $ROOT/<dataset>
MODES="${MODES:-leading full_list non_leading leading_h5ad full_list_h5ad non_leading_h5ad}"     # which classifiers to train / predict
# pairs compared (each where both are trained)
COMPARE=("leading full_list" "leading non_leading" "full_list non_leading"
         "leading leading_h5ad" "full_list full_list_h5ad" "non_leading non_leading_h5ad"
         "leading_h5ad non_leading_h5ad")

GENE_LIST_DIR="data/genes/final_genes_to_run_on"
PREDICT_LISTS=(microcephaly_genes autism_strong ASD_HC NDD_Fu SCZ_GWAS AD_GWAS PD)
PREDICT_FILES=(           # other CSVs, with a 'gene' column (else the first column)
  data/genes/ID_SYNDD/ID_SYNDD_Microcephaly.csv
)
PREDICT_GENES=()          # single genes, scored as one list named PREDICT_NAME
PREDICT_NAME="genes"

PY=(mamba run -p /miridan-data/annaludmir/conda-envs/jupyter-scanpy_new python -u modules/leading_gene_classifier.py)

# the gene list file itself (positives of full_list/)
GENE_LIST_FILE="$(find "$GENE_LIST_DIR" -type f -name "$GENE_LIST.csv" | sort | head -1)"
if [[ -z "$GENE_LIST_FILE" ]]; then
  echo "Error: $GENE_LIST.csv not found under $GENE_LIST_DIR"; exit 1
fi

for name in "${PREDICT_LISTS[@]}"; do
  f="$(find "$GENE_LIST_DIR" -type f -name "$name.csv" | sort | head -1)"
  if [[ -n "$f" ]]; then
    PREDICT_FILES+=("$f")
  else
    echo "[warning] gene list $name not found under $GENE_LIST_DIR, skipped"
  fi
done

for DATASET in $DATASETS; do
set_dataset "$DATASET"
BASE="$ROOT/$DATASET"
echo
echo "================================ $DATASET ================================"
for MODE in $MODES; do
  OUT="$BASE/$MODE"
  echo
  echo "################ $DATASET / $MODE ################"
  if [[ "$TRAIN" != "0" ]]; then
    T=(train --batch-summaries "${SUMMARIES[@]}" --gene-list "$GENE_LIST"
       --conditions "${CONDITIONS[@]}" --repeats "$REPEATS" --output-dir "$OUT")
    if [[ "$MODE" == *_h5ad ]]; then
      T+=(--feature-source h5ad --h5ad "$H5AD" --group-columns "${GROUP_COLUMNS[@]}" --chemistry v3)
    fi
    case "${MODE%_h5ad}" in
      leading)     ;;
      full_list)   T+=(--positives list --gene-list-file "$GENE_LIST_FILE") ;;
      non_leading) T+=(--positives list_minus_leading --gene-list-file "$GENE_LIST_FILE") ;;
      *) echo "Error: unknown mode $MODE"; exit 1 ;;
    esac
    "${PY[@]}" "${T[@]}"
  elif [[ ! -f "$OUT/model.joblib" ]]; then
    echo "Error: TRAIN=0 but no trained model in $OUT"; exit 1
  fi

  if [[ ${#PREDICT_GENES[@]} -gt 0 || ${#PREDICT_FILES[@]} -gt 0 ]]; then
    P=(predict --model-dir "$OUT" --name "$PREDICT_NAME")
    if [[ ${#PREDICT_GENES[@]} -gt 0 ]]; then P+=(--genes "${PREDICT_GENES[@]}"); fi
    if [[ ${#PREDICT_FILES[@]} -gt 0 ]]; then P+=(--gene-file "${PREDICT_FILES[@]}"); fi
    "${PY[@]}" "${P[@]}"
  fi
done

for pair in "${COMPARE[@]}"; do
  read -r A B <<< "$pair"
  if [[ -f "$BASE/$A/model.joblib" && -f "$BASE/$B/model.joblib" ]]; then
    echo
    echo "################ $DATASET: $A vs $B ################"
    "${PY[@]}" compare --model-dirs "$BASE/$A" "$BASE/$B" --names "$A" "$B" \
      --output-dir "$BASE/compare_${A}_vs_${B}"
  fi
done
done
