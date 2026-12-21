#!/bin/bash
#SBATCH --mail-user=annaludmir@mail.tau.ac.il
#SBATCH --mail-type=END,FAIL
#SBATCH --job-name=gsea_dir_all_v2
#SBATCH --mem=500G
# #SBATCH --mem=250G
#SBATCH --account=miridan-users_v2
#SBATCH --output=/miridan-data/annaludmir/jobs_output/%j.out
#SBATCH --error=/miridan-data/annaludmir/jobs_output/%j.err
#SBATCH --time=1-00:00:00
# # public
#SBATCH --partition=power-general-shared-pool
#SBATCH --qos=public
# # miris partition
# #SBATCH --partition=gpu-miridan-pool
# #SBATCH --qos=owner
# #SBATCH --gres=gpu:0
# # deprecated
# # SBATCH --account=public-users_v2

set -euo pipefail

module load mamba/mamba-1.5.8
mamba activate /miridan-data/annaludmir/conda-envs/jupyter-scanpy_new
cd /miridan-data/annaludmir/ndd_gene_modules

PIPELINE_SCRIPT="modules/enrichment_pipeline_for_gene_list.py"
GENE_LIST_DIR="${1:-}"
RUN_NAME_PREFIX="${2:-}"

if [[ -z "$GENE_LIST_DIR" ]]; then
  echo "Usage: sbatch running_scripts/python_gsea_enrichment_folder_all_configs.sh <gene_list_dir> [run_name_prefix]"
  exit 1
fi

if [[ ! -d "$GENE_LIST_DIR" ]]; then
  echo "Error: gene list directory not found: $GENE_LIST_DIR"
  exit 1
fi

TMP_CONFIG_DIR="$(mktemp -d)"
MANIFEST_FILE="$(mktemp)"
trap 'rm -rf "$TMP_CONFIG_DIR" "$MANIFEST_FILE"' EXIT

TODAY="$(date +%Y%m%d)"
OUTPUT_ROOT="results/enrichment_results"

create_temp_config() {
  local source_config="$1"
  local gene_list_path="$2"
  local run_name="$3"
  local temp_config="$TMP_CONFIG_DIR/$(basename "$source_config" .yaml)_$(basename "$gene_list_path" .csv).yaml"

  sed \
    -e 's|^gene_list_path:.*$|gene_list_path: "'"$gene_list_path"'"|' \
    -e 's|^run_name: ".*"$|run_name: "'"$run_name"'"|' \
    "$source_config" > "$temp_config"
  # configs without these lines (e.g. the external datasets'): add them
  grep -q '^gene_list_path:' "$temp_config" || printf '\ngene_list_path: "%s"\n' "$gene_list_path" >> "$temp_config"
  grep -q '^run_name:' "$temp_config" || printf 'run_name: "%s"\n' "$run_name" >> "$temp_config"

  printf '%s\n' "$temp_config"
}

run_config() {
  local base_config="$1"
  local scope_label="$2"
  local gene_list_path="$3"
  local gene_list_stem="$4"
  local run_name_base="$gene_list_stem"
  local temp_config
  local run_name

  if [[ -n "$RUN_NAME_PREFIX" ]]; then
    run_name_base="${RUN_NAME_PREFIX} ${gene_list_stem}"
  fi

  run_name="${run_name_base} ${scope_label} v2"   # "v2": not the folders of the V3 runs of the same day
  temp_config="$(create_temp_config "$base_config" "$gene_list_path" "$run_name")"

  echo "Running enrichment for config: $base_config"
  echo "Gene list path: $gene_list_path"
  echo "Run name: $run_name"
  echo "Using temporary config: $temp_config"

  mamba run -p /miridan-data/annaludmir/conda-envs/jupyter-scanpy_new \
    python -u "$PIPELINE_SCRIPT" "$temp_config"

  # Record every run dir the pipeline just created (name follows the pattern
  #   "{run_name}_threshold_{min_ges_score_threshold}_{YYYYMMDD}")
  # so build_batch_summary.py can find them at the end.
  shopt -s nullglob
  # any date from the job's start on: a run that starts after midnight is
  # named with the next day's date
  for d in "$OUTPUT_ROOT/${run_name}_threshold_"*_20[0-9][0-9][0-1][0-9][0-3][0-9]; do
    # (an if, not &&: a false test as the last command would end the job under set -e)
    if [[ -d "$d" && "${d##*_}" -ge "$TODAY" ]]; then
      printf '%s\n' "$d" >> "$MANIFEST_FILE"
    fi
  done
  shopt -u nullglob
}

# Recursive, sorted (subfolders included, e.g. final_genes_to_run_on/kim_et_al_2024/).
# index.csv files describe the lists (ai-adata-miner script 29); they aren't gene lists.
mapfile -t csv_files < <(find "$GENE_LIST_DIR" -type f -name '*.csv' ! -name 'index.csv' | sort)

if [[ ${#csv_files[@]} -eq 0 ]]; then
  echo "Error: no CSV files found under directory: $GENE_LIST_DIR"
  exit 1
fi

# Run names use the file name only ("<list> Cortex", as the heatmap scripts expect),
# so the same file name in two subfolders would give two runs of one name.
dups="$(for f in "${csv_files[@]}"; do basename "$f"; done | sort | uniq -d)"
if [[ -n "$dups" ]]; then
  echo "Error: the same gene list file name in more than one subfolder:"
  printf '%s\n' "$dups" | sed 's/^/  /'
  exit 1
fi

echo "Found ${#csv_files[@]} gene list CSV files under: $GENE_LIST_DIR"

for gene_list_path in "${csv_files[@]}"; do
  gene_list_filename="$(basename "$gene_list_path")"
  gene_list_stem="${gene_list_filename%.*}"

  echo
  echo "============================================================"
  echo "Processing gene list: $gene_list_filename"
  echo "============================================================"

  run_config "config_files/enrichment_cortex_config_v2.yaml" "Cortex" "$gene_list_path" "$gene_list_stem"
  run_config "config_files/enrichment_cortex_cell_phase_config_v2.yaml" "Cell Phase" "$gene_list_path" "$gene_list_stem"
  run_config "config_files/enrichment_all_layers_config_v2.yaml" "All Layers" "$gene_list_path" "$gene_list_stem"
  run_config "config_files/enrichment_all_layers_cell_phase_config_v2.yaml" "All Layers Cell Phase" "$gene_list_path" "$gene_list_stem"
done

echo
echo "Completed all enrichment runs for directory: $GENE_LIST_DIR"

# --- Batch summary CSV ----------------------------------------------------
if [[ -s "$MANIFEST_FILE" ]]; then
  input_dir_stem="$(basename "$GENE_LIST_DIR")"
  if [[ -n "$RUN_NAME_PREFIX" ]]; then
    suffix="${RUN_NAME_PREFIX// /_}_v2"
  else
    suffix="${input_dir_stem}_v2"
  fi
  SUMMARY_CSV="${OUTPUT_ROOT}/batch_summary_${TODAY}_${suffix}.csv"

  mapfile -t run_dirs < "$MANIFEST_FILE"
  echo
  echo "Building batch summary CSV → $SUMMARY_CSV"
  echo "  (${#run_dirs[@]} run dirs collected)"

  mamba run -p /miridan-data/annaludmir/conda-envs/jupyter-scanpy_new \
    python -u modules/build_batch_summary.py \
      --run-dirs "${run_dirs[@]}" \
      --output-csv "$SUMMARY_CSV"
else
  echo
  echo "[warn] No run dirs were recorded — skipping batch summary."
fi
