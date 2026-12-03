#!/bin/bash
#SBATCH --mail-user=annaludmir@mail.tau.ac.il
#SBATCH --mail-type=END,FAIL
#SBATCH --job-name=go_terms
#SBATCH --mem=8G
#SBATCH --account=miridan-users_v2
#SBATCH --output=/miridan-data/annaludmir/jobs_output/%j.out
#SBATCH --error=/miridan-data/annaludmir/jobs_output/%j.err
#SBATCH --time=0-04:00:00
#SBATCH --partition=power-general-shared-pool
#SBATCH --qos=public

# GO / pathway enrichment (Enrichr ORA: GO BP / MF / CC 2021, KEGG, WikiPathways)
# of gene lists. See modules/go_terms_pipeline.py. Needs internet (Enrichr).
#
# Two modes:
#
#   1) the leading genes of each column x condition of a GSEA run:
#      sbatch running_scripts/python_go_terms.sh summary <GSEA_final_summary.csv> [column ...]
#      e.g. sbatch running_scripts/python_go_terms.sh summary \
#             results/enrichment_results/<run>/data/enrichment_results/GSEA/GSEA_final_summary.csv CellClass Region
#      -> results/GO_terms/<run>_GO_enrichment/<column_-_condition>/
#
#   2) gene list files (.txt one gene per line, or .csv with a 'gene' column) in a
#      folder, the ones whose file name matches a Python regex (searched anywhere in
#      the name; quote it):
#      sbatch running_scripts/python_go_terms.sh lists <folder> '<regex>' [label]
#      e.g. sbatch running_scripts/python_go_terms.sh lists data/genes_for_analyses '^ASD_.*neuroblasts'
#           sbatch running_scripts/python_go_terms.sh lists data/genes_for_analyses 'v2_and_v3\.txt$' asd_v2_v3
#      -> results/GO_terms/<label or folder name>_GO_enrichment/<list name>/
#
# Each list / condition folder: enrichr_results.csv, significant_hits_fdr_0.05.csv,
# leading_genes_used.csv; plus all_significant_hits_fdr_0.05.csv for all of them.
# Extra python options after the arguments are not supported here; edit ARGS below
# (e.g. --cutoff 0.1, --min-genes 3, --recursive).

set -euo pipefail

module load mamba/mamba-1.5.8
cd /miridan-data/annaludmir/ndd_gene_modules

usage() {
  echo "Usage:"
  echo "  sbatch running_scripts/python_go_terms.sh summary <GSEA_final_summary.csv> [column ...]"
  echo "  sbatch running_scripts/python_go_terms.sh lists <folder> '<regex>' [label]"
  exit 1
}

MODE="${1:-}"
case "$MODE" in
  summary)
    [[ $# -ge 2 ]] || usage
    ARGS=(--summary-csv "$2")
    if [[ $# -gt 2 ]]; then
      ARGS+=(--column-conditions "${@:3}")
    fi
    ;;
  lists)
    [[ $# -ge 3 ]] || usage
    ARGS=(--gene-list-dir "$2" --name-regex "$3")
    if [[ $# -gt 3 ]]; then
      ARGS+=(--label "$4")
    fi
    ;;
  *)
    usage
    ;;
esac

mamba run -p /miridan-data/annaludmir/conda-envs/jupyter-scanpy_new \
  python -u modules/go_terms_pipeline.py "${ARGS[@]}"

rc=$?
echo "Python exit code: $rc"
exit $rc
