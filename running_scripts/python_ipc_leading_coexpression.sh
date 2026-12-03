#!/bin/bash
#SBATCH --mail-user=annaludmir@mail.tau.ac.il
#SBATCH --mail-type=END,FAIL
#SBATCH --job-name=ipc_coexpr
#SBATCH --mem=32G
#SBATCH --account=miridan-users_v2
#SBATCH --output=/miridan-data/annaludmir/jobs_output/%j.out
#SBATCH --error=/miridan-data/annaludmir/jobs_output/%j.err
#SBATCH --time=0-02:00:00
#SBATCH --partition=power-general-shared-pool
#SBATCH --qos=public

# Microcephaly: leading genes in Neuronal IPCs (cortex + all layers GSEA runs),
# split by co-expression with SOX2 vs NEUROD6 in cortex Neuronal IPCs (v3), the
# two gene lists saved to data/genes_for_analyses/, then compared by GSEA on the
# Neuronal IPC rankings of both runs. See modules/ipc_leading_coexpression.py.
# Outputs: results/additional_analyses/ipc_leading_coexpression/microcephaly_IPC/
#
#   sbatch running_scripts/python_ipc_leading_coexpression.sh
#   CELLS=all sbatch --export=ALL running_scripts/python_ipc_leading_coexpression.sh   # co-expression over all cortex cells

set -euo pipefail

module load mamba/mamba-1.5.8
cd /miridan-data/annaludmir/ndd_gene_modules

CELLS=${CELLS:-Neuronal IPC}
LABEL=microcephaly_IPC
[[ "$CELLS" == "all" ]] && LABEL=microcephaly_IPC_allcells

mamba run -p /miridan-data/annaludmir/conda-envs/jupyter-scanpy_new \
  python -u modules/ipc_leading_coexpression.py \
    --runs "results/enrichment_results/microcephaly_genes_cortex_threshold_0_20261115=Cortex" \
           "results/enrichment_results/microcephaly_genes_all_layers_threshold_0_20261115=All layers" \
    --h5ad data/Cortex_EMX1_louvain3_passedQC_PostM_rev1.h5ad \
    --anchors SOX2 NEUROD6 \
    --cells "$CELLS" \
    --chemistry v3 \
    --min-r 0.1 \
    --label "$LABEL"

rc=$?
echo "Python exit code: $rc"
exit $rc
