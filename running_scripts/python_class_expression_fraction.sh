#!/bin/bash
#SBATCH --mail-user=annaludmir@mail.tau.ac.il
#SBATCH --mail-type=END,FAIL
#SBATCH --job-name=class_frac
#SBATCH --mem=200G
#SBATCH --cpus-per-task=4
#SBATCH --account=miridan-users_v2
#SBATCH --output=/miridan-data/annaludmir/jobs_output/%j.out
#SBATCH --error=/miridan-data/annaludmir/jobs_output/%j.err
#SBATCH --time=0-12:00:00
#SBATCH --partition=power-general-shared-pool
#SBATCH --qos=public
#SBATCH --exclude=compute-0-201

# Neuron vs Neuroblast, cortex V3: % of cells expressing every gene, raw and
# depth-matched, the leading genes of each gene list (Neuroblast only / Neuron
# only / both) highlighted and tested against detection-matched random genes.
# See modules/class_expression_fraction.py.
# Outputs: results/additional_analyses/class_expression_fraction/cortex_v3_<gene list>/
#
#   sbatch running_scripts/python_class_expression_fraction.sh

set -euo pipefail

module load mamba/mamba-1.5.8
cd /miridan-data/annaludmir/ndd_gene_modules
ENV=/miridan-data/annaludmir/conda-envs/jupyter-scanpy_new

# cortex V3: the Cortex runs of the folder script's summary, and the h5ad their GES used
SUMMARY="results/enrichment_results/batch_summary_20261224_final_genes_to_run_on.csv::Cortex"
H5AD="data/Cortex_EMX1_louvain3_passedQC_PostM_rev1.h5ad"
GENE_LISTS=(ASD_SFARI_syndromic autism_strong)

rc=0
for gl in "${GENE_LISTS[@]}"; do
  echo
  echo "################ $gl ################"
  mamba run -p "$ENV" python -u modules/class_expression_fraction.py \
    --batch-summary "$SUMMARY" --gene-list "$gl" --h5ad "$H5AD" \
    --label "cortex_v3_$gl" --title "Cortex (V3)" \
    --chemistry v3 || rc=1
    # --downsample-to 2000      # UMIs per cell for the depth-matched part (default: 10% quantile)
    # --n-label 10              # genes labelled in the scatters
done
echo "Exit code: $rc"
exit $rc
