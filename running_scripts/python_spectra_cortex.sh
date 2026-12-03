#!/bin/bash
#SBATCH --mail-user=annaludmir@mail.tau.ac.il
#SBATCH --mail-type=END,FAIL
#SBATCH --job-name=spectra_cortex
#SBATCH --mem=64G
#SBATCH --cpus-per-task=16
#SBATCH --account=miridan-users_v2
#SBATCH --output=/miridan-data/annaludmir/jobs_output/%j.out
#SBATCH --error=/miridan-data/annaludmir/jobs_output/%j.err
#SBATCH --time=1-00:00:00
#SBATCH --partition=power-general-shared-pool
#SBATCH --qos=public

# Spectra gene programmes on the cortex (one chemistry), with the prior in
# config_files/spectra_cortex_prior.json (Tirosh G1/S/G2M, Neftel, cytograph-shoji
# cell-type markers, the lab marker list, cell-type marker panels, 15 GO terms),
# then every cortex cell scored and one UMAP per factor.
# See modules/spectra_cortex.py.
# Outputs: results/additional_analyses/spectra_cortex/<label>/
#
#   sbatch running_scripts/python_spectra_cortex.sh                          # v3
#   sbatch --export=ALL,CHEMISTRY=v2 running_scripts/python_spectra_cortex.sh
#   STEPS="project check plot" ...   redo projection / checks / plots without refitting
#   STEPS="check plot" ...     add the technical check (donor / sex / age / UMIs) to a finished
#                              run (a run projected before the check existed: total UMIs are
#                              read from the h5ad again, ~10 min)
#   TEST=true ...              300 epochs, small subsample (minutes)
#
# Needs scSpectra in the env (the ai-adata-miner Spectra runs used the same env):
#   mamba run -p /miridan-data/annaludmir/conda-envs/jupyter-scanpy_new pip install scSpectra "setuptools<81"

set -euo pipefail

module load mamba/mamba-1.5.8
cd /miridan-data/annaludmir/ndd_gene_modules
ENV=/miridan-data/annaludmir/conda-envs/jupyter-scanpy_new

CHEMISTRY=${CHEMISTRY:-v3}
STEPS=${STEPS:-fit project check plot}
TEST=${TEST:-false}

if ! mamba run -p "$ENV" python -c "import Spectra" 2>/dev/null; then
  echo "ERROR: scSpectra not importable in $ENV -- install it:"
  echo "  mamba run -p $ENV pip install scSpectra \"setuptools<81\""
  exit 1
fi

ARGS=(
  # the cortex file of python_gene_boxplots_umaps.sh; its own obsm X_umap is the UMAP
  --h5ad data/Cortex_EMX1_louvain3_passedQC_PostM_rev1.h5ad
  --prior config_files/spectra_cortex_prior.json
  --chemistry "$CHEMISTRY"
  --steps $STEPS
  --per-class 2500 --max-cells 25000           # Spectra subsample (as in ai-adata-miner)
  --n-free 5                                   # global factors with no prior
)
if [[ "$TEST" == "true" ]]; then
  ARGS+=(--epochs 300 --per-class 500 --max-cells 3000 --label "cortex_${CHEMISTRY}_test")
else
  ARGS+=(--label "cortex_${CHEMISTRY}")
fi

mamba run -p "$ENV" python -u modules/spectra_cortex.py "${ARGS[@]}"

rc=$?
echo "Python exit code: $rc"
exit $rc
