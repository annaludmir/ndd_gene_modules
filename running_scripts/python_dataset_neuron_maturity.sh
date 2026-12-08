#!/bin/bash
#SBATCH --mail-user=annaludmir@mail.tau.ac.il
#SBATCH --mail-type=END,FAIL
#SBATCH --job-name=ds_maturity
#SBATCH --mem=64G
#SBATCH --account=miridan-users_v2
#SBATCH --output=/miridan-data/annaludmir/jobs_output/%j.out
#SBATCH --error=/miridan-data/annaludmir/jobs_output/%j.err
#SBATCH --time=0-03:00:00
#SBATCH --partition=power-general-shared-pool
#SBATCH --qos=public

# NeuronMaturity (Immature / Intermediate / Mature, Braun et al. 2023 markers, as
# for the cortex and human_dev) for the processed external datasets: Wang et al.
# first trimester and 2nd+3rd trimesters, Lattke et al. first trimester.
# Their X is log1p-transformed, hence --x-log1p (scored on expm1(X); the score is
# per-cell and per-gene relative, so it holds for counts or normalised values). Writes <file>_neuron_maturity.h5ad
# next to each input; the datasets' GES configs (ges_score_cortex_config_*) read those.
# Excitatory / inhibitory, neuron groups, RG and astrocyte types come from the
# authors' labels, in the GES configs themselves (no annotation needed).
# See modules/neuron_type_annotation.py.
#
#   sbatch running_scripts/python_dataset_neuron_maturity.sh

set -euo pipefail

module load mamba/mamba-1.5.8
cd /miridan-data/annaludmir/ndd_gene_modules
ENV=/miridan-data/annaludmir/conda-envs/jupyter-scanpy_new
D=data/datasets/processed

# label -> "input  neuron column  neuron value"
declare -A FILES=(
  [wang_first_tri]="$D/wang_et_al_dataset_first_trimester_0610.h5ad Class Neuron"
  [wang_tri23]="$D/wang_et_al_dataset_23trimesters_0610.h5ad Class Neuron"
  [lattke_first_tri]="$D/lattke_et_al_first_tri_1110.h5ad cell_class NEU"
)

rc=0
for label in "${!FILES[@]}"; do
  read -r IN COL VAL <<< "${FILES[$label]}"
  OUT="${IN%.h5ad}_neuron_maturity.h5ad"
  echo "=== $label: $IN -> $OUT  (neurons: $COL == $VAL)"
  mamba run -p "$ENV" python -u modules/neuron_type_annotation.py \
    --h5ad-input "$IN" --h5ad-output "$OUT" \
    --sym-col feature_name \
    --cell-class-col "$COL" --neuron-class "$VAL" \
    --maturity-only --maturity-markers braun2023 --maturity-min-ratio 1.5 \
    --no-subtypes --x-log1p || { echo "[error] $label failed"; rc=1; }
done

echo "Exit code: $rc"
exit $rc
