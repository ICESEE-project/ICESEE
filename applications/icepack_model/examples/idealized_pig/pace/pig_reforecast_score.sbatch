#!/bin/bash
#SBATCH --job-name=PIG-reforecast-score
#SBATCH --account=gts-arobel3-atlas
#SBATCH --partition=cpu-small
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=01:00:00
set -euo pipefail
export ICESEE_SOURCE_ROOT="${1:?PIG checkout}"
export ICESEE_SPACK_ROOT="${ICESEE_SPACK_ROOT:-/storage/home/hcoda1/8/bkyanjo3/r-arobel3-0/ICESEE-Spack}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONUNBUFFERED=1
case_dir="${2:?child case}"
baseline="${3:?paired reference}"
work="$case_dir/score-${SLURM_JOB_ID:?}"
mkdir -m 700 "$work"
ln -s "$ICESEE_SOURCE_ROOT" "$work/ICESEE"
source "$ICESEE_SOURCE_ROOT/applications/icepack_model/examples/idealized_pig/pace/resolve_environment.sh" || exit 1
set -euo pipefail
export PYTHONPATH="$work:$ICESEE_SOURCE_ROOT:${PYTHONPATH:-}"
python "$PIG_DIR/pace/check_pig_melt_scores.py" inputs "$ICESEE_SOURCE_ROOT" "$case_dir" letkf
python "$PIG_DIR/pace/score_pig_reforecast.py" --case "$case_dir" --baseline "$baseline" --output "$case_dir/scores.json"
