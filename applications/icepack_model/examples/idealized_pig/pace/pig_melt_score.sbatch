#!/bin/bash
#SBATCH --job-name=PIG-score
#SBATCH --account=gts-arobel3-atlas
#SBATCH --partition=cpu-small
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=01:00:00
# Submit after the corresponding solver succeeds. Only the scorer reads truth.
set -euo pipefail
if [[ ( $# != 4 && $# != 5 ) || "$1" != /* || "$2" != /* || "$3" != /* ||
      ( "$4" != enkf && "$4" != letkf ) ||
      ( $# == 5 && ( "$4" != enkf || "$5" != --gate ) ) ]]; then
    echo "Usage: sbatch $0 /absolute/source /absolute/case /absolute/baseline enkf|letkf [--gate]" >&2
    exit 2
fi
export ICESEE_SOURCE_ROOT="$1"
export ICESEE_SPACK_ROOT="${ICESEE_SPACK_ROOT:-/storage/home/hcoda1/8/bkyanjo3/r-arobel3-0/ICESEE-Spack}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONUNBUFFERED=1
case_dir="$2"
baseline="$3"
algorithm="$4"
gate="${5:-}"
work="$case_dir/score-$algorithm-${SLURM_JOB_ID:?}"
mkdir -m 700 "$work"
ln -s "$ICESEE_SOURCE_ROOT" "$work/ICESEE"
source "$ICESEE_SOURCE_ROOT/applications/icepack_model/examples/idealized_pig/pace/resolve_environment.sh" || exit 1
set -euo pipefail
export PYTHONPATH="$work:$ICESEE_SOURCE_ROOT:${PYTHONPATH:-}"
output="$case_dir/scores-$algorithm.json"
check="$PIG_DIR/pace/check_pig_melt_scores.py"
python "$check" inputs "$ICESEE_SOURCE_ROOT" "$case_dir" "$algorithm"
args=(--candidate "$case_dir/$algorithm/full" --baseline "$baseline" --output "$output")
if [[ "$algorithm" == letkf ]]; then
    args+=(--paired-enkf "$case_dir/enkf/full")
fi
python "$PIG_DIR/pace/score_pig_melt_experiment.py" "${args[@]}"
if [[ "$gate" == --gate ]]; then
    python "$check" gate "$output"
fi
