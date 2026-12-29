#!/bin/bash
#SBATCH --job-name=PIG-melt
#SBATCH --account=gts-arobel3-atlas
#SBATCH --partition=cpu-small
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --ntasks-per-node=16
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --mem=100G
#SBATCH --time=24:00:00
# For smoke use sbatch --ntasks=4 --ntasks-per-node=4 --mem=32G --time=01:00:00
set -euo pipefail
[[ ( $# == 3 || $# == 4 ) && "$1" == /* && "$2" == /* &&
   ( "$3" == enkf || "$3" == letkf || "$3" == open ) && ( $# == 3 || "$4" == resume ) ]] || {
  echo "Usage: sbatch $0 /absolute/source /absolute/case enkf|letkf|open [resume]" >&2
  exit 2
}
[[ "${SLURM_CPUS_PER_TASK:?}" == 1 ]] || exit 2
nodes=${SLURM_JOB_NUM_NODES:?}
(( nodes > 0 && ${SLURM_NTASKS:?} > 0 && SLURM_NTASKS % nodes == 0 )) || exit 2
per_node=$((SLURM_NTASKS / nodes))
export ICESEE_SOURCE_ROOT="$1"
case_dir="$2"
algorithm="$3"
root="$case_dir/$algorithm/full"
log="$root/logs-${SLURM_JOB_ID:?}"
lock="$root/.launch-lock"
mkdir "$lock"
trap 'rmdir "$lock"' EXIT
mkdir -m 700 "$log"
mkdir "$log/imports"
ln -s "$ICESEE_SOURCE_ROOT" "$log/imports/ICESEE"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONUNBUFFERED=1
source "$ICESEE_SOURCE_ROOT/applications/icepack_model/examples/idealized_pig/pace/resolve_environment.sh" || exit 1
# Activation restores shell options from a subshell, which may clear errexit.
set -euo pipefail
export PYTHONPATH="$log/imports:$ICESEE_SOURCE_ROOT:${PYTHONPATH:-}"
args=(--source "$ICESEE_SOURCE_ROOT" --case "$case_dir" --preflight "$algorithm" --log "$log" --ranks "${SLURM_NTASKS:?}")
if [[ "${4:-}" == resume ]]; then args+=(--resume); fi
python "$PIG_DIR/pace/prepare_pig_melt_experiment.py" "${args[@]}"
cd "$root/idealized_pig"
cmd=(srun --mpi=pmix --exact --exclusive --nodes="$nodes" --ntasks="$SLURM_NTASKS"
     --ntasks-per-node="$per_node" --cpus-per-task=1 --hint=nomultithread
     --distribution=block:block --cpu-bind=cores "$PIG_DIR/pace/launch_rank.sh"
     "$PIG_DIR/run_da_icepack.py" --execution_mode=3 --force-params="$log/params.run.yaml")
printf '%q ' "${cmd[@]}" > "$log/command.txt"
status=0
/usr/bin/time -v "${cmd[@]}" > "$log/stdout.log" 2> "$log/stderr.log" || status=$?
printf '%s\n' "$status" > "$log/exit-status"
exit "$status"
