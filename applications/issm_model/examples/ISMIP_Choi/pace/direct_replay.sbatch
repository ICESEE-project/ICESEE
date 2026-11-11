#!/bin/bash
#SBATCH --job-name=ISSM-direct-replay
#SBATCH --account=gts-arobel3-atlas
#SBATCH --partition=cpu-small
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --hint=nomultithread
#SBATCH --mem=8G
#SBATCH --time=00:20:00
#SBATCH --output=issm-direct-replay-%j.out

set -euo pipefail
: "${ICESEE_SOURCE_RUN:?Set ICESEE_SOURCE_RUN to a completed ISSM bridge run directory}"
source_root="${ICESEE_SOURCE_ROOT:-${SLURM_SUBMIT_DIR:?}}"
while [[ "$source_root" != / && ! -f "$source_root/scripts/benchmarks/replay_issm_native_input.py" ]]; do
  source_root="$(dirname "$source_root")"
done
[[ -f "$source_root/scripts/benchmarks/replay_issm_native_input.py" ]] || exit 2
source_root="$(cd "$source_root" && pwd -P)"
spack_root="${ICESEE_SPACK_ROOT:-$(dirname "$(dirname "$source_root")")}" 
source "$spack_root/scripts/activate.sh"
export ICESEE_PRESERVE_ISSM_MPI_PATHS=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
case_dir="$ICESEE_SOURCE_RUN/work/applications/issm_model/examples/ISMIP_Choi"
[[ "$(cat "$ICESEE_SOURCE_RUN/exit-status")" == 0 ]] || {
  echo "Source ISSM bridge did not complete" >&2; exit 2;
}
input_dir="$case_dir/native_execution/color_${ICESEE_MEMBER_ID:-0}"
output_dir="$source_root/applications/issm_model/examples/ISMIP_Choi/pace_runs/direct-replay-${SLURM_JOB_ID}"
mkdir -p "$output_dir"
python "$source_root/scripts/benchmarks/run_issm_forecast_scaling.py" \
  --measure --sample-interval=0.05 --working-path="$output_dir" \
  --output="$output_dir/process-measurement.json" -- \
  python "$source_root/scripts/benchmarks/replay_issm_native_input.py" \
  "$input_dir" "$output_dir/solver" --solver "$ISSM_DIR/bin/issm.exe" --ranks=1
