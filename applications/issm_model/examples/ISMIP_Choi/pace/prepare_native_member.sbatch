#!/bin/bash
#SBATCH --job-name=ISSM-native-prepare
#SBATCH --account=gts-arobel3-atlas
#SBATCH --partition=cpu-small
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --hint=nomultithread
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --output=issm-native-prepare-%j.out

set -euo pipefail
: "${ICESEE_SOURCE_RUN:?Set ICESEE_SOURCE_RUN to a completed ISSM bridge run directory}"
source_root="${ICESEE_SOURCE_ROOT:-${SLURM_SUBMIT_DIR:?}}"
while [[ "$source_root" != / && ! -f "$source_root/scripts/benchmarks/prepare_issm_native_member.py" ]]; do
  source_root="$(dirname "$source_root")"
done
[[ -f "$source_root/scripts/benchmarks/prepare_issm_native_member.py" ]] || exit 2
source_root="$(cd "$source_root" && pwd -P)"
spack_root="${ICESEE_SPACK_ROOT:-$(dirname "$(dirname "$source_root")")}" 
source "$spack_root/scripts/activate.sh"
export ICESEE_PRESERVE_ISSM_MPI_PATHS=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
outdir="$source_root/applications/issm_model/examples/ISMIP_Choi/pace_runs/prepared-${SLURM_JOB_ID}"
[[ ! -e "$outdir" && ! -L "$outdir" ]] || exit 2
python "$source_root/scripts/benchmarks/prepare_issm_native_member.py" \
  "$ICESEE_SOURCE_RUN" "$outdir" --member="${ICESEE_MEMBER_ID:-0}" \
  --step="${ICESEE_FORECAST_STEP:-2}" \
  --start-time="${ICESEE_START_TIME:-0.4}" --dt="${ICESEE_DT:-0.2}" \
  --horizon-steps="${ICESEE_HORIZON_STEPS:-1}"
