#!/bin/bash
#SBATCH --job-name=ISSM-native-direct
#SBATCH --account=gts-arobel3-atlas
#SBATCH --partition=cpu-small
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --hint=nomultithread
#SBATCH --mem=8G
#SBATCH --time=00:20:00
#SBATCH --output=issm-native-direct-%j.out

set -euo pipefail
: "${ICESEE_PREPARED_RUN:?Set ICESEE_PREPARED_RUN to a completed prepare-only run directory}"
source_root="${ICESEE_SOURCE_ROOT:-${SLURM_SUBMIT_DIR:?}}"
while [[ "$source_root" != / && ! -f "$source_root/scripts/benchmarks/replay_issm_native_input.py" ]]; do
  source_root="$(dirname "$source_root")"
done
[[ -f "$source_root/scripts/benchmarks/replay_issm_native_input.py" ]] || exit 2
source_root="$(cd "$source_root" && pwd -P)"
spack_root="${ICESEE_SPACK_ROOT:-$(dirname "$(dirname "$source_root")")}" 
source "$spack_root/scripts/activate.sh"
python_bin="$(command -v python)"
srun_bin="$(command -v srun)"
solver="${ISSM_DIR:?}/bin/issm.exe"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
# This job has no MATLAB server. Remove its executable from PATH before the
# compiled interval and have the controller reject an accidentally exposed one.
export PATH=/usr/bin:/bin
bundle="$ICESEE_PREPARED_RUN/bundle/color_${ICESEE_MEMBER_ID:-0}"
[[ -f "$ICESEE_PREPARED_RUN/bundle/manifest.json" ]] || exit 2
outdir="$source_root/applications/issm_model/examples/ISMIP_Choi/pace_runs/native-direct-${SLURM_JOB_ID}"
[[ ! -e "$outdir" && ! -L "$outdir" ]] || exit 2
mkdir -p "$outdir"
"$python_bin" "$source_root/scripts/benchmarks/run_issm_forecast_scaling.py" \
  --measure --sample-interval=0.02 --working-path="$outdir" \
  --output="$outdir/process-measurement.json" -- \
  "$python_bin" "$source_root/scripts/benchmarks/replay_issm_native_input.py" \
  "$bundle" "$outdir/solver" --solver="$solver" --ranks=1 \
  --launcher="$srun_bin" --require-no-matlab
