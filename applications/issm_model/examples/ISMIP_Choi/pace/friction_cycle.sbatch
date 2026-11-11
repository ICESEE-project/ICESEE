#!/bin/bash
#SBATCH --job-name=ISSM-friction-cycle
#SBATCH --account=gts-arobel3-atlas
#SBATCH --partition=cpu-small
#SBATCH --nodes=1
#SBATCH --ntasks=2
#SBATCH --cpus-per-task=2
#SBATCH --hint=nomultithread
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --output=issm-friction-cycle-%j.out

set -euo pipefail
: "${ICESEE_PREPARED_RUN_0:?Set member-0 three-step preparation run}"
: "${ICESEE_PREPARED_RUN_1:?Set member-1 three-step preparation run}"
source_root="${ICESEE_SOURCE_ROOT:-${SLURM_SUBMIT_DIR:?}}"
while [[ "$source_root" != / && ! -f "$source_root/native/issm_worker/friction_cycle.py" ]]; do
  source_root="$(dirname "$source_root")"
done
[[ -f "$source_root/native/issm_worker/friction_cycle.py" ]] || exit 2
source_root="$(cd "$source_root" && pwd -P)"
spack_root="${ICESEE_SPACK_ROOT:-$(dirname "$(dirname "$source_root")")}" 
source "$spack_root/scripts/activate.sh"
export ICESEE_PRESERVE_ISSM_MPI_PATHS=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONPATH="$source_root${PYTHONPATH:+:$PYTHONPATH}"
python_bin="$(command -v python)"
srun_bin="$(command -v srun)"
outdir="$source_root/applications/issm_model/examples/ISMIP_Choi/pace_runs/friction-cycle-${SLURM_JOB_ID:?}"
[[ ! -e "$outdir" && ! -L "$outdir" ]] || exit 2
mkdir -p "$outdir"
git -C "$source_root" rev-parse HEAD > "$outdir/source-commit.txt"
git -C "$ISSM_DIR" rev-parse HEAD > "$outdir/issm-source-commit.txt"
bash "$source_root/native/issm_worker/build.sh" "$outdir/issm_worker" > "$outdir/build.log" 2>&1

# Keep the activated compiler/runtime libraries, but make MATLAB inaccessible
# to the controller and both compiled ISSM workers during the measured loop.
export PATH=/usr/bin:/bin
[[ -z "$(command -v matlab || true)" ]] || exit 2
extra=()
if [[ -n "${ICESEE_RESTART_AFTER_CYCLE:-}" ]]; then
  extra+=("--restart-after-cycle=$ICESEE_RESTART_AFTER_CYCLE")
fi
if [[ -n "${ICESEE_REFERENCE_CYCLE:-}" ]]; then
  extra+=("--reference-run=$ICESEE_REFERENCE_CYCLE")
fi
if [[ -n "${ICESEE_RESUME_MANIFEST:-}" ]]; then
  extra+=("--resume-manifest=$ICESEE_RESUME_MANIFEST")
fi
"$python_bin" "$source_root/scripts/benchmarks/run_issm_forecast_scaling.py" \
  --measure --sample-interval=0.02 --working-path="$outdir" \
  --output="$outdir/process-measurement.json" -- \
  "$python_bin" "$source_root/native/issm_worker/friction_cycle.py" \
  "$ICESEE_PREPARED_RUN_0/bundle" "$ICESEE_PREPARED_RUN_1/bundle" \
  "$outdir/cycle" --worker="$outdir/issm_worker" --srun="$srun_bin" \
  "${extra[@]}"
