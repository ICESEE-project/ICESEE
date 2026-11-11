#!/bin/bash
#SBATCH --job-name=LETKF-replay-prepare
#SBATCH --account=gts-arobel3-atlas
#SBATCH --partition=cpu-medium
#SBATCH --nodes=1
#SBATCH --ntasks=2
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --output=letkf-replay-prepare-%j.out

set -euo pipefail
: "${ICESEE_SCALING_CASE:?Set pig or issm}"
: "${ICESEE_SCALING_SOURCE_RUN:?Set an absolute, validated case run directory}"
[[ "$ICESEE_SCALING_CASE" == pig || "$ICESEE_SCALING_CASE" == issm ]] || exit 2
[[ "$ICESEE_SCALING_SOURCE_RUN" == /* ]] || exit 2
source_root="${ICESEE_SOURCE_ROOT:-${SLURM_SUBMIT_DIR:?}}"
while [[ "$source_root" != / && ! -f "$source_root/scripts/benchmarks/letkf_case_strong_scaling.py" ]]; do
  source_root="$(dirname "$source_root")"
done
[[ -f "$source_root/scripts/benchmarks/letkf_case_strong_scaling.py" ]] || exit 2
source_root="$(cd "$source_root" && pwd -P)"
spack_root="${ICESEE_SPACK_ROOT:-$(dirname "$(dirname "$source_root")")}" 
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONUNBUFFERED=1
source "$spack_root/scripts/activate.sh"
if [[ "$ICESEE_SCALING_CASE" == pig ]]; then
  case_root="$source_root/applications/icepack_model/examples/idealized_pig"
  [[ "${SLURM_NTASKS:?}" == 2 ]] || exit 2
else
  case_root="$source_root/applications/issm_model/examples/ISMIP_Choi"
  [[ "${SLURM_NTASKS:?}" == 1 ]] || exit 2
fi
outdir="$case_root/pace_runs/letkf-strong-prepare-${SLURM_JOB_ID:?}"
[[ ! -e "$outdir" && ! -L "$outdir" ]] || exit 2
mkdir -p "$outdir/imports"
ln -s "$source_root" "$outdir/imports/ICESEE"
export PYTHONPATH="$outdir/imports:$source_root${PYTHONPATH:+:$PYTHONPATH}"
git -C "$source_root" rev-parse HEAD > "$outdir/source-commit.txt"
git -C "$source_root" status --short > "$outdir/source-status.txt"
printf '%s\n' "$ICESEE_SCALING_SOURCE_RUN" > "$outdir/source-run.txt"
python - <<'PY' > "$outdir/environment.txt"
import sys, h5py, scipy
from mpi4py import MPI
print('python=' + sys.version.replace('\n', ' '))
print('h5py=' + h5py.__version__)
print('scipy=' + scipy.__version__)
print('mpi=' + MPI.Get_library_version().replace('\n', ' '))
PY
cmd=(srun --mpi=pmix --exact --exclusive --nodes=1 --ntasks="$SLURM_NTASKS"
     --cpus-per-task=1 --hint=nomultithread --cpu-bind=cores
     "$(command -v python)" "$source_root/scripts/benchmarks/letkf_case_strong_scaling.py"
     prepare --case "$ICESEE_SCALING_CASE" --source-run "$ICESEE_SCALING_SOURCE_RUN"
     --output "$outdir/replay")
printf '%q ' "${cmd[@]}" > "$outdir/command.txt"
printf '\n' >> "$outdir/command.txt"
set +e
/usr/bin/time -v "${cmd[@]}" > "$outdir/stdout.log" 2> "$outdir/stderr.log"
status=$?
set -e
printf '%s\n' "$status" > "$outdir/exit-status"
exit "$status"
