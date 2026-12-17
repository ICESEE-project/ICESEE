#!/bin/bash
#SBATCH --job-name=PIG-LETKF-compare
#SBATCH --account=gts-arobel3-atlas
#SBATCH --partition=cpu-small
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --ntasks-per-node=8
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --output=pig-letkf-comparison-%j.out

# Usage: sbatch [--time=...] this-file /absolute/case-dir pilot|full
# The pilot is a separate, short generated-data control check. For a full job,
# adjust walltime explicitly after examining the pilot and available allocation.
set -euo pipefail
[[ $# == 2 && "$1" == /* && ( "$2" == pilot || "$2" == full ) ]] || {
  echo "Usage: sbatch $0 /absolute/case-dir pilot|full" >&2; exit 2;
}
case_root="$1"
variant="$2"
variant_root="$case_root/$variant"
params="$variant_root/params.yaml"
work="$variant_root/idealized_pig"
[[ -f "$params" && -d "$work/data" ]] || {
  echo "Missing prepared case" >&2; exit 2;
}
lock="$variant_root/.launch-lock"
mkdir "$lock" || { echo "Case is already locked: $lock" >&2; exit 2; }
trap 'rmdir "$lock" 2>/dev/null || true' EXIT
[[ ! -e "$variant_root/output" && ! -L "$variant_root/output" ]] || {
  echo "Preserving existing output: $variant_root/output" >&2; exit 2;
}
[[ "${SLURM_JOB_NUM_NODES:?}" == 1 && "${SLURM_NTASKS:?}" == 8 ]] || {
  echo "Expected one node and eight MPI ranks" >&2; exit 2;
}
: "${ICESEE_SOURCE_ROOT:?Set ICESEE_SOURCE_ROOT to the source checkout}"
: "${ICESEE_SPACK_ROOT:?Set ICESEE_SPACK_ROOT to the installed dependencies}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONUNBUFFERED=1
source "$ICESEE_SOURCE_ROOT/applications/icepack_model/examples/idealized_pig/pace/resolve_environment.sh"
log="$variant_root/logs-${SLURM_JOB_ID:?}"
mkdir "$log"
mkdir "$log/imports"
ln -s "$ICESEE_SOURCE_ROOT" "$log/imports/ICESEE"
export PYTHONPATH="$log/imports:$ICESEE_SOURCE_ROOT:${PYTHONPATH:-}"
python - <<'PY' > "$log/environment.txt"
import pathlib, os, sys, ICESEE, firedrake, icepack, h5py
from mpi4py import MPI
assert pathlib.Path(ICESEE.__file__).resolve().parent == pathlib.Path(os.environ['ICESEE_SOURCE_ROOT']).resolve()
print('python:', sys.executable, '\nICESEE:', ICESEE.__file__, '\nfiredrake:', firedrake.__file__, '\nicepack:', icepack.__file__, '\nparallel_hdf5:', h5py.get_config().mpi, '\nMPI:', MPI.Get_library_version())
PY
git -C "$ICESEE_SOURCE_ROOT" rev-parse HEAD > "$log/source-commit.txt"
git -C "$ICESEE_SOURCE_ROOT" status --short > "$log/source-status.txt"
cp "$params" "$log/params.yaml"
cp "$case_root/input-provenance.json" "$log/input-provenance.json"
# resolve_environment.sh changes to the source example directory. Restore the
# isolated idealized_pig directory so mode-3 dispatch and the baseline's
# relative data/ paths select the intended application and matched files.
cd "$work"
cmd=(srun --mpi=pmix --exact --exclusive --nodes=1 --ntasks=8
     --ntasks-per-node=8 --cpus-per-task=1 --hint=nomultithread
     --distribution=block:block --cpu-bind=cores
     "$PIG_DIR/pace/launch_rank.sh" "$PIG_DIR/run_da_icepack.py"
     --execution_mode=3 --force-params="$params")
printf '%q ' "${cmd[@]}" > "$log/command.txt"
printf '\n' >> "$log/command.txt"
set +e
/usr/bin/time -v "${cmd[@]}" > "$log/stdout.log" 2> "$log/stderr.log"
status=$?
set -e
printf '%s\n' "$status" > "$log/exit-status"
echo "PIG LETKF $variant exit=$status; logs=$log output=$variant_root/output"
exit "$status"
