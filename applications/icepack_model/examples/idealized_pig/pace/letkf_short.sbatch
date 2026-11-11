#!/bin/bash
#SBATCH --job-name=PIG-LETKF-short
#SBATCH --account=gts-arobel3-atlas
#SBATCH --partition=cpu-small
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --ntasks-per-node=4
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --output=pig-letkf-short-%j.out

set -euo pipefail

# Submit from this example in the checkout to run. Never infer ICESEE from the
# retained ICESEE-Spack installation, which contains an older source tree.
source_root="${ICESEE_SOURCE_ROOT:-}"
if [[ -z "$source_root" ]]; then
  source_root="${SLURM_SUBMIT_DIR:?Submit from the PIG example directory}"
  while [[ "$source_root" != / && ! -f "$source_root/applications/icepack_model/examples/idealized_pig/pace/letkf_short.yaml" ]]; do
    source_root="$(dirname "$source_root")"
  done
fi
[[ -f "$source_root/applications/icepack_model/examples/idealized_pig/pace/letkf_short.yaml" ]] || {
  echo "Cannot find the LETKF checkout from SLURM_SUBMIT_DIR" >&2; exit 2;
}
export ICESEE_SOURCE_ROOT="$(cd "$source_root" && pwd -P)"
export ICESEE_SPACK_ROOT="${ICESEE_SPACK_ROOT:-$(dirname "$(dirname "$ICESEE_SOURCE_ROOT")")}" 
[[ -f "$ICESEE_SPACK_ROOT/scripts/activate.sh" ]] || {
  echo "Set ICESEE_SPACK_ROOT to the retained installed environment" >&2; exit 2;
}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONUNBUFFERED=1
source "$ICESEE_SOURCE_ROOT/applications/icepack_model/examples/idealized_pig/pace/resolve_environment.sh"

[[ "${SLURM_JOB_NUM_NODES:?}" == 1 && "${SLURM_NTASKS:?}" == 4 ]] || {
  echo "This checked short preset requires one node and four MPI ranks" >&2; exit 2;
}
params="$PIG_DIR/pace/letkf_short.yaml"
outdir="$PIG_DIR/pace_runs/letkf-short-${SLURM_JOB_ID:?}"
[[ ! -e "$outdir" && ! -L "$outdir" ]] || {
  echo "Preserving existing run directory: $outdir" >&2; exit 2;
}
mkdir -p "$outdir/imports"
ln -s "$ICESEE_SOURCE_ROOT" "$outdir/imports/ICESEE"
# The checkout is nested under another ICESEE directory on PACE. The alias
# makes every rank import this exact commit rather than the older parent.
export PYTHONPATH="$outdir/imports:$ICESEE_SOURCE_ROOT:${PYTHONPATH:-}"
python - <<'PY'
import pathlib, os, ICESEE
actual = pathlib.Path(ICESEE.__file__).resolve().parent
expected = pathlib.Path(os.environ['ICESEE_SOURCE_ROOT']).resolve()
if actual != expected:
    raise SystemExit(f'Wrong ICESEE import: {actual}, expected {expected}')
print(f'ICESEE import: {actual}')
PY

data_dir="$outdir/data"
[[ ! -e "$data_dir" && ! -L "$data_dir" ]] || {
  echo "Preserving existing output: $data_dir" >&2; exit 2;
}
cp -- "$params" "$outdir/params.yaml"
git -C "$ICESEE_SOURCE_ROOT" rev-parse HEAD > "$outdir/source-commit.txt"
git -C "$ICESEE_SOURCE_ROOT" status --short > "$outdir/source-status.txt"
sha256sum "$params" data/extended_beta1000yrs_compact_idx20000.h5 \
  data/PigFull2017GeomFull.exp data/OLS_Trend_plus_Resid_9b9.tif > "$outdir/input-hashes.txt"
python - <<'PY' > "$outdir/environment.txt"
import sys, ICESEE, firedrake, icepack, h5py
from mpi4py import MPI
print('python:', sys.executable)
print('ICESEE:', ICESEE.__file__)
print('firedrake:', firedrake.__file__)
print('icepack:', icepack.__file__)
print('parallel_hdf5:', h5py.get_config().mpi)
print('MPI:', MPI.Get_library_version())
PY

cmd=(srun --mpi=pmix --exact --exclusive --nodes=1 --ntasks=4
     --ntasks-per-node=4 --cpus-per-task=1 --hint=nomultithread
     --distribution=block:block --cpu-bind=cores
     "$PIG_DIR/pace/launch_rank.sh" "$PIG_DIR/run_da_icepack.py"
     --execution_mode=3 --force-params="$params" --data_path="$data_dir")
printf '%q ' "${cmd[@]}" > "$outdir/command.txt"
printf '\n' >> "$outdir/command.txt"
set +e
/usr/bin/time -v "${cmd[@]}" > "$outdir/stdout.log" 2> "$outdir/stderr.log"
status=$?
set -e
printf '%s\n' "$status" > "$outdir/exit-status"
echo "PIG LETKF exit=$status logs=$outdir data=$data_dir"
exit "$status"
