#!/bin/bash
#SBATCH --job-name=ISSM-LETKF-short
#SBATCH --account=gts-arobel3-atlas
#SBATCH --partition=cpu-small
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --hint=nomultithread
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --output=issm-letkf-short-%j.out

set -euo pipefail

source_root="${ICESEE_SOURCE_ROOT:-}"
if [[ -z "$source_root" ]]; then
  source_root="${SLURM_SUBMIT_DIR:?Submit from the ISSM example directory}"
  while [[ "$source_root" != / && ! -f "$source_root/applications/issm_model/examples/ISMIP_Choi/pace/letkf_short.yaml" ]]; do
    source_root="$(dirname "$source_root")"
  done
fi
[[ -f "$source_root/applications/issm_model/examples/ISMIP_Choi/pace/letkf_short.yaml" ]] || {
  echo "Cannot find the reviewed ISSM LETKF checkout" >&2; exit 2;
}
export ICESEE_SOURCE_ROOT="$(cd "$source_root" && pwd -P)"
export ICESEE_SPACK_ROOT="${ICESEE_SPACK_ROOT:-$(dirname "$(dirname "$ICESEE_SOURCE_ROOT")")}" 
[[ -f "$ICESEE_SPACK_ROOT/scripts/activate.sh" ]] || {
  echo "Set ICESEE_SPACK_ROOT to the retained installed environment" >&2; exit 2;
}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONUNBUFFERED=1
source "$ICESEE_SPACK_ROOT/scripts/activate.sh"
export ICESEE_PRESERVE_ISSM_MPI_PATHS=1
[[ -x "${ISSM_DIR:?}/bin/issm.exe" ]] || { echo "ISSM solver is unavailable" >&2; exit 2; }
command -v matlab >/dev/null || { echo "MATLAB bridge is unavailable" >&2; exit 2; }

example="$ICESEE_SOURCE_ROOT/applications/issm_model/examples/ISMIP_Choi"
outdir="$example/pace_runs/letkf-short-${SLURM_JOB_ID:?}"
[[ ! -e "$outdir" && ! -L "$outdir" ]] || {
  echo "Preserving existing run directory: $outdir" >&2; exit 2;
}
case_dir="$outdir/work/applications/issm_model/examples/ISMIP_Choi"
mkdir -p "$case_dir" "$outdir/imports"
ln -s "$ICESEE_SOURCE_ROOT" "$outdir/imports/ICESEE"
ln -s "$ICESEE_SOURCE_ROOT/applications/issm_model/issm_utils" \
  "$outdir/work/applications/issm_model/issm_utils"
cp -- "$example/run_da_issm.py" "$example/Domain.exp" \
  "$example/Mismip2.par" "$case_dir/"
cp -- "$example/pace/letkf_short.yaml" "$case_dir/params.yaml"
cp -a -- "$example/data" "$case_dir/data"
export PYTHONPATH="$outdir/imports:$ICESEE_SOURCE_ROOT:${PYTHONPATH:-}"
python - <<'PY'
import os, pathlib, ICESEE
actual = pathlib.Path(ICESEE.__file__).resolve().parent
expected = pathlib.Path(os.environ['ICESEE_SOURCE_ROOT']).resolve()
if actual != expected:
    raise SystemExit(f'Wrong ICESEE import: {actual}, expected {expected}')
print(f'ICESEE import: {actual}')
PY

git -C "$ICESEE_SOURCE_ROOT" rev-parse HEAD > "$outdir/source-commit.txt"
git -C "$ISSM_DIR" rev-parse HEAD > "$outdir/issm-source-commit.txt"
git -C "$ICESEE_SOURCE_ROOT" status --short > "$outdir/source-status.txt"
sha256sum "$case_dir/params.yaml" "$case_dir/Domain.exp" "$case_dir"/data/*.mat \
  > "$outdir/input-hashes.txt"
{
  echo "python=$(command -v python)"
  echo "matlab=$(command -v matlab)"
  echo "issm=$ISSM_DIR/bin/issm.exe"
  echo "mpi=$(command -v mpirun)"
  python - <<'PY'
import sys, scipy, h5py
from mpi4py import MPI
print('python_version=' + sys.version.replace('\n',' '))
print('scipy_version=' + scipy.__version__)
print('h5py_version=' + h5py.__version__)
print('mpi_library=' + MPI.Get_library_version().replace('\n',' '))
PY
  ldd "$ISSM_DIR/bin/issm.exe"
} > "$outdir/environment.txt"

cd "$case_dir"
data_dir="$case_dir/output"
[[ ! -e "$data_dir" && ! -L "$data_dir" ]] || {
  echo "Preserving existing output: $data_dir" >&2; exit 2;
}
cmd=(srun --mpi=pmix --exact --exclusive --nodes=1 --ntasks=1
     --cpus-per-task=4 --hint=nomultithread --cpu-bind=cores
     python "$ICESEE_SOURCE_ROOT/scripts/benchmarks/run_issm_forecast_scaling.py"
     --measure --sample-interval=0.1 --working-path="$case_dir"
     --output="$outdir/f0-measurement.json"
     --performance-json="$data_dir/performance.json"
     -- python run_da_issm.py --execution_mode=3
     --force-params="$case_dir/params.yaml" --data_path=output
     --example_name="$outdir/issm_example")
printf '%q ' "${cmd[@]}" > "$outdir/command.txt"
printf '\n' >> "$outdir/command.txt"
set +e
/usr/bin/time -v "${cmd[@]}" > "$outdir/stdout.log" 2> "$outdir/stderr.log"
status=$?
set -e
printf '%s\n' "$status" > "$outdir/exit-status"
echo "ISSM LETKF exit=$status logs=$outdir data=$data_dir"
exit "$status"
