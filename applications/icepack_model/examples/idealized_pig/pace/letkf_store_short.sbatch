#!/bin/bash
#SBATCH --job-name=PIG-LETKF-store
#SBATCH --account=gts-arobel3-atlas
#SBATCH --partition=cpu-small
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --ntasks-per-node=4
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --output=pig-letkf-store-%j.out

set -euo pipefail
source_root="${ICESEE_SOURCE_ROOT:-${SLURM_SUBMIT_DIR:?}}"
while [[ "$source_root" != / && ! -f "$source_root/applications/icepack_model/examples/idealized_pig/pace/letkf_short.yaml" ]]; do
  source_root="$(dirname "$source_root")"
done
[[ -f "$source_root/applications/icepack_model/examples/idealized_pig/pace/letkf_short.yaml" ]] || exit 2
export ICESEE_SOURCE_ROOT="$(cd "$source_root" && pwd -P)"
export ICESEE_SPACK_ROOT="${ICESEE_SPACK_ROOT:-$(dirname "$(dirname "$ICESEE_SOURCE_ROOT")")}" 
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONUNBUFFERED=1
source "$ICESEE_SOURCE_ROOT/applications/icepack_model/examples/idealized_pig/pace/resolve_environment.sh"
[[ "${SLURM_JOB_NUM_NODES:?}" == 1 && "${SLURM_NTASKS:?}" == 4 ]] || exit 2

pig_dir="$ICESEE_SOURCE_ROOT/applications/icepack_model/examples/idealized_pig"
cd "$pig_dir"
outdir="$pig_dir/pace_runs/letkf-store-short-${SLURM_JOB_ID:?}"
[[ ! -e "$outdir" && ! -L "$outdir" ]] || exit 2
mkdir -p "$outdir/imports"
ln -s "$ICESEE_SOURCE_ROOT" "$outdir/imports/ICESEE"
export PYTHONPATH="$outdir/imports:$ICESEE_SOURCE_ROOT:${PYTHONPATH:-}"
python - <<'PY'
import os, pathlib, ICESEE
if pathlib.Path(ICESEE.__file__).resolve().parent != pathlib.Path(os.environ['ICESEE_SOURCE_ROOT']).resolve():
    raise SystemExit('wrong ICESEE checkout imported')
PY
export ICESEE_SHORT_OUTDIR="$outdir"
python - <<'PY'
import os, pathlib, yaml
root = pathlib.Path(os.environ['ICESEE_SOURCE_ROOT'])
out = pathlib.Path(os.environ['ICESEE_SHORT_OUTDIR'])
source = root / 'applications/icepack_model/examples/idealized_pig/pace/letkf_short.yaml'
config = yaml.safe_load(source.read_text())
settings = config['enkf-parameters']
settings.update(filter_type='LETKF', use_member_streaming=True,
                use_store_streaming_analysis=True,
                member_store_backend='hdf5_member_major', member_store_root='')
(out / 'params.yaml').write_text(yaml.safe_dump(config, sort_keys=False))
PY
git -C "$ICESEE_SOURCE_ROOT" rev-parse HEAD > "$outdir/source-commit.txt"
git -C "$ICESEE_SOURCE_ROOT" status --short > "$outdir/source-status.txt"
sha256sum "$outdir/params.yaml" data/extended_beta1000yrs_compact_idx20000.h5 \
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
     "$pig_dir/pace/launch_rank.sh" "$pig_dir/run_da_icepack.py"
     --execution_mode=3 --force-params="$outdir/params.yaml"
     --data_path="$outdir/data")
printf '%q ' "${cmd[@]}" > "$outdir/command.txt"
printf '\n' >> "$outdir/command.txt"
set +e
/usr/bin/time -v "${cmd[@]}" > "$outdir/stdout.log" 2> "$outdir/stderr.log"
status=$?
set -e
printf '%s\n' "$status" > "$outdir/exit-status"
if [[ "$status" == 0 ]]; then
  python "$pig_dir/pace/validate_letkf_store_short.py" "$outdir" > "$outdir/validation.json"
fi
exit "$status"
