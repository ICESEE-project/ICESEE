#!/bin/bash
#SBATCH --job-name=PIG-LETKF-resume
#SBATCH --account=gts-arobel3-atlas
#SBATCH --partition=cpu-small
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --ntasks-per-node=4
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --output=pig-letkf-resume-%j.out

set -euo pipefail

source_root="${ICESEE_SOURCE_ROOT:-}"
if [[ -z "$source_root" ]]; then
  source_root="${SLURM_SUBMIT_DIR:?Submit from the PIG example directory}"
  while [[ "$source_root" != / && ! -f "$source_root/applications/icepack_model/examples/idealized_pig/pace/letkf_short.yaml" ]]; do
    source_root="$(dirname "$source_root")"
  done
fi
[[ -f "$source_root/applications/icepack_model/examples/idealized_pig/pace/letkf_short.yaml" ]] || exit 2
export ICESEE_SOURCE_ROOT="$(cd "$source_root" && pwd -P)"
export ICESEE_SPACK_ROOT="${ICESEE_SPACK_ROOT:-$(dirname "$(dirname "$ICESEE_SOURCE_ROOT")")}" 
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONUNBUFFERED=1
source "$ICESEE_SOURCE_ROOT/applications/icepack_model/examples/idealized_pig/pace/resolve_environment.sh"

pig_dir="$ICESEE_SOURCE_ROOT/applications/icepack_model/examples/idealized_pig"
source_id="${ICESEE_RESUME_SOURCE_RUN:?Set the completed PIG LETKF source job ID}"
[[ "$source_id" =~ ^[0-9]+$ ]] || { echo "Source job ID must be numeric" >&2; exit 2; }
source_run="$pig_dir/pace_runs/letkf-short-$source_id"
[[ -f "$source_run/validation.json" && "$(cat "$source_run/exit-status")" == 0 ]] || {
  echo "The original run must complete and pass validation first" >&2; exit 2;
}
original_step="$source_run/data/_mode3_state_history/steps/checkpoint_00000001"
[[ -f "$original_step/manifest.json" ]] || {
  echo "The original run has no committed step-1 checkpoint" >&2; exit 2;
}
outdir="$pig_dir/pace_runs/letkf-resume-${SLURM_JOB_ID:?}"
[[ ! -e "$outdir" && ! -L "$outdir" ]] || {
  echo "Preserving existing resume directory: $outdir" >&2; exit 2;
}
mkdir -p "$outdir/imports" "$outdir/data"
ln -s "$ICESEE_SOURCE_ROOT" "$outdir/imports/ICESEE"
export PYTHONPATH="$outdir/imports:$ICESEE_SOURCE_ROOT:${PYTHONPATH:-}"
rsync -a --exclude='checkpoint_00000002' "$source_run/data/" "$outdir/data/"
cp -- "$source_run/params.yaml" "$outdir/params.yaml"
printf '%s\n' "$source_run" > "$outdir/source-run.txt"
git -C "$ICESEE_SOURCE_ROOT" rev-parse HEAD > "$outdir/source-commit.txt"
git -C "$ICESEE_SOURCE_ROOT" status --short > "$outdir/source-status.txt"
python - <<'PY'
import os, pathlib, ICESEE
actual = pathlib.Path(ICESEE.__file__).resolve().parent
expected = pathlib.Path(os.environ['ICESEE_SOURCE_ROOT']).resolve()
if actual != expected:
    raise SystemExit(f'Wrong ICESEE import: {actual}, expected {expected}')
PY

cd "$pig_dir"
cmd=(srun --mpi=pmix --exact --exclusive --nodes=1 --ntasks=4
     --ntasks-per-node=4 --cpus-per-task=1 --hint=nomultithread
     --distribution=block:block --cpu-bind=cores
     "$pig_dir/pace/launch_rank.sh" "$pig_dir/run_da_icepack.py"
     --execution_mode=3 --force-params="$outdir/params.yaml"
     --data_path="$outdir/data" --resume_from_checkpoint=true)
printf '%q ' "${cmd[@]}" > "$outdir/command.txt"
printf '\n' >> "$outdir/command.txt"
set +e
/usr/bin/time -v "${cmd[@]}" > "$outdir/stdout.log" 2> "$outdir/stderr.log"
status=$?
set -e
printf '%s\n' "$status" > "$outdir/exit-status"
echo "PIG LETKF resume exit=$status logs=$outdir"
exit "$status"
