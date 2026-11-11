#!/bin/bash
#SBATCH --job-name=ISSM-worker-probe
#SBATCH --account=gts-arobel3-atlas
#SBATCH --partition=cpu-small
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --hint=nomultithread
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=issm-worker-probe-%j.out

set -euo pipefail
: "${ICESEE_PREPARED_RUN:?Set the passing F1 prepare-only run directory}"
: "${ICESEE_DIRECT_RUN:?Set the matching F1 direct run directory}"
source_root="${ICESEE_SOURCE_ROOT:-${SLURM_SUBMIT_DIR:?}}"
while [[ "$source_root" != / && ! -f "$source_root/native/issm_worker/build.sh" ]]; do
  source_root="$(dirname "$source_root")"
done
[[ -f "$source_root/native/issm_worker/build.sh" ]] || exit 2
source_root="$(cd "$source_root" && pwd -P)"
spack_root="${ICESEE_SPACK_ROOT:-$(dirname "$(dirname "$source_root")")}" 
source "$spack_root/scripts/activate.sh"
export ICESEE_PRESERVE_ISSM_MPI_PATHS=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python_bin="$(command -v python)"
srun_bin="$(command -v srun)"
name="color_${ICESEE_MEMBER_ID:-0}"
bundle="$ICESEE_PREPARED_RUN/bundle/$name"
reference="$ICESEE_DIRECT_RUN/solver/$name.outbin"
[[ -f "$bundle/$name.bin" && -f "$bundle/$name.toolkits" && -f "$reference" ]] || exit 2
outdir="$source_root/applications/issm_model/examples/ISMIP_Choi/pace_runs/worker-probe-${SLURM_JOB_ID:?}"
[[ ! -e "$outdir" && ! -L "$outdir" ]] || exit 2
mkdir -p "$outdir/solver"
git -C "$source_root" rev-parse HEAD > "$outdir/source-commit.txt"
git -C "$ISSM_DIR" rev-parse HEAD > "$outdir/issm-source-commit.txt"
bash "$source_root/native/issm_worker/build.sh" "$outdir/issm_worker" \
  > "$outdir/build.log" 2>&1
cp -- "$bundle/$name.bin" "$bundle/$name.toolkits" "$outdir/solver/"
export ICESEE_WORKER_BUNDLE="$bundle" ICESEE_WORKER_SOLVER="$outdir/solver"
"$python_bin" - <<'PY'
import hashlib, json, os
from pathlib import Path
bundle = Path(os.environ['ICESEE_WORKER_BUNDLE'])
target = Path(os.environ['ICESEE_WORKER_SOLVER'])
manifest = json.loads((bundle.parent / 'manifest.json').read_text())
for filename, record in manifest['native_files'].items():
    digest = hashlib.sha256((target / filename).read_bytes()).hexdigest()
    if digest != record['sha256']:
        raise SystemExit(f'native worker input hash mismatch: {filename}')
times = manifest['physical_time_years']
commands = [
    command
    for n in range(1, times.get('horizon_steps', 1))
    for command in (
        f"ADVANCE {times['start'] + n * times['step']:.17g}",
        f"EXPORT {target.parent / ('state_' + str(n))}",
        f"IMPORT_IDENTICAL {target.parent / ('state_' + str(n))}",
    )
]
commands += ['ADVANCE_FINAL',
             f"EXPORT {target.parent / ('state_' + str(times.get('horizon_steps', 1)))}",
             'STOP']
(target.parent / 'commands.txt').write_text('\n'.join(commands) + '\n')
PY

# The controller is absent during this interval. The worker receives only
# versioned commands over stdin; all model state stays in one compiled process.
export PATH=/usr/bin:/bin
[[ -z "$(command -v matlab || true)" ]] || exit 2
"$srun_bin" --mpi=pmix --exact --ntasks=1 \
  --cpus-per-task=1 --cpu-bind=cores \
  "$outdir/issm_worker" TransientSolution "$outdir/solver" "$name" \
  < "$outdir/commands.txt" > "$outdir/worker.stdout.log" 2> "$outdir/worker.stderr.log"
grep -q 'ICESEE_ISSM_WORKER 1 READY' "$outdir/worker.stdout.log"
grep -q 'ICESEE_ISSM_WORKER 1 ADVANCED' "$outdir/worker.stdout.log"
cmp -- "$outdir/solver/$name.outbin" "$reference"
sha256sum "$outdir/solver/$name.outbin" "$reference" > "$outdir/parity-hashes.txt"
export ICESEE_WORKER_SOURCE_ROOT="$source_root" ICESEE_WORKER_OUTDIR="$outdir"
"$python_bin" - <<'PY'
import json, os, pathlib, sys
sys.path.insert(0, os.environ['ICESEE_WORKER_SOURCE_ROOT'])
from native.issm_worker.read_owned_fields import validate
outdir = pathlib.Path(os.environ['ICESEE_WORKER_OUTDIR'])
bundle = pathlib.Path(os.environ['ICESEE_WORKER_BUNDLE'])
times = json.loads((bundle.parent / 'manifest.json').read_text())['physical_time_years']
reports = []
for n in range(1, times.get('horizon_steps', 1) + 1):
    reports.append(validate(
        outdir / f'state_{n}',
        expected_time=times['start'] + n * times['step'],
    ))
(outdir / 'owned-fields-validation.json').write_text(
    json.dumps(reports, indent=2, sort_keys=True) + '\n'
)
print(f'validated {len(reports)} native owned-field exports')
PY
echo "Persistent worker output matched the direct compiled solver: $outdir"
