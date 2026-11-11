#!/bin/bash
#SBATCH --job-name=ISSM-worker-restart
#SBATCH --account=gts-arobel3-atlas
#SBATCH --partition=cpu-small
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --hint=nomultithread
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=issm-worker-restart-%j.out

set -euo pipefail
: "${ICESEE_PREPARED_RUN:?Set a completed three-step member-0 preparation run}"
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
export PYTHONPATH="$source_root${PYTHONPATH:+:$PYTHONPATH}"
python_bin="$(command -v python)"
srun_bin="$(command -v srun)"
outdir="$source_root/applications/issm_model/examples/ISMIP_Choi/pace_runs/worker-restart-${SLURM_JOB_ID:?}"
[[ ! -e "$outdir" && ! -L "$outdir" ]] || exit 2
mkdir -p "$outdir" "$outdir/durable"
git -C "$source_root" rev-parse HEAD > "$outdir/source-commit.txt"
git -C "$ISSM_DIR" rev-parse HEAD > "$outdir/issm-source-commit.txt"
bash "$source_root/native/issm_worker/build.sh" "$outdir/issm_worker" > "$outdir/build.log" 2>&1
bundle="$ICESEE_PREPARED_RUN/bundle/color_0"
for stage in first restored uninterrupted; do
  mkdir -p "$outdir/$stage"
  cp -- "$bundle/color_0.bin" "$bundle/color_0.toolkits" "$outdir/$stage/"
done

export PATH=/usr/bin:/bin
[[ -z "$(command -v matlab || true)" ]] || exit 2
cat > "$outdir/first.commands" <<EOF
ADVANCE 0.6
EXPORT $outdir/first_state
CHECKPOINT $outdir/durable/model.ckpt
STOP
EOF
"$srun_bin" --mpi=pmix --exact --ntasks=1 --cpus-per-task=1 \
  "$outdir/issm_worker" TransientSolution "$outdir/first" color_0 \
  < "$outdir/first.commands" > "$outdir/first.stdout.log" 2> "$outdir/first.stderr.log"
grep -q 'ICESEE_ISSM_WORKER 1 CHECKPOINTED' "$outdir/first.stdout.log"

# Publish the checksum manifest after the native checkpoint file has closed.
export ICESEE_RESTART_OUTDIR="$outdir" ICESEE_RESTART_BUNDLE="$ICESEE_PREPARED_RUN/bundle"
"$python_bin" - <<'PY'
import hashlib, json, os
from pathlib import Path
root = Path(os.environ['ICESEE_RESTART_OUTDIR'])
checkpoint = root / 'durable/model.ckpt'
bundle = Path(os.environ['ICESEE_RESTART_BUNDLE']) / 'manifest.json'
if not checkpoint.is_file() or checkpoint.stat().st_size == 0:
    raise SystemExit('native checkpoint is missing or empty')
payload = {'format': 'icesee-issm-native-checkpoint-probe-v1',
           'physical_time_years': 0.6,
           'checkpoint_bytes': checkpoint.stat().st_size,
           'checkpoint_sha256': hashlib.sha256(checkpoint.read_bytes()).hexdigest(),
           'prepared_bundle_sha256': hashlib.sha256(bundle.read_bytes()).hexdigest(),
           'worker_sha256': hashlib.sha256((root / 'issm_worker').read_bytes()).hexdigest()}
temporary = root / 'durable/manifest.json.part'
temporary.write_text(json.dumps(payload, indent=2, sort_keys=True) + '\n')
os.replace(temporary, root / 'durable/manifest.json')
print(json.dumps(payload, sort_keys=True))
PY

# The first worker and its mutable solver directory are discarded. A new
# process starts from immutable inputs plus the published full-model snapshot.
rm -rf -- "$outdir/first"
cat > "$outdir/restored.commands" <<EOF
EXPORT $outdir/restored_state
ADVANCE 0.8
EXPORT $outdir/restored_state_2
ADVANCE_FINAL
EXPORT $outdir/restored_state_3
STOP
EOF
ICESEE_ISSM_WORKER_RESTART="$outdir/durable/model.ckpt" \
  "$srun_bin" --mpi=pmix --exact --ntasks=1 --cpus-per-task=1 \
  "$outdir/issm_worker" TransientSolution "$outdir/restored" color_0 \
  < "$outdir/restored.commands" > "$outdir/restored.stdout.log" 2> "$outdir/restored.stderr.log"
grep -q 'ICESEE_ISSM_WORKER 1 RESTORED' "$outdir/restored.stdout.log"

cat > "$outdir/uninterrupted.commands" <<EOF
ADVANCE 0.6
ADVANCE 0.8
ADVANCE_FINAL
EXPORT $outdir/uninterrupted_state_3
STOP
EOF
"$srun_bin" --mpi=pmix --exact --ntasks=1 --cpus-per-task=1 \
  "$outdir/issm_worker" TransientSolution "$outdir/uninterrupted" color_0 \
  < "$outdir/uninterrupted.commands" > "$outdir/uninterrupted.stdout.log" \
  2> "$outdir/uninterrupted.stderr.log"
cmp -- "$outdir/first_state.rank000000.icesee" "$outdir/restored_state.rank000000.icesee"
cmp -- "$outdir/restored_state_3.rank000000.icesee" "$outdir/uninterrupted_state_3.rank000000.icesee"
"$python_bin" - <<'PY'
import hashlib, json, os, sys
from pathlib import Path
from native.issm_worker.read_owned_fields import validate
root = Path(os.environ['ICESEE_RESTART_OUTDIR'])
manifest = json.loads((root / 'durable/manifest.json').read_text())
checkpoint = root / 'durable/model.ckpt'
if checkpoint.stat().st_size != manifest['checkpoint_bytes'] or hashlib.sha256(checkpoint.read_bytes()).hexdigest() != manifest['checkpoint_sha256']:
    raise SystemExit('native checkpoint failed manifest validation')
reports = {name: validate(root / name, expected_time=time) for name, time in
           [('first_state', 0.6), ('restored_state', 0.6),
            ('restored_state_2', 0.8), ('restored_state_3', 1.0),
            ('uninterrupted_state_3', 1.0)]}
result = {'format': 'icesee-issm-native-restart-probe-v1',
          'scope': 'one native ISSM rank, fixed-step real model, no DA checkpoint',
          'matlab_available_during_cycle': False,
          'first_vs_fresh_worker_owned_fields_exact': True,
          'fresh_vs_uninterrupted_final_owned_fields_exact': True,
          'discarded_first_solver_directory_before_restart': True,
          'checkpoint': manifest, 'fields': reports}
(root / 'validation.json').write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
print('native fresh-worker restart matched every owned-field export exactly')
PY
