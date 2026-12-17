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

# Usage: sbatch --ntasks=N --ntasks-per-node=N [--time=...] this-file /absolute/case-dir enkf|letkf
# N can be 8 or 16; reserve one CPU per rank and one node.
# Add resume as the third argument to restore a committed checkpoint.
set -euo pipefail
[[ ( $# == 2 || $# == 3 ) && "$1" == /* && ( "$2" == enkf || "$2" == letkf ) && ( "${3:-fresh}" == fresh || "${3:-fresh}" == resume ) ]] || {
  echo "Usage: sbatch $0 /absolute/case-dir enkf|letkf [fresh|resume]" >&2; exit 2;
}
case_root="$1"
variant="$2"
launch_mode="${3:-fresh}"
variant_root="$case_root/$variant/full"
params="$variant_root/params.yaml"
work="$variant_root/idealized_pig"
[[ -f "$params" && -d "$work/data" ]] || {
  echo "Missing prepared case" >&2; exit 2;
}
# Check both reference and staged input integrity before the model starts.
python3 - "$case_root" "$variant" <<'PYTHON'
import hashlib, json, pathlib, sys
case, variant = pathlib.Path(sys.argv[1]), sys.argv[2]
record = json.loads((case / "input-provenance.json").read_text())
def check(path, expected):
    h = hashlib.sha256()
    with pathlib.Path(path).open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    if h.hexdigest() != expected:
        raise SystemExit(f"Input checksum mismatch: {path}")
for path, digest in record["reference"].items():
    check(path, digest)
for name, detail in record["physical_inputs"].items():
    check(case / "inputs" / name, detail["sha256"])
check(case / variant / "full" / "params.yaml", record["configurations"][variant]["sha256"])
PYTHON
lock="$variant_root/.launch-lock"
mkdir "$lock" || { echo "Case is already locked: $lock" >&2; exit 2; }
trap 'rmdir "$lock" 2>/dev/null || true' EXIT
if [[ "$launch_mode" == fresh ]]; then
  [[ ! -e "$variant_root/output" && ! -L "$variant_root/output" && ! -e "$variant_root/run-pin.json" ]] || {
    echo "Preserving existing output or run pin: $variant_root" >&2; exit 2;
  }
else
  [[ -d "$variant_root/output/_mode3_state_history" && ! -L "$variant_root/output" && -f "$variant_root/run-pin.json" ]] || {
    echo "Resume requires an existing case pin and checkpoint history" >&2; exit 2;
  }
fi
ranks="${SLURM_NTASKS:?}"
[[ "${SLURM_JOB_NUM_NODES:?}" == 1 && ( "$ranks" == 8 || "$ranks" == 16 ) && "${SLURM_CPUS_PER_TASK:-1}" == 1 ]] || {
  echo "Expected one node, one CPU per rank and 8 or 16 MPI ranks" >&2; exit 2;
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
python - "$params" "$variant" "$case_root" <<'PYTHON'
import json, pathlib, sys, yaml
document = yaml.safe_load(open(sys.argv[1]))
cfg = document["enkf-parameters"]
record = json.loads((pathlib.Path(sys.argv[3]) / "input-provenance.json").read_text())
marked_pilot = record.get("kind") == "short software pilot; not paired 82-year accuracy data"
years = float(document["modeling-parameters"]["num_years"])
if (marked_pilot and years != .15) or (not marked_pilot and years != 82):
    raise SystemExit("Run horizon does not match its full-case or marked-pilot contract")
if int(cfg["Nens"]) != 48 or int(cfg["model_nprocs"]) != 1 or int(cfg["execution_mode"]) != 3:
    raise SystemExit("Expected 48 members and one spatial rank per model group in mode 3")
if cfg["filter_type"].lower() != sys.argv[2]:
    raise SystemExit("Filter does not match selected case")
if cfg.get("generate_true_state") or cfg.get("generate_synthetic_obs"):
    raise SystemExit("Case must use the frozen reference without regenerating truth or observations")
PYTHON
# Fingerprint actual source, scientific parameters, rank layout and pinned
# inputs. Resume only the exact run; the native restore also checks run ID,
# layout, member coverage and checkpoints.
python - "$ICESEE_SOURCE_ROOT" "$case_root" "$variant" "$ranks" "$launch_mode" "$log" "$PIG_DIR/pace" <<'PYTHON'
import hashlib, json, pathlib, sys, yaml
from ICESEE.src.parallelization.checkpoint_continuation import source_fingerprint, latest_progress
from ICESEE.src.parallelization.distributed_checkpoint import validate_distributed_checkpoint
source, case, algorithm, ranks, mode, log, helper_path = sys.argv[1:]
sys.path.insert(0, helper_path)
from comparison_pin import pin_shared_case, require_clean_source
require_clean_source(source)
root = pathlib.Path(case) / algorithm / "full"
params = root / "params.yaml"
pin_path = root / "run-pin.json"
cfg = yaml.safe_load(params.read_text())
opts = cfg["enkf-parameters"]
model = cfg["modeling-parameters"]
pin = {"source_commit": (pathlib.Path(log) / "source-commit.txt").read_text().strip(),
       "source_sha256": source_fingerprint(source),
       "params_sha256": hashlib.sha256(params.read_bytes()).hexdigest(),
       "inputs_sha256": hashlib.sha256((pathlib.Path(case) / "input-provenance.json").read_bytes()).hexdigest(),
       "ranks": int(ranks)}
shared = {key: pin[key] for key in ("source_commit", "source_sha256", "inputs_sha256", "ranks")}
pin_shared_case(case, shared, create=(mode == "fresh"))
if mode == "fresh":
    with pin_path.open("x") as file:
        json.dump(pin, file, indent=2, sort_keys=True)
        file.write("\n")
else:
    if json.loads(pin_path.read_text()) != pin:
        raise SystemExit("Resume refused: source, configuration, inputs or rank layout changed")
    dt = float(model["timesteps_per_year"])
    nt = round(float(model["num_years"]) / dt)
    progress = latest_progress(root / "output", nt=nt, members=48, dt=dt)
    if not 0 < progress["next_step"] < nt:
        raise SystemExit("Resume requires an incomplete committed checkpoint")
    validate_distributed_checkpoint(pathlib.Path(progress["manifest"]).parent,
                                    number_of_members=48, deep=True)
    (pathlib.Path(log) / "resume-checkpoint.json").write_text(json.dumps(progress, indent=2) + "\n")
    opts["resume_from_checkpoint"] = True
    opts["initialize_ensemble"] = 0
# Original configuration remains unchanged; only the operational resume
# and initialization flags differ in this per-job copy.
(pathlib.Path(log) / "params.run.yaml").write_text(yaml.safe_dump(cfg, sort_keys=False))
PYTHON
cp "$params" "$log/params.yaml"
cp "$case_root/input-provenance.json" "$log/input-provenance.json"
run_params="$log/params.run.yaml"
# resolve_environment.sh changes to the source example directory. Restore the
# isolated idealized_pig directory so mode-3 dispatch and the baseline's
# relative data/ paths select the intended application and matched files.
cd "$work"
cmd=(srun --mpi=pmix --exact --exclusive --nodes=1 --ntasks="$ranks"
     --ntasks-per-node="$ranks" --cpus-per-task=1 --hint=nomultithread
     --distribution=block:block --cpu-bind=cores
     "$PIG_DIR/pace/launch_rank.sh" "$PIG_DIR/run_da_icepack.py"
     --execution_mode=3 --force-params="$run_params")
printf '%q ' "${cmd[@]}" > "$log/command.txt"
printf '\n' >> "$log/command.txt"
set +e
/usr/bin/time -v "${cmd[@]}" > "$log/stdout.log" 2> "$log/stderr.log"
status=$?
if [[ "$status" == 0 ]] && python - "$case_root/input-provenance.json" <<'PYTHON'
import json, sys
raise SystemExit(0 if json.load(open(sys.argv[1])).get("kind") == "short software pilot; not paired 82-year accuracy data" else 1)
PYTHON
then
  python "$PIG_DIR/pace/validate_pig48_reference_pilot.py" "$case_root" "$variant" "$log" > "$log/validation.json" 2> "$log/validation.stderr"
  status=$?
fi
set -e
printf '%s\n' "$status" > "$log/exit-status"
echo "PIG $variant $launch_mode exit=$status; logs=$log output=$variant_root/output"
exit "$status"
