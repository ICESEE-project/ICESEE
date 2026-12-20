#!/bin/bash
#SBATCH --job-name=PIG-trend-restart
#SBATCH --account=gts-arobel3-atlas
#SBATCH --partition=cpu-small
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --ntasks-per-node=4
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --mem=32G
#SBATCH --time=00:40:00
# This artificial sequence tests restart only. No dates or values from it
# enter the 82-year comparison. Pass a prepared four-member pilot directory.
set -euo pipefail
export ICESEE_SOURCE_ROOT="${1:?source root}"
export ICESEE_SPACK_ROOT="${ICESEE_SPACK_ROOT:-/storage/home/hcoda1/8/bkyanjo3/r-arobel3-0/ICESEE-Spack}"
pilot="${2:?pilot directory}"
work="$pilot/restart-test-${SLURM_JOB_ID:?}"
mkdir -m 700 "$work"
ln -s "$ICESEE_SOURCE_ROOT" "$work/ICESEE"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONUNBUFFERED=1
source "$ICESEE_SOURCE_ROOT/applications/icepack_model/examples/idealized_pig/pace/resolve_environment.sh" || exit 1
set -euo pipefail
export PYTHONPATH="$work:$ICESEE_SOURCE_ROOT:${PYTHONPATH:-}"
cd "$work"
python - "$pilot" <<'PY'
import json, sys
from pathlib import Path
import h5py, numpy as np, yaml
from ICESEE.applications.icepack_model.examples.idealized_pig.pace.prepare_pig_melt_experiment import checked
from ICESEE.src.parallelization.distributed_checkpoint import validate_distributed_checkpoint

pilot = Path(sys.argv[1]).resolve()
pin = json.loads((pilot / "provenance.json").read_text())
assert pin["kind"] == "smoke" and pin["ranks"] == 4
for name, digest in pin["files"].items():
    checked(pilot / name, digest)
path = Path.cwd() / "artificial-restart-only.h5"
with h5py.File(pilot / "observation-values-only.h5") as src, h5py.File(path, "x") as dst:
    dst.attrs.update(src.attrs)
    dst["obs_index"] = [1, 2, 3]
    dst["obs_t"] = np.arange(1, 4) * .05
    # The pilot's third step is forecast-only. Use its own forecast mean as
    # a zero-innovation third event so the resumed trend acts away from a bound.
    cp = pilot / "enkf/full/output/_mode3_state_history/steps/checkpoint_00000002"
    m = validate_distributed_checkpoint(cp, number_of_members=4, deep=True)
    assert not m["metadata"]["did_analysis"]
    surface = {}
    for shard in m["shards"]:
        with h5py.File(cp / shard["file"]) as f:
            for i in shard["member_ids"]:
                surface[i] = f[f"member_{i}/s"][:]
    # This frozen one-rank mesh has native nodes in canonical order.
    assert all(shard["layout_fingerprint"] == "coords-sha256:a6df27794c4734259eff5da4b7f60047"
               for shard in m["shards"])
    values = src["hu_obs"][:][:, [0, 1, 1]]
    values[np.isfinite(values[:, 2]), 2] = np.mean([surface[i] for i in range(4)], axis=0)
    dst["hu_obs"] = values
    dst["R"] = src["R"][:][[0, 1, 1], :]
for name in ("continuous", "split"):
    root = Path.cwd() / name
    root.mkdir()
    (root / "idealized_pig").mkdir()
    (root / "idealized_pig/data").symlink_to(pilot / "inputs", target_is_directory=True)
    cfg = yaml.safe_load((pilot / "enkf/full/params.yaml").read_text())
    cfg["modeling-parameters"].update(num_years=.2, nt=4)
    cfg["enkf-parameters"].update(obs_max_time=.05 * 3, observation_data_file=str(path),
                                  data_path=str(root / "output"))
    (root / "params.yaml").write_text(yaml.safe_dump(cfg))
    if name == "split":
        cfg["enkf-parameters"].update(resume_from_checkpoint=True, initialize_ensemble=0)
        (root / "resume.yaml").write_text(yaml.safe_dump(cfg))
PY
run_case() (
    cd "$1/idealized_pig"
    srun --mpi=pmix --exact --exclusive --nodes=1 --ntasks=4 --cpu-bind=cores \
        "$PIG_DIR/pace/launch_rank.sh" "$PIG_DIR/run_da_icepack.py" \
        --execution_mode=3 --force-params="$work/$1/$2" > "../$2.log" 2>&1
)
run_case continuous params.yaml
# Copy committed checkpoints up through the third analysis, excluding the
# subsequent forecast. Start a new MPI process with the same run identity.
mkdir -p split/output/_mode3_state_history/steps
cp continuous/output/time_grid_contract.json split/output/
cp -R continuous/output/_analysis_diagnostics split/output/
cp -R continuous/output/_mode3_state_history/initial_condition split/output/_mode3_state_history/
cp -R continuous/output/_mode3_state_history/steps/checkpoint_0000000{0,1,2} split/output/_mode3_state_history/steps/
run_case split resume.yaml
python - <<'PY'
from pathlib import Path
import json, h5py, numpy as np
from ICESEE.src.parallelization.distributed_checkpoint import validate_distributed_checkpoint

def read(case):
    path = Path(case) / "output/_mode3_state_history/steps/checkpoint_00000003"
    m = validate_distributed_checkpoint(path, number_of_members=4, deep=True)
    fields = {}
    for shard in m["shards"]:
        with h5py.File(path / shard["file"]) as f:
            for i in shard["member_ids"]:
                for name, d in f[f"member_{i}"].items():
                    fields[i, name] = d[:]
    return m["run_id"], m["metadata"]["melt_amplitude_history"], fields

diagnostic = json.loads(Path("continuous/output/_analysis_diagnostics/analysis_00000002.json").read_text())
assert not diagnostic["truth_available"] and 0 < abs(diagnostic["next_melt_trend"]) <= 3
assert 1 < diagnostic["melt_amplitude"] < 119
assert diagnostic["stages"]["forecast"]["s"]["innovations"]["rms_innovation"] < 1e-8
original, history, a = read("continuous")
resumed, restored, b = read("split")
assert original == resumed and history == restored and len(history) == 3
assert a.keys() == b.keys() and len(a) == 20
for key in a:
    np.testing.assert_array_equal(a[key], b[key], err_msg=str(key))
print("PASS fresh-process restart, 20 identical arrays, trend", diagnostic["next_melt_trend"])
PY
