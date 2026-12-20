"""Only verified, improved full-horizon EnKF results can release a gated run."""
import json
import subprocess
from pathlib import Path

import pytest

from ICESEE.applications.icepack_model.examples.idealized_pig.pace import check_pig_melt_scores as checks


def test_both_variables_must_improve_at_both_endpoints():
    report = dict(status="passed", through_year=82, analysis_events_scored=26,
                  runs={name: {"filter": "EnKF"} for name in ("baseline", "candidate")},
                  results=[dict(year=y, rmse_change_vs_baseline=dict(h=-1., s=-.1))
                           for y in (65, 82)])
    checks.check_improvement(report)
    for row in report["results"]:
        for field in ("h", "s"):
            for delta in (0., .1, float("nan"), float("-inf")):
                row["rmse_change_vs_baseline"][field] = delta
                with pytest.raises(ValueError, match=f"{field} RMSE.*{row['year']}"):
                    checks.check_improvement(report)
            row["rmse_change_vs_baseline"][field] = -1.
    for key, bad in (("status", "failed"), ("through_year", 65), ("analysis_events_scored", 25)):
        with pytest.raises(ValueError, match="verified"):
            checks.check_improvement(dict(report, **{key: bad}))
    report["results"].pop()
    with pytest.raises(ValueError):
        checks.check_improvement(report)


def test_check_paired_run_pins(tmp_path, monkeypatch):
    monkeypatch.setattr(checks, "revision", lambda _: "revision")
    files = {}
    for algorithm in ("enkf", "letkf"):
        params = tmp_path / algorithm / "full/params.yaml"
        params.parent.mkdir(parents=True)
        params.write_text(algorithm)
        files[str(params.relative_to(tmp_path))] = checks.digest(params)
    path = tmp_path / "provenance.json"
    path.write_text(json.dumps(dict(kind="full", source_commit="revision", ranks=16,
                                    frozen_sha256=checks.FROZEN["full"], files=files)))
    for name, sha in files.items():
        pin = (tmp_path / name).with_name("run-pin.json")
        pin.write_text(json.dumps(dict(source_commit="revision", ranks=16,
                                       inputs_sha256=checks.digest(path), params_sha256=sha)))
    checks.check_inputs(tmp_path, tmp_path, "letkf")
    (tmp_path / "letkf/full/run-pin.json").write_text("{}")
    checks.check_inputs(tmp_path, tmp_path, "enkf")
    with pytest.raises(ValueError, match="letkf run identity"):
        checks.check_inputs(tmp_path, tmp_path, "letkf")
    (tmp_path / "enkf/full/params.yaml").write_text("changed")
    with pytest.raises(ValueError, match="hash mismatch"):
        checks.check_inputs(tmp_path, tmp_path, "enkf")


def test_wrapper_rejects_bad_arguments():
    script = Path(checks.__file__).with_name("pig_melt_score.sbatch")
    subprocess.run(["bash", "-n", script], check=True)
    for args in ([], ["relative", "/case", "/base", "enkf"], ["/src", "/case", "/base", "unknown"],
                 ["/src", "/case", "/base", "letkf", "--gate"]):
        result = subprocess.run(["bash", script, *args], capture_output=True, text=True)
        assert result.returncode == 2 and "Usage:" in result.stderr


@pytest.mark.parametrize("solver", [False, True])
def test_activation_cannot_hide_failed_input_checks(tmp_path, solver):
    pace = tmp_path / "applications/icepack_model/examples/idealized_pig/pace"
    pace.mkdir(parents=True)
    (pace / "resolve_environment.sh").write_text(
        'set +e\nPIG_DIR="$ICESEE_SOURCE_ROOT/applications/icepack_model/examples/idealized_pig"\n')
    case = tmp_path / "experiment"
    (case / "enkf/full/idealized_pig").mkdir(parents=True)
    # Simulate an input refusal, then success if anything else is launched.
    for name in ("python", "srun"):
        binary = tmp_path / name
        binary.write_text('#!/bin/bash\necho "$1" >> "$TRACE"\n'
                          'if [[ $(wc -l < "$TRACE") -eq 1 ]]; then exit 42; fi\n')
        binary.chmod(0o755)
    import os
    trace = tmp_path / "calls"
    env = dict(os.environ, PATH=f"{tmp_path}:" + os.environ["PATH"], TRACE=str(trace),
               SLURM_JOB_ID="99", SLURM_JOB_NUM_NODES="1", SLURM_CPUS_PER_TASK="1",
               SLURM_NTASKS="16")
    script = "pig_melt_experiment.sbatch" if solver else "pig_melt_score.sbatch"
    args = ["enkf"] if solver else [str(tmp_path / "base"), "enkf", "--gate"]
    result = subprocess.run(["bash", Path(checks.__file__).with_name(script), tmp_path, case, *args],
                            env=env, text=True, capture_output=True)
    assert result.returncode == 42, result.stderr
    assert len(trace.read_text().splitlines()) == 1
