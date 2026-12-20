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
