import json
from pathlib import Path

import h5py
import pytest

from ICESEE.applications.icepack_model.examples.idealized_pig.pace import pig_innovation_calibration as cal

CSV = Path(__file__).resolve().parents[2] / "docs/paper/evidence/pig-analysis-diagnostics.csv"


@pytest.mark.parametrize("name,before,after", [
    ("enkf", .19117707, 1.01361997), ("letkf", .19698169, 1.08670236)])
def test_archived_assumed_sigma(name, before, after):
    result = cal.calibrate(CSV, name, .1)
    assert not result["sigma_verified"]
    assert result["heldout_consistency_before"] == pytest.approx(before)
    assert result["heldout_consistency_after"] == pytest.approx(after)


def test_fixed_error_and_heldout_split(tmp_path, monkeypatch):
    monkeypatch.setattr(cal, "NODES", 2)
    root = tmp_path / "enkf/full"
    diagnostics = root / "output/_analysis_diagnostics"
    diagnostics.mkdir(parents=True)
    with h5py.File(tmp_path / "observation-values-only.h5", "w") as obs:
        obs.attrs.update(R_quantity="standard_deviation", observed_fields='["s"]',
                         observed_field_layout='["h","u","v","s","basal_melt_field"]')
        obs["obs_t"] = cal.YEARS
        obs.create_dataset("R", shape=(26, 10), dtype="f8", fillvalue=1.)
    for year in cal.YEARS:
        row = dict(rows=2, nonfinite_rows=0, rms_expected=3, rms_innovation=2 if year <= 39 else 4)
        record = dict(run_id="run", number_of_members=48, model_time=year, timestep=20*year-1,
                      stages=dict(forecast=dict(s=dict(innovations=row))))
        (diagnostics / f"analysis_{year}.json").write_text(json.dumps(record))
    result = cal.calibrate(root, "enkf", 1.)
    assert result["sigma_verified"]
    assert result["forecast_variance_multiplier"] == 3 / 8
    assert result["heldout_consistency_after"] == 2
    with pytest.raises(ValueError, match="sigma"):
        cal.calibrate(root, "enkf", .5)


@pytest.mark.parametrize("sigma", [0, float("nan"), 1., 10.])
def test_invalid_or_unidentifiable(sigma):
    with pytest.raises(ValueError):
        cal.calibrate(CSV, "enkf", sigma)
