"""Independent checks on forecast skill, spatial support and time alignment."""
import csv
from pathlib import Path

import numpy as np
import pytest

from ICESEE.applications.icepack_model.examples.idealized_pig.pace import (
    audit_pig_melt_timing as timing, score_pig_melt_experiment as score,
    prepare_pig_melt_experiment as prep,
)


def test_forecast_is_aligned_and_committed(tmp_path, monkeypatch):
    monkeypatch.setattr(score, "NODES", 2)
    maps = {name: np.array([1, 0]) for name in score.SCORED}
    means = dict(h=[5., 2.], s=[4., 1.], basal_melt_field=[0., 0.])
    ref = dict(h=np.array([0., 3.]), s=np.array([1., 4.]), basal_melt_field=np.array([1., 1.]))
    after = dict(h=.5, s=.25, basal_melt_field=2.)
    path = tmp_path / "forecast.npz"
    np.savez(path, run_id="r", model_time=15., timestep=299, **means)
    pin = dict(forecast_means_sha256=score.sha256(path))

    def run(record=pin, year=15):
        return score.score_forecast(path, year, "r", pin, record, maps, ref, after)

    data = run()
    assert data["h"] == dict(forecast_rmse=2., analysis_rmse=.5, reduction=1.5, skill=.75)
    assert data["s"]["skill"] is None
    assert data["basal_melt_field"]["skill"] == -1.
    with pytest.raises(ValueError, match="wrong forecast"):
        run(year=17)
    with pytest.raises(ValueError, match="uncommitted"):
        run(record={})
    path.write_bytes(path.read_bytes()+b"changed")
    with pytest.raises(ValueError, match="uncommitted"):
        run()


def test_partition_distinguishes_mixed_unanimous_and_agreed_support():
    fields = dict(basal_melt_field=np.array([[0., 2.], [0., 0.], [1., 1.]]),
                  h=np.ones((3, 2)))
    stats = timing.partition_errors(fields, dict(basal_melt_field=np.array([0., 2., 3.]), h=np.ones(3)))
    assert stats["mixed_nodes"] == stats["mismatch_nodes"] == 1
    assert stats["melt_mixed_mse_fraction"] == pytest.approx(1/9)
    assert stats["melt_mismatch_mse_fraction"] == pytest.approx(4/9)
    assert stats["h_mixed_mse_fraction"] is None


def test_archived_timing_excludes_terminal_forcing():
    path = Path(__file__).resolve().parents[2] / "docs/paper/evidence/pig-melt-timing.csv"
    with path.open() as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 60
    for r in rows:
        assert bool(r["melt_rmse"]) == (int(r["year"]) < 82)
        assert float(r["saved_melt_rmse"]) > 0
        if int(r["year"]) == 53:
            assert float(r["melt_mixed_mse_fraction"]) > .999
            assert abs(float(r["melt_rmse"]) - float(r["saved_melt_rmse"])) < .03


def test_relaxation_changes_only_perturbation_weights_and_diagnostics(tmp_path):
    base = {"enkf-parameters": dict(analysis_stage_diagnostics=True,
                                    analysis_spread_relaxation_method="rtpp",
                                    analysis_spread_relaxation_factors={"h": .9, "basal_melt_field": .9})}
    def opts(variant):
        return prep.configure(base, tmp_path, "enkf", False, 137, variant)["enkf-parameters"]
    for label, control in (("moderate-rtpp", "control"), ("background-moderate-rtpp", "background")):
        assert opts(label) == dict(opts(control), pig_save_forecast_means=True,
                                   analysis_spread_relaxation_factors={"h": .6, "basal_melt_field": .6})
