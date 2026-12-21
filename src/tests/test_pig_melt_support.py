"""Check the offline, fixed-depth reference diagnostics on known errors."""
import csv
from pathlib import Path

import numpy as np
import pytest

from ICESEE.applications.icepack_model.examples.idealized_pig.pace.audit_melt_support import (
    attribute, rms,
)
from ICESEE.src.postprocessing.pig_rmse import load_errors, SEEDS


def test_location_error_at_fixed_amplitude():
    fields = np.array([[0., 10.], [10., 10.], [5., 0.]])
    target = np.array([0., 10., 5.])
    a = attribute(fields, target, np.array([1., 1., .5]), np.array([.05, -5., -.4]))
    assert a["mixed_nodes"] == 2
    assert a["actual_rmse"] == pytest.approx(rms(np.array([5., 0., -2.5])))
    assert a["amplitude_only_rmse"] == 0
    assert a["activity_only_rmse"] == pytest.approx(a["actual_rmse"])
    assert a["error_within_10cm"] == pytest.approx(.8)
    assert a["error_on_inactive_truth_fraction"] == pytest.approx(.8)


def test_amplitude_error_at_fixed_activity():
    fields = np.array([[5., 7.], [10., 14.], [0., 0.]])
    target = np.array([5., 10., 0.])
    profile = np.array([.5, 1., 0.])
    gap = np.array([-1., -3., .5])
    a = attribute(fields, target, profile, gap)
    assert a["mixed_nodes"] == 0 and a["activity_only_rmse"] == 0
    assert a["actual_rmse"] == pytest.approx(a["amplitude_only_rmse"])
    with pytest.raises(ValueError, match="Unverified"):
        attribute(fields, target, profile/2, gap)
    with pytest.raises(ValueError, match="Unverified"):
        attribute(fields*0., target, profile, gap)


def test_all_seeds_and_dates_reproduce_time_aligned_scores():
    path = Path(__file__).resolve().parents[2]/"docs/paper/evidence/pig-rtpp60-melt-partition.csv"
    with path.open() as src:
        rows = list(csv.DictReader(src))
    series = load_errors()
    seen = set()
    for row in rows:
        f, seed, year = row["filter"], int(row["seed"]), int(row["year"])
        seen.add((f, seed, year))
        y = series[f, "basal_melt_field"][SEEDS.index(seed), (year-15)//2]
        np.testing.assert_allclose(y, [float(row[k]) for k in ("forecast_rmse", "analysis_rmse", "spread")])
        assert 0 <= float(row["mixed_mse_fraction"])+float(row["mismatch_mse_fraction"]) <= 1+1e-12
        if year == 53:
            assert float(row["mixed_mse_fraction"]) > .9995
            assert 0 < int(row["mixed_nodes"]) < .0075*54123
            assert int(row["mismatch_nodes"]) == 0
    assert len(seen) == len(rows) == 104


def test_stage_spreads_and_rate_only_bound_match_analysis():
    path = Path(__file__).resolve().parents[2]/"docs/paper/evidence/pig-rtpp60-year53-stages.csv"
    with path.open() as src:
        rows = list(csv.DictReader(src))
    series = load_errors()
    for f in ("EnKF", "LETKF"):
        selected = [x for x in rows if x["filter"] == f]
        assert [int(r["seed"]) for r in selected] == list(SEEDS)
        for name, field in (("h", "h"), ("melt", "basal_melt_field")):
            for col, stage in ((0, "forecast"), (2, "balanced")):
                vals = [float(r[f"{stage}_{name}_sd"]) for r in selected]
                if col == 2:
                    np.testing.assert_allclose(vals, series[f, field][:, 19, col], atol=.000501)
                else:
                    assert all(x > 0 for x in vals)
        diff = np.array([float(r["mean_amplitude_m_per_year"]) for r in selected]) - (20+80*53/82)
        assert rms(diff) < .067 < rms(series[f, "basal_melt_field"][:, 19, 1])
