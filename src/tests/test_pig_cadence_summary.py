"""Common-date PIG verification across annual and biennial runs."""
import math

import pytest

from ICESEE.applications.icepack_model.examples.idealized_pig.pace.pig_cadence_summary import summarize


def series():
    rows = []
    for year in [*range(15, 66, 2), *range(66, 83)]:
        row = dict(year=year, h_rmse=100-year, h_ref_rms=year,
                   s_rmse=0, s_ref_rms=1, speed_rmse=2, speed_ref_rms=0,
                   gl_distance_m=year)
        if year < 82:
            row.update(melt_rmse=year, melt_ref_rms=50, reference_amplitude=100,
                       amplitude_bias=(-1)**year * (year-10))
        if year <= 65:
            row.update(prior_h_rmse=50, prior_s_rmse=0, prior_melt_rmse=90)
        rows.append({k: str(v) for k, v in row.items()})
    return rows


def test_common_dates_and_pooled_scales():
    rows = series()
    expected = summarize(rows)
    rows.append(dict(rows[0], year="16", h_rmse="5000"))
    assert summarize(reversed(rows)) == expected
    scores = {(r["field"], r["window"]): r for r in expected}
    assert len(scores) == len(expected) == 36
    early = scores["h", "early"]
    years = range(15, 26, 2)
    scale = math.sqrt(sum(y*y for y in years)/6)
    error = math.sqrt(sum((100-y)**2 for y in years)/6)
    assert early["dates"] == 6 and early["error"] == pytest.approx(error)
    assert early["rrmse"] == pytest.approx(error/scale)
    assert early["prior_rrmse"] == pytest.approx(50/scale)
    assert scores["h", "late"]["slope_per_year"] == pytest.approx(-1.)
    assert scores["h", "free"]["prior_rmse"] is None
    assert scores["h", "free"]["dates"] == 17
    assert scores["h", "y65"]["error"] == 35
    assert scores["h", "last"]["last_year"] == 82
    assert scores["s", "middle"]["prior_rrmse"] == 0
    assert scores["speed", "early"]["rrmse"] is None
    assert scores["gl", "free"]["error"] == 74
    assert scores["gl", "late"]["rrmse"] is None
    assert scores["melt", "free"]["dates"] == 16
    assert scores["melt", "last"]["last_year"] == 81
    assert scores["amplitude", "free"]["slope_per_year"] == pytest.approx(1.)
    assert scores["amplitude", "last"]["rrmse"] == pytest.approx(.71)


def test_no_update_control_has_no_priors():
    rows = [{k: v for k, v in row.items() if not k.startswith("prior_")} for row in series()]
    assert all(r["prior_rmse"] is None for r in summarize(rows))


def test_reject_incomplete_or_invalid_series():
    rows = series()
    for invalid in (rows[1:], rows[:-1], rows + [rows[0]]):
        with pytest.raises(ValueError, match="year"):
            summarize(invalid)
    for key, bad in (("h_rmse", "-1"), ("reference_amplitude", "nan"),
                     ("prior_s_rmse", ""), ("melt_rmse", "inf")):
        with pytest.raises(ValueError, match=key):
            summarize([dict(rows[0], **{key: bad}), *rows[1:]])
