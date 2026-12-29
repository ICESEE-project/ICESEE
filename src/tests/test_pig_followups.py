"""Check both the first-survey archive and the numbers displayed in paired figures."""
import pytest
import numpy as np
import matplotlib.pyplot as plt

from ICESEE.scripts.benchmarks import archive_pig_first as first, plot_pig_followups as figures


def test_first_rejects_lost_trial_and_moved_survey():
    rows, surveys = first.read(first.ANNUAL), first.read(first.SURVEYS)
    first.verify(rows, surveys)
    with pytest.raises(ValueError, match="annual state"):
        first.verify(rows[:-1], surveys)
    with pytest.raises(ValueError, match="incoming survey"):
        first.verify(rows, [dict(surveys[0], original_manifest="unknown"), *surveys[1:]])
    with pytest.raises(ValueError, match="First survey differed"):
        first.verify(rows, [dict(r, defer_rmse="0") if r["year"] == "15" else r for r in surveys])


def test_survey_predictions_are_before_assimilation():
    data = [r for r in first.read(first.SURVEYS) if r["year"] == "17"]
    fig = figures.plot_first()
    try:
        assert len(data) == len(figures.GROUPS) == 8
        for i, group in enumerate(figures.GROUPS):
            r, = [r for r in data if (r["sd"], r["seed"], r["arm"]) == group]
            for j, field in enumerate(("original_rmse", "defer_rmse")):
                point = fig.axes[2].collections[2*i+j].get_offsets()
                assert point[0, 0] == pytest.approx(float(r[field]))
    finally:
        plt.close(fig)


def test_matched_figure_does_not_average_seeds():
    table = figures.read("pig-matched-summary.csv")
    for draw, column, name, factor in ((figures.plot_errors, 0, "h_rmse", 1.),
                                       (figures.plot_uncertainty, 3, "active_coverage90", 100.)):
        fig = draw()
        try:
            points = fig.axes[column].collections
            assert len(points) == 16
            for i, group in enumerate(figures.GROUPS):
                for j, policy in enumerate(("original", "trend")):
                    row, = [r for r in table if (r["sd"], r["seed"], r["arm"]) == group
                            and r["policy"] == policy]
                    np.testing.assert_allclose(points[2*i+j].get_offsets()[0, 0], factor*float(row[name]))
        finally:
            plt.close(fig)


def test_linear_pool_is_traceable_to_both_inputs():
    from ICESEE.scripts.benchmarks import archive_pig_pool as mix
    data = mix.paired.read(mix.paired.EVIDENCE/mix.paired.ANNUAL)
    rows = mix.paired.read(mix.ANNUAL)
    mix.verify(data, rows)
    assert mix.summarize(rows) == [{k: v if k in mix.paired.INDEX else float(v)
                                    for k, v in r.items()} for r in mix.paired.read(mix.SUMMARY)]
    with pytest.raises(ValueError, match="trajectory hashes"):
        mix.verify(data, [dict(rows[0], trend=rows[0]["original"]), *rows[1:]])
    with pytest.raises(ValueError, match="convexity"):
        mix.verify(data, [dict(rows[0], h_crps="100000"), *rows[1:]])


def test_replication_preserves_initial_survey_and_tracks_two_new_pairs():
    from itertools import product
    import re

    rows = first.read(first.EVIDENCE/"pig-enkf-replication.csv")
    data = {(r["seed"], r["policy"], int(r["year"])): r for r in rows}
    assert len(data) == len(rows) == len({r["manifest"] for r in rows}) == 20
    seeds = ("307", "401")
    assert set(data) == set(product(seeds, ("replay", "defer"), range(15, 20)))
    original = first.read(first.EVIDENCE/"pig-background-physics.csv")[0]
    for k in ("truth", "observations"):
        assert {r[k] for r in rows} == {original[k]}
    for k in ("anchor", "initial"):
        assert len({r[k] for r in rows}) == 2
    for seed in seeds:
        for k in ("anchor", "initial", "initial_h_rmse", "initial_speed_max"):
            assert len({r[k] for r in rows if r["seed"] == seed}) == 1
        a, b = (data[seed, p, 15] for p in ("replay", "defer"))
        for k in ("prior_h_rmse", "prior_s_rmse", "prior_melt_rmse", "survey_rmse",
                  "h_rmse", "s_rmse", "velocity_rmse", "gl_distance_m"):
            assert a[k] == b[k]
        for field in first.FIELDS:
            delta = float(b["max_delta_"+field])
            assert delta > 0 if field == "basal_melt_field" else delta == 0
    for (_, _, year), row in data.items():
        for k in ("anchor", "initial", "manifest"):
            assert re.fullmatch(r"[a-f0-9]{64}", row[k])
        for k in ("prior_h_rmse", "prior_s_rmse", "prior_melt_rmse", "survey_rmse"):
            assert 0 <= float(row[k]) < np.inf if year % 2 else not row[k]
        for k in ("gl_distance_m", "speed_rmse", "h_rmse", "melt_rmse", "forecast_amplitude"):
            assert 0 <= float(row[k]) < np.inf
