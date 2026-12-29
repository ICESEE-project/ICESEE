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


def test_launch_sensitivity_preserves_every_original_score():
    from itertools import product
    from ICESEE.scripts.benchmarks import archive_pig_paired as paired

    annual = paired.read(paired.EVIDENCE/"pig-surface-band-annual.csv")
    summary = paired.read(paired.EVIDENCE/"pig-surface-band-summary.csv")
    checks = paired.read(paired.EVIDENCE/"pig-surface-band-launch.csv")
    controls = {paired.key(r): r for r in paired.read(paired.EVIDENCE/paired.ANNUAL)}
    cases = tuple(product(paired.SCALES, paired.SEEDS, ("surface_band",)))
    scores = paired.summarize(annual, cases=cases, years=paired.YEARS[:5])
    assert len(annual) == 80 and len(scores) == len(summary) == 24
    assert len(checks) == len({r["anchor"] for r in checks}) == 8
    assert {r["anchor"] for r in checks} == {r["anchor"] for r in annual}
    for r in annual:
        if r["policy"] == "original":
            assert paired.same_control(r, controls[paired.key(r)])
    for actual, expected in zip(scores, summary):
        assert {k: str(v) for k, v in actual.items()} == expected
    with pytest.raises(ValueError):
        paired.summarize(annual[:-1], cases=cases, years=paired.YEARS[:5])


def test_corrected_geometry_study_uses_only_unclipped_launches():
    from ICESEE.scripts.benchmarks import archive_pig_bounded as b
    launches = first.read(b.LAUNCH)
    rows = first.read(b.ANNUAL)
    summary = first.read(b.SUMMARY)
    result = b.combine(launches, rows)
    assert len(result) == len(summary) == 24
    assert len(rows) == 30
    for actual, expected in zip(result, summary):
        assert {k: str(v) for k, v in actual.items()} == expected
    with pytest.raises(ValueError, match="clipping"):
        b.combine([dict(launches[0], clipped="1"), *launches[1:]], rows)
    with pytest.raises(ValueError, match="Missing or duplicated"):
        b.combine(launches, rows[:-1])
    clipped = next(r for r in first.read(first.EVIDENCE/"pig-surface-band-annual.csv")
                   if r["policy"] == "surface_band" and r["arm"] == "letkf"
                   and r["sd"] == "100" and r["seed"] == "137")
    fake = dict(clipped, policy="bounded_surface")
    with pytest.raises(ValueError, match="Reused earlier forecast"):
        b.combine(launches, [fake if b.paired.key(r) == b.paired.key(fake) else r for r in rows])
    fig = figures.plot_bounded()
    try:
        for i, group in enumerate(figures.GROUPS):
            for j, policy in enumerate(("original", "bounded_surface")):
                r, = [r for r in summary if (r["sd"], r["seed"], r["arm"]) == group and r["policy"] == policy]
                value = fig.axes[0].collections[2*i+j].get_offsets()[0, 0]
                assert value == pytest.approx(float(r["h_rmse"]))
    finally:
        plt.close(fig)


def test_long_plot_has_the_two_matched_curves_for_every_start():
    records = figures.read("pig-long-annual.csv")
    fig = figures.plot_long()
    try:
        assert len(fig.axes) == 8
        for ax, group in zip(fig.axes, figures.GROUPS):
            assert len(ax.lines) == 2
            for line, policy in zip(ax.lines, ("original", "bounded_long")):
                rows = {int(r["year"]): float(r["h_rmse"]) for r in records
                        if (r["sd"], r["seed"], r["arm"], r["policy"]) == (*group, policy)}
                assert len(rows) == 17
                assert ax.get_ylim()[1] > max(rows.values())
                assert list(line.get_xdata()) == list(range(66, 83))
                np.testing.assert_allclose(line.get_ydata(), [rows[y] for y in range(66, 83)])
    finally:
        plt.close(fig)


def test_local_figure_includes_volume_bias_and_excludes_only_seven_sites():
    rows = figures.read("pig-long-site.csv")
    fig = figures.plot_site()
    try:
        assert len(fig.axes) == 6
        for i, seed in enumerate(("137", "211")):
            for j, policy in enumerate(("original", "bounded_long")):
                group = sorted((r for r in rows if (r["seed"], r["policy"]) == (seed, policy)),
                               key=lambda r: int(r["year"]))
                assert len(group) == 17 and all(r["neighbors"] == "6" for r in group)
                for k, field in enumerate(("site_h", "outside_sse", "volume_bias_km3")):
                    values = np.array([float(r[field]) for r in group])
                    if k == 1:
                        values = np.sqrt(values / (54123-7))
                    line = fig.axes[3*i+k].lines[j+int(k != 1)]
                    np.testing.assert_allclose(line.get_ydata(), values)
    finally:
        plt.close(fig)
