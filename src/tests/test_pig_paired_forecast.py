"""Checks for matched forecast starts and distributional verification."""
import csv
import json
from pathlib import Path

import numpy as np
import pytest

from ICESEE.applications.icepack_model.examples.idealized_pig.pace import (
    prepare_pig_paired_forecast as prep, score_pig_paired_forecast as score,
)


def test_parent_anchors_and_recovered_path():
    archive = Path(__file__).resolve().parents[2]/"docs/paper/evidence/pig-background-physics.csv"
    scale = {"displaced": 10, "stress": 100}
    with archive.open() as stream:
        manifests = {(scale[r["experiment"]], int(r["seed"]), r["arm"]): r["manifest"]
                     for r in csv.DictReader(stream) if r["experiment"] in scale
                     and r["arm"] in prep.FILTERS and r["year"] == "65"}
    pins = json.loads(Path(prep.__file__).with_name("paired_forecast_anchors.json").read_text())
    assert len(manifests) == len(set(pins.values())) == 8
    for (sd, seed, arm), digest in manifests.items():
        assert pins[f"{sd}-{seed}-{arm}"] == digest
        assert ("8a0bf7f" in prep.parent_case(Path("/project"), sd, seed, arm).name) == (
            (sd, seed, arm) == (100, 137, "enkf"))


def test_positive_melt_region_and_missing_terminal_reference(monkeypatch):
    cells = np.array([[0, 1, 2]])
    xy = np.array([[0., 0.], [0., 2.], [1., 0.]])
    inputs = dict(cells=cells, geo=dict(coordinates=xy, edges=np.array([[0, 1], [0, 2], [1, 2]])))
    area, weights = score.mesh_weights(xy, cells)
    target = {"h": np.array([30., 31., 32.]), "s": np.ones(3), "u": np.zeros(3),
              "v": np.zeros(3), score.MELT: np.array([0., 0., 1.])}
    fields = {k: np.repeat(v[:, None], 2, axis=1) for k, v in target.items()}
    fields[score.MELT][2, :] = [2., 4.]
    fields["h"][1, :] += 3
    monkeypatch.setattr(score.bg, "metrics", lambda *a: {})
    result = score.summarize(fields, target, inputs, 81, area, weights)
    assert result["h_peak_node"] == 1 and result["h_peak_share"] == 1
    assert result["active_nodes"] == 1 and result["active_rmse"] == 2
    assert result["active_coverage90"] == 0 and result["melt_coverage90"] == pytest.approx(2/3)
    assert result["active_crps"] == 1.5
    del target[score.MELT]
    result = score.summarize(fields, target, inputs, 82, area, weights)
    assert "melt_crps" not in result and result["h_peak_ref_active"] is None


def test_pool_combines_distributions_without_averaging_members():
    from ICESEE.applications.icepack_model.examples.idealized_pig.pace.score_pig_linear_pool import pool
    a, b = np.array([[0., 2.]]), np.array([[6., 8.]])
    mixed = pool({"s": a}, {"s": b})["s"]
    np.testing.assert_array_equal(mixed, [[0, 2, 6, 8]])
    stats = score.distribution(mixed, np.array([4.]))
    assert stats["coverage90"] == 1 and stats["width90"] == pytest.approx(7.4)
    assert stats["crps"] == pytest.approx(1.25)
    with pytest.raises(ValueError):
        pool({"s": a}, {"s": b[:, :1]})
    with pytest.raises(ValueError):
        pool({"h": a}, {"s": b})


def test_departures_separate_cancellation_from_persistent_local_bias():
    from ICESEE.src.postprocessing.pig import surface_departure_persistence as persistence
    out = persistence([[11, 8], [9, 8]], np.full((2, 2), 10))
    assert out["persistent_fraction"] == pytest.approx(4/5)
    assert out["persistent_rms"] == pytest.approx(np.sqrt(2))
    assert out["worst_node"] == 1 and out["worst_signed"] == -2 and out["largest_share"] == 1
    assert persistence(np.ones((3, 2)), np.ones((3, 2)))["persistent_fraction"] == 0
    for bad in (np.ones((1, 2)), np.array([1, 2]), [[1, 2], [1, np.nan]],
                np.ma.array([[1, 2], [1, 2]], mask=[[0, 1], [0, 0]])):
        with pytest.raises(ValueError):
            persistence(np.ones((2, 2)), bad)
    with pytest.raises(ValueError):
        persistence([[1, 2]], [[1, 2]])


def test_preanalysis_departures_match_six_surveys_and_annual_states():
    from ICESEE.scripts.benchmarks import archive_pig_first as first

    parent = {(sd, r["seed"], r["arm"], int(r["year"])): r
              for r in first.read(first.EVIDENCE/"pig-background-physics.csv")
              for sd, ex in first.CASES.items() if ex == r["experiment"]}
    rows = first.read(first.EVIDENCE/"pig-surface-departures.csv")
    dates = range(55, 66, 2)
    index = {first.key(r): r for r in rows}
    assert len(rows) == len(index) == 48
    for sd in first.CASES:
        for seed in first.SEEDS:
            for arm in first.ARMS:
                group = sd, seed, arm
                series = [index[(*group, y)] for y in dates]
                rms = np.sqrt(np.mean([float(r["rmse"])**2 for r in series]))
                for y, row in zip(dates, series):
                    base = parent[(*group, y)]
                    assert row["manifest"] == base["manifest"]
                    assert row["observations"] == base["observations"]
                    assert row["anchor"] == parent[(*group, 65)]["manifest"]
                    assert float(row["pooled_rmse"]) == pytest.approx(rms)
                    assert (float(row["persistent_rms"])/rms)**2 == pytest.approx(float(row["persistent_fraction"]))
                    for k in ("persistent_rms", "worst_node", "worst_signed", "largest_share"):
                        assert row[k] == series[0][k]
    peak = max(rows, key=lambda r: float(r["persistent_rms"]))
    assert first.key(peak)[:3] == ("100", "137", "letkf")
    forecast = [r for r in first.read(first.EVIDENCE/"pig-matched-annual.csv")
                if r["anchor"] == peak["anchor"] and r["policy"] == "trend"]
    assert {int(r["year"]) for r in forecast} == set(range(66, 83))
    assert {r["h_peak_node"] for r in forecast} == {peak["worst_node"]}
    assert float(max(forecast, key=lambda r: int(r["year"]))["h_peak_share"]) == pytest.approx(.34148, abs=1e-5)


def test_floor_response_requires_large_positive_gap_and_checks_the_analysis():
    from ICESEE.applications.icepack_model.examples.idealized_pig.pace.pig_survey_watch import floor_response
    h = np.array([30., 30., 30., 30., 31.])
    y = np.array([8., 6., 5., -9., 12.])
    post = np.column_stack((h, h))
    post[1, 0] = 33.
    r = floor_response(h, np.zeros_like(h), y, np.ones_like(h), post, 30.)
    assert (r["at_bound"], r["flagged"], r["all_still_at_bound"]) == (4, 2, 1)
    assert r["share"] == pytest.approx(100/(y @ y))
    assert r["max_node"] == 0 and r["max_gap"] == 8.
    assert floor_response(h + 1, y, y, np.ones_like(h), post, 30.)["max_node"] is None
    with pytest.raises(ValueError):
        floor_response(h - 1, y, y, np.ones_like(h), post, 30.)


def test_floor_screen_matches_original_analysis_records():
    from ICESEE.scripts.benchmarks import archive_pig_first as first

    parent = {(sd, r["seed"], r["arm"], int(r["year"])): r
              for r in first.read(first.EVIDENCE/"pig-background-physics.csv")
              for sd, ex in first.CASES.items() if ex == r["experiment"]
              and r["arm"] in first.ARMS and int(r["year"]) in range(15, 66, 2)}
    rows = first.read(first.EVIDENCE/"pig-survey-floor.csv")
    assert len(rows) == len(parent) == 208
    assert {first.key(r) for r in rows} == set(parent)
    for r in rows:
        original = parent[first.key(r)]
        assert (r["observations"], r["manifest"]) == (original["observations"], original["manifest"])
        assert 0 <= int(r["all_still_at_bound"]) <= int(r["flagged"]) <= int(r["at_bound"])
        assert 0 <= float(r["share"]) < .00105
        if int(r["flagged"]):
            assert float(r["max_analysis_h"]) == pytest.approx(30., abs=1.e-9)
    assert sum(int(r["flagged"]) for r in rows) == 11


def test_long_geometry_branch_changes_only_stop_and_rank_count(monkeypatch):
    monkeypatch.setattr(prep.bg, "configuration", lambda *a, **kw: {"enkf-parameters": {}})
    def options(policy):
        return prep.configuration({}, "/new", "letkf", 137, 100, "/parent", policy)["enkf-parameters"]
    short = options("bounded_surface")
    assert short.pop("run_stop_time") == 70.
    assert short == options("bounded_long")
    assert short["pig_forecast_noise"] == "bounded_surface"
    assert prep.ranks("bounded_long") == 48
    assert all(prep.ranks(p) == 12 for p in ("replay", "trend", "bounded_surface"))


def test_local_error_contributions_and_signed_volume():
    from ICESEE.applications.icepack_model.examples.idealized_pig.pace.audit_pig_local_error import partition_error

    errors = np.array([-5., 4., 2., 3., -1.])
    weights = 1.e9*np.array([2., 1., 2., 1., 1.])
    scores = partition_error(errors, weights, 0, [2, 4])
    assert scores == dict(site_error=-5., neighbors=2, neighbor_sse=5., outside_sse=25., volume_bias_km3=0.)
    assert partition_error(-errors, weights/2, 1, [0])["site_error"] == -4.
    assert partition_error(errors+1., weights, 0, [2, 4])["volume_bias_km3"] == pytest.approx(7.)
    for invalid in ([], [1, 1], [0, 2], [2, 5], [1, -1], [1, 2, 3, 4]):
        with pytest.raises(ValueError):
            partition_error(errors, weights, 0, invalid)


def test_volume_keeps_signed_and_compensating_errors_separate():
    from ICESEE.applications.icepack_model.examples.idealized_pig.pace.audit_pig_volume import volume_error

    reference = np.array([100., 100.])
    weights = np.array([2., 1.])*1.e9
    h = np.array([[99., 103.], [99., 97.]])
    result = volume_error(h, reference, weights)
    assert result["mean_km3"] == pytest.approx(300.)
    assert result["signed_km3"] == pytest.approx(0.)
    assert result["nodal_abs_km3"] == pytest.approx(4.)
    assert result["lo_km3"] == pytest.approx(297.3)
    assert result["hi_km3"] == pytest.approx(302.7)
    assert result["h_rmse"] == pytest.approx(np.sqrt(2.5))
    with pytest.raises(ValueError):
        volume_error(h, reference, -weights)
