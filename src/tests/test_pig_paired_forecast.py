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
    from ICESEE.applications.icepack_model.examples.idealized_pig.pace.pig_survey_watch import persistence
    out = persistence([[1, -2], [-1, -2]])
    assert out["persistent_fraction"] == pytest.approx(4/5)
    assert out["persistent_rms"] == pytest.approx(np.sqrt(2))
    assert out["worst_node"] == 1 and out["worst_signed"] == -2 and out["largest_share"] == 1
    assert persistence(np.zeros((3, 2)))["persistent_fraction"] == 0
    with pytest.raises(ValueError):
        persistence([[1., 2.]])
