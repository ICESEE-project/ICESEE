"""Offline fixed-depth melt diagnostics on independent synthetic examples."""
import numpy as np
import pytest

from ICESEE.applications.icepack_model.examples.idealized_pig.pace.pig_melt_fidelity import melt_fidelity


def grid():
    xy = np.array([(x, y) for x in range(12) for y in range(5)], dtype=float) * 1000
    depth = np.tile([415., 450., 475., 500., 600.], 12)
    target = np.tile([0., 0., 40., 80., 80.], 12)
    return target, depth, xy


def test_scalar_law_and_spatial_holdout():
    target, depth, xy = grid()
    members = np.column_stack((target*.75, target*1.25))
    scores = melt_fidelity(members, target, depth, xy, floating=np.ones_like(depth))
    assert scores["reference_amplitude"] == scores["forecast_amplitude"] == 80
    assert scores["mixed_error_fraction"] is None
    assert scores["cv_folds"] == 4 and scores["cv_nodes"] == 60
    for k in ("cv_scalar_rmse", "cv_spatial_rmse", "reference_scalar_rmse",
              "forecast_profile_rmse", "melt_rmse"):
        assert scores[k] < 1e-10
    assert scores["cv_warm_rmse"] > 5
    spatial = target*(1 + xy[:, 0]/20000 - xy[:, 1]/10000)
    scores = melt_fidelity(members, spatial, depth, xy)
    assert scores["cv_spatial_rmse"] < 1e-10 < scores["cv_scalar_rmse"]
    assert scores["reference_scalar_rmse"] > 1
    # A localized deviation on the last held-out band must survive scoring.
    spatial[xy[:, 0] >= 9000] *= 2
    assert melt_fidelity(members, spatial, depth, xy)["cv_spatial_rmse"] > 10


def test_activity_rate_and_profile_are_distinct():
    target, depth, xy = grid()
    members = np.column_stack((target, target))
    members[2, 0] = 0
    scores = melt_fidelity(members, target, depth, xy)
    assert scores["mixed_error_fraction"] == 1
    assert scores["activity_only_rmse"] == pytest.approx(20/np.sqrt(len(target)))
    assert scores["amplitude_only_rmse"] == 0
    members[2, 1] = 0
    assert melt_fidelity(members, target, depth, xy)["mismatch_error_fraction"] == 1
    members = np.column_stack((target, target*0))
    scores = melt_fidelity(members, target, depth, xy, member_floating=np.ones_like(members))
    assert scores["zero_amplitude_members"] == 1
    assert scores["activity_only_rmse"] == 0
    assert scores["amplitude_only_rmse"] == scores["melt_rmse"]
    assert scores["amplitude_bias"] == -40
    members[2, 0] += .03
    assert melt_fidelity(members, target, depth, xy)["forecast_profile_rmse"] > 0
    warm = np.tile([24., 80., 80., 80., 80.], 12)[:, None]
    assert melt_fidelity(warm, target, depth, xy, profile="warm")["forecast_profile_rmse"] < 1e-10


def test_invalid_or_unidentifiable_inputs():
    target, depth, xy = grid()
    empty = np.zeros_like(target[:, None])
    scores = melt_fidelity(empty, target, depth, xy*0)
    assert scores["cv_folds"] == 0 and scores["cv_spatial_rmse"] is None
    assert scores["forecast_amplitude"] == 0
    with pytest.raises(ValueError, match="unidentifiable"):
        melt_fidelity(empty, target*0, depth, xy)
    with pytest.raises(ValueError, match="binary"):
        melt_fidelity(empty, target, depth, xy, floating=depth)
    for bad in (target, empty[1:], empty-1, empty+np.nan):
        with pytest.raises(ValueError, match="Invalid"):
            melt_fidelity(bad, target, depth, xy)
