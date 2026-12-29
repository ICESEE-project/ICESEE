"""Forecast-only treatment must leave the original AR sequence reproducible."""

from types import SimpleNamespace

import numpy as np
import pytest
from mpi4py import MPI

from ICESEE.applications.icepack_model.examples.idealized_pig import _reforecast as rf
from ICESEE.src.tests.test_centered_melt_noise import adapter, settings


def config(policy, **changes):
    opts = settings(pig_center_melt_noise=False, basal_melt_forecast="estimated_depth_law",
                    pig_forecast_noise=policy, pig_reforecast_checkpoint="parent",
                    observation_data_file="external.h5", basal_melt_trend_window=6, nt=420)
    return dict(opts, **changes)


def make_noise(policy, start=4):
    return rf.ReforecastNoise(object(), topology=SimpleNamespace(spatial_comm=MPI.COMM_SELF),
                              canonical_rows=np.arange(10), reference_coords=np.zeros((2, 2)),
                              icesee_kwargs=config(policy), start=start)


def test_replay_and_quarter_scale():
    canonical = adapter(pig_center_melt_noise=False)
    replay, reduced = make_noise("replay"), make_noise("reduced")
    try:
        for k in range(10):
            for m in (1, 0):
                parent = canonical._increment(m, k, {})
                if k >= 4:
                    np.testing.assert_array_equal(replay._increment(m, k, {}), parent)
                    np.testing.assert_array_equal(reduced._increment(m, k, {}), parent * .25)
    finally:
        canonical.close()


@pytest.mark.parametrize("policy", ["stationary", "replay", "reduced"])
def test_reforecast_restarts(policy):
    run = make_noise(policy)
    with pytest.raises(ValueError):
        run._increment(2, 3, {})
    for k in range(4, 25):
        expected = run._increment(2, k, {})
    np.testing.assert_array_equal(make_noise(policy)._increment(2, 24, {}), expected)
    with pytest.raises(ValueError):
        run._increment(2, 24, {})


def test_stationary_calibration_and_residual():
    run = make_noise("stationary")
    sd = rf.integrated_sd(.05, run.alpha, 40)
    assert sd == pytest.approx(1.716, abs=.001)
    assert rf.integrated_sd(.05, run.alpha, 340) == pytest.approx(7.746, abs=.001)
    assert run.level_sd * np.sqrt(1-run.alpha**80) == pytest.approx(sd)
    total = np.zeros(10)
    for k in range(4, 344):
        total += run._increment(0, k, {})
        assert not total[:8].any()
        np.testing.assert_allclose(total[8:], run.level_sd * run._melt_ar[0], atol=1.e-14)


def test_parent_must_be_final_analysis(tmp_path, monkeypatch):
    path = tmp_path / "parent"
    path.mkdir()
    (path / "manifest.json").write_text("{}")
    opts = config("stationary", t=np.arange(421)*.05, data_path=tmp_path / "child",
                  pig_reforecast_checkpoint=path)
    steps = [1, 4, 7]
    meta = dict(completed_step=7, next_step=8, nt=420, model_time=.4, did_analysis=True,
                analysis_events_completed=3, schedule_digest=rf.schedule_digest(420, steps))
    monkeypatch.setattr(rf, "validate_distributed_checkpoint", lambda *a, **kw: {"metadata":meta})
    plan = rf.reforecast_plan(rf.parent_state(opts, "parent-run", steps))
    assert plan.resumed and plan.analyses_completed == 3 and plan.start_step == 8
    with pytest.raises(ValueError, match="last accepted"):
        rf.parent_state(opts, "parent-run", steps+[12])
    with pytest.raises(ValueError, match="separate"):
        rf.parent_state(dict(opts, data_path=path), "parent-run", steps)
    with pytest.raises(ValueError):
        rf.reforecast_policy(dict(opts, pig_center_melt_noise=True))


def test_fitted_residual_composes_over_substeps_and_restarts():
    history = [[61., 72.], [63., 74.2], [65., 76.]]
    fitted = rf.estimate_residual(history, 1., 2.)
    assert fitted[2] == pytest.approx(.2/np.sqrt(2*(1-np.exp(-1.))))
    o = config("fitted", _fitted_melt_residual=fitted, _learned_melt_trend=1.)

    def advance(x, time, dt):
        return rf.relax_amplitude(x, time, dt, o) + dt

    assert advance(76., 65., .05) == pytest.approx(76.05)
    assert advance(78., 65., 2.) == pytest.approx(78.+2.*np.exp(-1.))
    assert advance(advance(78., 65., 1.), 66., 1.) == pytest.approx(advance(78., 65., 2.))

    def adapter():
        return rf.ReforecastNoise(object(), topology=SimpleNamespace(spatial_comm=MPI.COMM_SELF),
                                  canonical_rows=np.arange(10), reference_coords=np.zeros((2, 2)),
                                  icesee_kwargs=o, start=4)
    run = adapter()
    for k in range(4, 17):
        value = run._increment(0, k, {})
    np.testing.assert_array_equal(value, adapter()._increment(0, 16, {}))
    with pytest.raises(ValueError, match="unidentifiable"):
        rf.estimate_residual([[61., 72.], [63., 74.], [65., 76.]], 1., 2.)


def test_member_trends_gls_scale_and_restart():
    history = [[55+2*i, 30+2*i] for i in range(6)]
    opts = config("trend", basal_melt_trend_limit=3., Nens=48)
    slopes = rf.member_trends(history, .95, .2, opts)
    np.testing.assert_array_equal(slopes, rf.member_trends(history, .95, .2, opts))
    assert np.mean(slopes) == pytest.approx(.95)
    # Independent prewhitened least squares design, first residual stationary.
    x = np.column_stack((np.ones(6), np.arange(55., 66., 2.)))
    a = np.exp(-1)
    x[1:] = (x[1:] - a*x[:-1])/np.sqrt(1.-a*a)
    assert np.std(slopes, ddof=1) == pytest.approx(.2*np.linalg.norm(np.linalg.pinv(x)[1]))
    other = rf.member_trends(history, .95, .2, dict(opts, base_seed=211))
    assert not np.array_equal(other, slopes)
    np.testing.assert_array_equal(np.sort(other), np.sort(slopes))
    near = rf.member_trends(history, 2.99, .2, opts)
    assert near.max() <= 3. and near.mean() == pytest.approx(2.99)
    with pytest.raises(ValueError, match="bounded"):
        rf.member_trends(history, 3., .2, opts)


def test_surface_band_handles_transition_and_replay():
    from ICESEE.applications.icepack_model.examples.idealized_pig._surface_band import thickness_shift
    # Grounded, floating, straddling flotation, within band, below floor.
    h = np.array([100., 70., 300., 80., 40.])
    z = np.array([20., -400., -90., -20., -40.])
    survey = np.array([115., 15., 10., 60., -20.])
    delta = thickness_shift(h, z, survey, np.ones(5), .1, 30.)
    np.testing.assert_allclose(h+delta, [98., 120., 103., 80., 30.])
    with pytest.raises(ValueError):
        thickness_shift(h, z, survey, np.zeros(5), .1, 30.)
    with pytest.raises(ValueError):
        thickness_shift(h, z[:1], survey, np.ones(5), .1, 30.)
    with pytest.raises(ValueError):
        rf.reforecast_policy(config("bounded_surface"))
    opts = config("bounded_surface", pig_analysis_state_policy="diagnostic_balance",
                  basal_melt_spatial_policy="fixed_initial_depth", observed_params=["s"])
    projected = rf.ReforecastNoise(object(), topology=SimpleNamespace(spatial_comm=MPI.COMM_SELF),
                                   canonical_rows=np.arange(10), reference_coords=np.zeros((2, 2)),
                                   icesee_kwargs=opts, start=4)
    control = make_noise("replay")
    for k in range(4, 11):
        np.testing.assert_array_equal(control._increment(1, k, {}), projected._increment(1, k, {}))


def test_surface_audit_distinguishes_clipping_and_infeasible_bands():
    from ICESEE.applications.icepack_model.examples.idealized_pig.pace.audit_pig_surface_band import metrics
    h = np.array([[30., 70.], [40., 40.]])
    # First mean would move from 50 to 40. One member then falls below 30.
    # Second survey is incompatible with even the minimum thickness.
    r = metrics(h, np.zeros(2), np.array([37., 20.]), np.ones(2), .1, np.array([2., 3.]), 30.)
    assert r["nodes"] == r["outside_after"] == 2
    assert r["clipped"] == r["impossible"] == r["outside_feasible"] == 1
    assert r["min_raw_h"] == 20.
    assert r["volume_km3"] == pytest.approx(-40.e-9)
    assert r["clipping_km3"] == pytest.approx(10.e-9)


def test_bounded_band_preserves_member_spread_at_the_floor():
    from ICESEE.applications.icepack_model.examples.idealized_pig._surface_band import bounded_shift
    from ICESEE.applications.icepack_model.examples.idealized_pig.pace.audit_pig_surface_band import metrics
    h = np.array([[30., 70.], [40., 54.], [50., 80.]])
    shift = bounded_shift(np.array([-10., -22., 5.]), h.min(axis=1), 30.)
    corrected = h+shift[:, None]
    np.testing.assert_array_equal(shift, [0., -10., 5.])
    assert corrected.min() == 30.
    np.testing.assert_array_equal(h.std(axis=1), corrected.std(axis=1))
    with pytest.raises(ValueError):
        bounded_shift(shift, h.min(axis=1)-1., 30.)
    with pytest.raises(ValueError):
        rf.reforecast_policy(config("surface_band"))
    r = metrics(h, np.zeros(3), np.array([37., 30., 73.]), np.ones(3), .1,
                np.ones(3), 30., bounded=True)
    assert r["limited"] == r["outside_after"] == 2 and r["clipped"] == 0
