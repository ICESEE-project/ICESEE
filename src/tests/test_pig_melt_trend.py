"""Causal melt estimation on changing geometry and across restarts."""
from types import SimpleNamespace

import numpy as np
import pytest

from ICESEE.applications.icepack_model.examples.idealized_pig import _melt_forcing as melt
from ICESEE.src.tests.test_pig_estimated_melt_routing import Field, field, load_functions, options


def settings(**changes):
    opts = dict(options(), Nens=3, basal_melt_amplitude_trend=0.,
                basal_melt_trend_window=6, basal_melt_trend_limit=3.)
    opts["basal_melt_forecast"] = "estimated_depth_law"
    opts.update(changes)
    return opts


def test_trend_only_changes_subsequent_forecasts_and_survives_restart():
    opts = settings()
    policy = melt.trend_settings(opts)
    history = []
    for year in range(15, 30, 2):
        mean = 21 + 1.5 * (year - 15) + (45 if year == 23 else 0)
        world = SimpleNamespace(allgather=lambda p: [{2: mean}, p, {1: mean + 1}, p])
        history = melt.update_melt_history(world, {0: mean - 1}, year, history, opts)
        assert melt.learned_melt_trend(history, policy) == (0 if year < 19 else 1.5)
    assert len(history) == 6
    restart = melt.restore_melt_history({"melt_amplitude_history": history}, range(15, 30, 2), opts)
    opts["_learned_melt_trend"] = melt.learned_melt_trend(restart, policy)
    assert melt.advance_melt_amplitude(40, 2, 0, opts) == 20
    assert melt.advance_melt_amplitude(40, 2, 2, opts) == 23
    assert melt.advance_melt_amplitude(40, 2, 100, opts) == 120
    assert melt.learned_melt_trend([[0, 20], [1, 10], [2, 0]], policy) == -3
    assert melt.learned_melt_trend([[0, 20], [1, 40], [2, 80]], policy) == 3
    with pytest.raises(ValueError, match="increasing"):
        melt.learned_melt_trend(history + [history[-1]], policy)


@pytest.mark.parametrize("history", [[], [[13, 10]], [[15, float("nan")]], [[15, 121]], [[15, None]]])
def test_restart_rejects_incompatible_history(history):
    with pytest.raises(ValueError, match="restart"):
        melt.restore_melt_history({"melt_amplitude_history": history}, [15], settings())


@pytest.mark.parametrize("peers", [[{0: 10, 1: 11}], [{0: 10, 1: 11, 2: 12}, {1: 9}],
                                   [{0: 10, 1: 11, 2: np.nan}]])
def test_requires_consistent_complete_ensemble(peers):
    with pytest.raises(ValueError):
        melt.update_melt_history(SimpleNamespace(allgather=lambda _: peers), {}, 15, [], settings())


@pytest.mark.parametrize("change", [
    dict(execution_mode=2), dict(basal_melt_forecast="estimated_field"),
    dict(basal_melt_trend_window=2), dict(basal_melt_trend_limit=np.inf),
    dict(basal_melt_amplitude_trend=1.), dict(use_store_streaming_analysis=True),
    dict(analysis_enabled=False), dict(diagnostic_fork_checkpoint="parent"),
])
def test_rejects_ambiguous_or_unsupported_trend(change):
    with pytest.raises(ValueError):
        melt.trend_settings(settings(**change))


def test_forecast_identity_depends_on_policy_not_history():
    key = melt.melt_experiment_identity(settings())
    assert key == melt.melt_experiment_identity(settings(_learned_melt_trend=2.0))
    assert key != melt.melt_experiment_identity(settings(basal_melt_trend_window=4))
    assert melt.trend_settings(options()) is None


@pytest.mark.parametrize("before,after", [([1, 0, 0], [1, 1, 1]), ([1, 1, 1], [0, 0, 1]),
                                          ([1, 0, 0], [0, 1, 1])])
def test_remap_fits_previous_support_then_assigns_new_floating_ice(before, after):
    class Scalar(Field):
        def __mul__(self, other):
            return self.values * other.values

    def nominal(opts, step, mask, Q, s, h, **kw):
        model = Scalar(Q)
        model.values[:] = 12 * np.array(mask)
        return model, 12

    ns = dict(__package__=melt.__package__, np=np, Function=Scalar, dx=np.array([1., 2., 3.]),
              assemble=np.sum, BasalMeltRate=nominal, EXPERIMENT_WRONG="wrong",
              _recompute_floating=lambda ctx, s: s.values)
    load_functions("_icepack_model.py", {"depth_law_melt", "project_depth_law_melt"}, ns)
    load_functions("_icepack_native.py", {"_remap_depth_law"}, ns)
    layout = SimpleNamespace(owned_size=6, local_slice={"h": slice(3), "s": slice(3, 6)}.get)
    analyzed = Scalar((3,))
    analyzed.values[:] = 40 * np.array(before)
    state = SimpleNamespace(registry=SimpleNamespace(layout=layout), basal_melt=analyzed)
    args = (SimpleNamespace(Q=(3,)), after, field(after), field([100] * 3), 10, settings())
    result, amplitude = ns["_remap_depth_law"](state, np.r_[[100] * 3, before], *args)
    assert amplitude == 40
    np.testing.assert_array_equal(result.values, 40 * np.array(after))
    with pytest.raises(ValueError, match="geometry"):
        ns["_remap_depth_law"](state, None, *args)
    with pytest.raises(ValueError, match="unidentifiable"):
        ns["_remap_depth_law"](state, np.zeros(6), *args)
