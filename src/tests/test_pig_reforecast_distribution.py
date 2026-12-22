"""Evaluate empirical ensemble scores against an independent pairwise calculation."""

import numpy as np
import pytest

from ICESEE.applications.icepack_model.examples.idealized_pig.pace.audit_pig_reforecast import (
    distribution, replay_check, FIELDS,
)


def test_crps_against_pairwise_definition():
    x = np.random.default_rng(2).normal(size=(31, 48))
    x[:5] = 0
    y = np.linspace(-2., 2., len(x))
    pair = np.abs(x[:, :, None]-x[:, None, :]).mean()
    scores = distribution(x, y)
    assert scores["crps"] == pytest.approx(np.abs(x-y[:, None]).mean() - pair/2.)
    assert scores["constant_fraction"] == pytest.approx(5/31)
    assert scores == distribution(x[:, ::-1], y)
    assert scores["crps"] == pytest.approx(distribution(x+20, y+20)["crps"])


def test_ties_and_missed_intervals():
    state = np.ones((2, 48))
    scores = distribution(state, np.array([1., 5.]))
    assert scores == dict(coverage90=.5, width90=0., crps=2., constant_fraction=1.)
    with pytest.raises(ValueError):
        distribution(state, np.array([1., np.nan]))
    fields = {k: state for k in FIELDS}
    assert replay_check(fields, dict(fields, s=state+.5))["s"] == .5


def test_melt_regions_are_fixed_by_reference():
    from ICESEE.applications.icepack_model.examples.idealized_pig.pace.audit_pig_melt_coverage import regional_melt

    reference = np.array([1., 2., 0., 0., 0.])
    members = np.array([[0., 0.], [0., 4.], [1., 1.], [0., 3.], [0., 0.]])
    active, inactive = regional_melt(members, reference)
    assert active["nodes"] == 2 and inactive["nodes"] == 3
    assert active["brier"] == pytest.approx(1.25/2)
    assert inactive["brier"] == pytest.approx(1.25/3)
    assert active["wrong_nodes"] == inactive["wrong_nodes"] == 1
    assert active["coverage90"] == .5 and inactive["coverage90"] == pytest.approx(1/3)
    assert (2*active["rmse"]**2 + 3*inactive["rmse"]**2)/5 == pytest.approx(
        np.mean((members.mean(axis=1)-reference)**2))
    with pytest.raises(ValueError, match="reference regions"):
        list(regional_melt(members, np.zeros_like(reference)))
