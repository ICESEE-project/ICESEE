"""Paired synthetic PIG experiments with an uncertain initial thickness center."""
from types import SimpleNamespace

import numpy as np
import pytest

from ICESEE.applications.icepack_model.examples.idealized_pig._analysis_safeguards import (
    validate_increment_routing,
)
from ICESEE.applications.icepack_model.examples.idealized_pig._geometry_prior import (
    geometry_prior, sample_thickness,
)
from ICESEE.applications.icepack_model.examples.idealized_pig._melt_forcing import melt_experiment_identity


@pytest.fixture
def options():
    return dict(pig_initial_thickness_sd_m=5., pig_initial_correlation_length_m=20000.,
                observation_data_file="obs.h5", execution_mode=3, base_seed=12, hThresh=30.,
                pig_analysis_state_policy="diagnostic_balance", basal_melt_forecast="estimated_depth_law",
                vec_inputs=["h", "s", "basal_melt_field"], basal_melt_prior_scale_bounds=[0, 2],
                basal_melt_bounds=[0, 120])


def test_common_background_preserves_member_anomalies_and_matches_across_filters(options):
    h = np.full(4, 500.)
    xy = np.array([[0., 0.], [50., 50.], [10000., 0.], [50000., 10000.]])
    background = dict(options, pig_sample_background=True)
    original = sample_thickness(h, xy, 5, options)
    np.testing.assert_allclose(original, [502.1028648064433, 502.13270833259, 507.61468344033,
                                          505.78654627918], rtol=0, atol=1e-10)
    shifted = sample_thickness(h, xy, 5, background)
    delta = shifted - original
    assert np.ptp(delta) > 0.1
    np.testing.assert_allclose(delta, sample_thickness(h, xy, 6, background)
                               - sample_thickness(h, xy, 6, options), rtol=0, atol=1e-12)
    order = [3, 1, 2]
    np.testing.assert_array_equal(shifted[order], sample_thickness(
        h[order], xy[order], 5, dict(background, filter_type="LETKF")))
    other = dict(options, base_seed=13)
    assert not np.allclose(delta, sample_thickness(h, xy, 5, dict(other, pig_sample_background=True))
                           - sample_thickness(h, xy, 5, other))
    margin = sample_thickness(np.array([30., 30.1, 31., 32.]), xy, 5, background)
    assert margin[0] == 30 and margin.min() >= 30


def test_background_is_opt_in_and_checked_collectively(options):
    old = melt_experiment_identity(options)
    assert old == melt_experiment_identity(dict(options, pig_sample_background=False))
    background = dict(options, pig_sample_background=True)
    assert old != melt_experiment_identity(background)
    peer = []

    def collect(item):
        peer.append(item)
        return peer

    validate_increment_routing(SimpleNamespace(allgather=collect), options)
    with pytest.raises(ValueError, match="differs across ranks"):
        validate_increment_routing(SimpleNamespace(allgather=lambda item: [item, *peer]), background)
    with pytest.raises(ValueError, match="thickness SD"):
        geometry_prior(dict(pig_sample_background=True))
    for bad in ("false", 1, None):
        with pytest.raises(ValueError, match="boolean"):
            geometry_prior(dict(options, pig_sample_background=bad))


def test_larger_displacement_is_independent_of_member_spread(options):
    opts = dict(options, pig_sample_background=True, pig_initial_thickness_sd_m=10.)
    large = dict(opts, pig_background_thickness_sd_m=100.)
    assert melt_experiment_identity(opts) != melt_experiment_identity(large)
    assert geometry_prior(dict(opts, pig_background_thickness_sd_m=10)) == geometry_prior(opts)
    xy = np.array([[0., 0.], [5000., 600.], [30000., 0.], [60000., 50000.]])
    h = np.full(len(xy), 1500.)
    def members(config):
        return np.stack([sample_thickness(h, xy, i, config) for i in range(8)])
    zero = members(dict(opts, pig_sample_background=False))
    small, big = members(opts), members(large)
    np.testing.assert_allclose(big-zero, 10*(small-zero), atol=1e-10)
    np.testing.assert_allclose(big.std(axis=0), small.std(axis=0), atol=1e-10)
    h[:] = [30., 35., 80., 150.]
    assert members(large).min() == 30.
    for invalid in (0, -1, True, np.inf, None):
        with pytest.raises(ValueError, match="background thickness"):
            geometry_prior(dict(opts, pig_background_thickness_sd_m=invalid))
    with pytest.raises(ValueError, match="background thickness"):
        geometry_prior(dict(large, pig_sample_background=False))
