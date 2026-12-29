"""Shared perturbation streams across annual and biennial PIG EnKF schedules."""
import pytest

from ICESEE.applications.icepack_model.examples.idealized_pig._reference_generation import (
    observation_perturbation_streams,
)


def options(ids):
    return dict(filter_type="EnKF", enkf_observation_error_mode="stochastic_R",
                observation_perturbation_stream_ids=ids, base_seed=137)


def test_shared_surveys_keep_their_original_rng_streams():
    prior, suffix = observation_perturbation_streams({}, 26)
    assert suffix == ""
    assert list(prior) == list(range(1, 27))
    ids = [i // 2 + (27 if i % 2 else 1) for i in range(51)]
    annual, suffix = observation_perturbation_streams(options(ids), 51)
    assert annual[::2] == tuple(prior)
    assert not set(annual[1::2]).intersection(prior)
    assert suffix


def test_stream_order_and_seed_are_pinned_on_resume():
    original = options([1, 3, 2])
    streams, suffix = observation_perturbation_streams(original, 3)
    assert observation_perturbation_streams(original, 3) == (streams, suffix)
    assert observation_perturbation_streams(options([1, 2, 3]), 3)[1] != suffix
    assert observation_perturbation_streams(dict(original, base_seed=211), 3)[1] != suffix


@pytest.mark.parametrize("ids", [
    None, "12", (1, 2), [], [1], [1, 2, 3], [1, 1], [1, 0], [1, -1],
    [True, 2], [1, 2.0], [1, "2"], [1, [2]],
])
def test_invalid_streams_fail_before_sampling(ids):
    with pytest.raises(ValueError, match="observation_perturbation_stream_ids"):
        observation_perturbation_streams(options(ids), 2)


@pytest.mark.parametrize("override", [
    {"filter_type": "LETKF"}, {"enkf_observation_error_mode": "legacy_prior_anomalies"},
])
def test_only_stochastic_enkf_consumes_explicit_streams(override):
    with pytest.raises(ValueError, match="stochastic_R"):
        observation_perturbation_streams(dict(options([1, 2]), **override), 2)
    assert observation_perturbation_streams(override, 2)[1] == ""
