"""Frozen observation settings for native PIG reference reuse."""

import pytest
import yaml

from ICESEE.applications.icepack_model.examples.idealized_pig._melt_forcing import validate_reference_config


def test_cached_irregular_times_accept_equivalent_seeds_and_ignore_regular_window(tmp_path):
    reference = tmp_path / "reference"
    reference.mkdir()
    for name in ("true_nurged_states.h5", "synthetic_obs.h5"):
        (reference / name).touch()
    original = {
        "num_years": 82,
        "timesteps_per_year": 0.05,
        "observation_times": [2.0, 82.0],
        "sig_obs": [1.0],
        "vec_inputs": ["s"],
        "observed_params": ["s"],
        "seed": 1,
    }
    params = reference / "params.yaml"
    params.write_text(yaml.safe_dump({"enkf-parameters": original}))
    resolved = dict(original, reference_data_path=str(reference), reference_params_file=str(params),
                    data_path=str(tmp_path / "output"), obs_max_time=65, freq_obs=2,
                    obs_start_time=15, base_seed=42)
    validate_reference_config(resolved)
    with pytest.raises(ValueError, match="coverage"):
        validate_reference_config(dict(resolved, observation_times=[2.0, 81.0]))
    with pytest.raises(ValueError, match="synthetic_observation_seed"):
        validate_reference_config(dict(resolved, synthetic_observation_seed=9))


def test_resume_refuses_to_replace_existing_mismatched_or_partial_references(tmp_path):
    import h5py
    import numpy as np
    from ICESEE.applications.icepack_model.examples.idealized_pig._reference_generation import existing_references_match

    obs = tmp_path / "synthetic_obs.h5"
    truth = tmp_path / "true_nurged_states.h5"
    options = dict(synthetic_obs_file=obs, true_nurged_file=truth, nt=2,
                   number_obs_instants=1, synthetic_observation_seed=99)
    assert not existing_references_match(options, 3)
    with h5py.File(truth, "w") as f:
        f["true_state"] = np.zeros((3, 3))
    with pytest.raises(FileNotFoundError):
        existing_references_match(options, 3)
    with h5py.File(obs, "w") as f:
        f["hu_obs"] = np.ones((3, 1))
        f["R"] = np.ones((1, 3))
        f.attrs["synthetic_observation_seed"] = 99
    original = [path.read_bytes() for path in (truth, obs)]
    assert existing_references_match(options, 3)
    with pytest.raises(ValueError, match="seed"):
        existing_references_match(dict(options, synthetic_observation_seed=100), 3)
    with pytest.raises(ValueError, match="time grid"):
        existing_references_match(dict(options, nt=5), 3)
    assert [path.read_bytes() for path in (truth, obs)] == original
