"""Paired annual interpolation dates use new surveys, never interpolated data."""
import hashlib
import json

import h5py
import numpy as np
import pytest

from ICESEE.applications.icepack_model.examples.idealized_pig import _reference_generation as reader
from ICESEE.applications.icepack_model.examples.idealized_pig.pace import build_pig_annual as annual


@pytest.fixture
def surveys(tmp_path, monkeypatch):
    obs, truth = tmp_path / "obs.h5", tmp_path / "truth.h5"
    n = 17
    monkeypatch.setattr(annual, "NODES", n)
    coords = np.arange(2 * n, dtype="<f8").reshape(n, 2)
    shape = np.asarray(coords.shape, dtype="<i8").tobytes()
    years = np.arange(15, 66, 2)
    values = np.full((5 * n, 26), np.nan)
    errors = np.full_like(values.T, np.nan)
    values[3*n:4*n] = np.arange(n)[:, None] + years
    errors[:, 3*n:4*n] = 0.1
    with h5py.File(obs, "w") as f:
        f["hu_obs"], f["R"] = values, errors
        f["obs_index"], f["obs_t"] = years * 20, years.astype(float)
        f.attrs.update(dict(R_layout="observations_by_state", R_quantity="standard_deviation",
                            observation_operator="identity_state_rows", observation_calendar="synthetic",
                            observation_time_origin="synthetic-model-start",
                            observation_time_units="model_years_since_start",
                            observation_coordinate_system="synthetic-PIG-mesh",
                            observation_coordinate_units="m",
                            observation_node_coordinates_sha256=hashlib.sha256(shape + coords.tobytes()).hexdigest(),
                            observed_field_layout=json.dumps(annual.FIELDS),
                            observed_fields='["s"]', observation_units='{"s":"m"}'))
    with h5py.File(truth, "w") as f:
        state = f.create_dataset("true_state", shape=(5*n, 1641), dtype=float, fillvalue=np.nan)
        state[3*n:4*n, 320:1300:40] = np.arange(n)[:, None] + np.arange(320, 1300, 40)
    monkeypatch.setattr(annual, "OBS_SHA256", annual.digest(obs))
    monkeypatch.setattr(annual, "TRUTH_SHA256", annual.digest(truth))
    return obs, truth, coords


def test_nested_surveys_preserve_shared_columns_and_match_pig_reader(surveys, tmp_path):
    obs, truth, coords = surveys
    n, years = len(coords), np.arange(15, 66)
    output = tmp_path / "annual.h5"
    audit = annual.build(obs, truth, output)
    assert audit["sha256"] == annual.digest(output)
    assert len(audit["added_years"]) == 25
    with h5py.File(output) as f, h5py.File(obs) as original:
        assert set(f) == {"hu_obs", "R", "obs_index", "obs_t"}
        assert dict(f.attrs) == dict(original.attrs)
        opts = dict(observed_params=["s"], vec_inputs=annual.FIELDS,
                    num_state_vars=3, num_param_vars=2, observation_expected_units={"s": "m"},
                    _observation_coordinates=coords, obs_t=years, t=np.arange(1641)/20,
                    number_obs_instants=51, **{k: f.attrs[k] for k in (
                        "observation_calendar", "observation_time_origin",
                        "observation_coordinate_system", "observation_coordinate_units")})
        reader.validate_external_observation_artifact(f, opts, 5*n, years * 20)
        for key in f:
            data = f[key][:, ::2] if key == "hu_obs" else f[key][::2]
            assert data.tobytes() == original[key][:].tobytes()
        assert np.count_nonzero(~np.isnan(f["hu_obs"][:])) == n * 51
        assert np.count_nonzero(~np.isnan(f["R"][:])) == n * 51
        for j in range(1, 51, 2):
            rng = np.random.Generator(np.random.PCG64([annual.SEED, int(years[j])]))
            expected = np.arange(n) + years[j]*20 + rng.normal(0., 0.1, n)
            np.testing.assert_array_equal(f["hu_obs"][3*n:4*n, j], expected)
            np.testing.assert_array_equal(f["R"][j, 3*n:4*n], 0.1)
    with pytest.raises(FileExistsError):
        annual.build(obs, truth, output)
    assert annual.digest(output) == audit["sha256"]


def test_refuse_changed_inputs_and_incomplete_truth(surveys, tmp_path, monkeypatch):
    obs, truth, _ = surveys
    output = tmp_path / "annual.h5"
    with h5py.File(truth, "r+") as f:
        f["true_state"][3*annual.NODES, 320] = np.nan
    with pytest.raises(ValueError, match="hash mismatch"):
        annual.build(obs, truth, output)
    monkeypatch.setattr(annual, "TRUTH_SHA256", annual.digest(truth))
    with pytest.raises(ValueError, match="nonfinite"):
        annual.build(obs, truth, output)
    assert set(tmp_path.iterdir()) == {obs, truth}
