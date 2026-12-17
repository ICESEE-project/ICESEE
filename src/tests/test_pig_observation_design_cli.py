"""The PIG observation-design example can run directly against saved truth."""

import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

import h5py
import numpy as np
import yaml


def test_pig_design_generates_track_observations_from_closed_truth(tmp_path):
    repo = Path(__file__).resolve().parents[2]
    example = repo / "applications/icepack_model/examples/idealized_pig"
    design = example / "observation_design.yaml"
    nodes = 49
    fields = ["h", "u", "v", "s", "basal_melt_field"]
    std = [5.0, 0.5, 0.75, 0.1, 0.1]
    physical = {"num_years": 82, "timesteps_per_year": 0.05, "nt": 1640}
    original = {
        "modeling-parameters": physical,
        "enkf-parameters": {
            "vec_inputs": fields, "observed_params": ["s"], "sig_obs": std,
            "observation_times": [15], "seed": 19,
        },
    }
    params = tmp_path / "truth.yaml"
    params.write_text(yaml.safe_dump(original))
    truth = tmp_path / "true_nurged_states.h5"
    with h5py.File(truth, "w") as handle:
        rows = np.arange(len(fields) * nodes)
        handle["true_state"] = rows[:, None] + np.arange(1641) / 20
    before = hashlib.sha256(truth.read_bytes()).hexdigest()
    # Match the ICESEE package import used by installed and source checkouts.
    (tmp_path / "ICESEE").symlink_to(repo, target_is_directory=True)
    output = tmp_path / "reference"

    def generate(config_flag, config_path, target):
        result = subprocess.run(
            [sys.executable, "-m", "ICESEE.scripts.data_management.regenerate_observations",
             config_flag, str(config_path), "--truth-params", str(params),
             "--truth", str(truth), "--output", str(target)],
            cwd=tmp_path, env={**os.environ, "PYTHONPATH": str(tmp_path)},
            capture_output=True, text=True,
        )
        assert result.returncode == 0, result.stderr

    generate("--design", design, output)
    resolved = yaml.safe_load((output / "params.yaml").read_text())
    settings = resolved["enkf-parameters"]
    assert resolved["modeling-parameters"] == physical
    assert "observation_times" not in settings
    assert settings["base_seed"] == 42
    assert settings["seed"] == 19
    assert (output / "true_nurged_states.h5").samefile(truth)
    assert yaml.safe_load(params.read_text()) == original

    dates = np.r_[np.arange(5, 31, 5), np.arange(51, 83)]
    expected = np.zeros((len(fields), nodes, len(dates)), dtype=bool)
    for f, node_ids in {"s": [0, 12, 48], "u": [12, 48], "v": [12, 48]}.items():
        active = dates != (51 if f == "s" else 5)
        expected[fields.index(f)][np.ix_(node_ids, active)] = True

    with h5py.File(output / "synthetic_obs.h5", "r") as obs:
        np.testing.assert_array_equal(obs["obs_t"][:], dates)
        np.testing.assert_array_equal(obs["obs_index"][:], dates * 20)
        np.testing.assert_array_equal(json.loads(obs.attrs["observed_fields"]), ["s", "u", "v"])
        assert obs.attrs["synthetic_observation_seed"] == 2000045
        values = obs["hu_obs"][:].reshape(expected.shape)
        sigma = obs["R"][:].T.reshape(expected.shape)
        np.testing.assert_array_equal(np.isfinite(values), expected)
        np.testing.assert_array_equal(np.isfinite(sigma), expected)
        for i in range(len(fields)):
            np.testing.assert_array_equal(sigma[i][expected[i]], std[i])

    # Running from the frozen settings must reproduce the same noise realization.
    repeat = tmp_path / "repeat"
    generate("--params", output / "params.yaml", repeat)
    with h5py.File(repeat / "synthetic_obs.h5", "r") as obs:
        np.testing.assert_array_equal(obs["hu_obs"][:].reshape(expected.shape), values)
    assert hashlib.sha256(truth.read_bytes()).hexdigest() == before
