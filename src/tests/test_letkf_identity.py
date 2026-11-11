"""Checkpoint identity must reject changed LETKF physics or analysis policy."""

from copy import deepcopy

import numpy as np

from src.parallelization.letkf_runtime import letkf_identity


def test_letkf_checkpoint_identity_covers_time_noise_and_controls():
    settings = {
        "Nens": 2,
        "observation_error_model": "diagonal",
        "letkf_taper": "gaspari_cohn",
        "localization_radius": 15000.0,
        "vec_inputs": ["Thickness", "Surface", "Vx", "Vy", "bed", "coefficient"],
        "observed_vars": ["Surface", "Vx", "Vy"],
        "error_R": np.ones((2, 12)),
        "letkf_node_coordinates": np.array([[0.0, 0.0], [1000.0, 0.0]]),
        "t": np.array([0.0, 0.2, 0.4]),
        "sig_Q": [1.0] * 6,
        "base_seed": 42,
        "analysis_increment_limits": {"coefficient": 300.0},
        "analysis_relaxation_factor": 0.7,
        "geometry_projection_mode": "preserve_surface",
        "_inversion_requested": True,
        "inversion_flag": False,
        "inversion_start_time": 0.4,
    }
    baseline = letkf_identity(settings)
    for key, value in (
        ("Nens", 3),
        ("t", np.array([0.0, 0.25, 0.5])),
        ("sig_Q", [2.0] * 6),
        ("analysis_increment_limits", {"coefficient": 200.0}),
        ("geometry_projection_mode", "preserve_thickness"),
        ("inversion_start_time", 0.2),
    ):
        modified = deepcopy(settings)
        modified[key] = value
        assert letkf_identity(modified) != baseline, key
    settings["inversion_flag"] = True
    assert letkf_identity(settings) == baseline
