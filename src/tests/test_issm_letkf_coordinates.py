"""ISSM LETKF must use the mesh's native physical vertex order."""

import h5py
import numpy as np
import pytest

from applications.issm_model.issm_utils._coordinates import get_issm_node_coordinates
from src.utils.filter_policy import validate_filter_selection


def _policy(**changes):
    settings = dict(model_name="issm", execution_mode=3, filter_type="LETKF",
                    observation_error_model="diagonal", localization_flag=True,
                    localization_radius=15000.0, Nens=2,
                    letkf_node_coordinates_source="mesh_idxy_0")
    settings.update(changes)
    return settings


def test_issm_accepts_explicit_mesh_coordinate_provider_only():
    settings = _policy()
    validate_filter_selection(settings)
    assert settings["filter_type"] == "LETKF"
    with pytest.raises(NotImplementedError, match="physical native nodal coordinates"):
        validate_filter_selection(_policy(letkf_node_coordinates_source=None))
    with pytest.raises(ValueError, match="Choose one"):
        validate_filter_selection(_policy(letkf_node_coordinates=np.zeros((2, 2))))


def test_mesh_provider_preserves_native_vertex_order_and_rejects_bad_ids(tmp_path):
    path = tmp_path / "data"
    path.mkdir()
    mesh = path / "mesh_idxy_0.h5"
    with h5py.File(mesh, "w") as f:
        f["fric_x"] = [4000.0, 2000.0, 8000.0]
        f["fric_y"] = [10.0, 20.0, 30.0]
        f["fric_idx"] = [1, 2, 3]
    np.testing.assert_array_equal(
        get_issm_node_coordinates(dict(icesee_path=str(tmp_path), data_path="data")),
        [[4000.0, 10.0], [2000.0, 20.0], [8000.0, 30.0]],
    )
    with h5py.File(mesh, "r+") as f:
        f["fric_idx"][:] = [2, 1, 3]
    with pytest.raises(ValueError, match="native vertex order"):
        get_issm_node_coordinates(dict(icesee_path=str(tmp_path), data_path="data"))
