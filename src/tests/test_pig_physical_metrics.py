"""Reference-order physical diagnostics for the paired PIG experiment."""
import hashlib
from pathlib import Path

import numpy as np
import pytest

from ICESEE.applications.icepack_model.examples.idealized_pig.pace.pig_physical_metrics import (
    geometry, physical_metrics,
)


def test_velocity_and_member_balance():
    fields = dict(h=[[10., 30.]], s=[[1., 10.]], u=[[3., -3.]], v=[[4., -4.]])
    target = dict(h=[10.], s=[1.], u=[3.], v=[4.])
    result = physical_metrics(fields, target, bed=[-20.], freeboard=.1)
    assert result["velocity_rmse"] == 5 and result["speed_rmse"] == 0
    assert result["h_rmse"] == result["h_bias"] == 10
    assert result["h_spread"] == pytest.approx(np.sqrt(200))
    # Both members are balanced, but the surface of their mean thickness is 2.
    assert result["surface_balance_rms"] == result["reference_surface_balance_rms"] == 0
    bad = dict(fields, s=[[1., 12.]])
    assert physical_metrics(bad, target, bed=[-20.], freeboard=.1)["surface_balance_rms"] == pytest.approx(np.sqrt(2))
    with pytest.raises(ValueError, match="collocated"):
        physical_metrics(dict(fields, u=[[np.nan, 3]]), target)
    with pytest.raises(ValueError, match="collocated"):
        physical_metrics(fields, dict(target, h=[[10.]]))


def test_threshold_distance_and_missing_crossings():
    coords = np.column_stack((np.arange(4)*100., np.zeros(4)))
    opts = dict(coordinates=coords, edges=[[0, 1], [1, 2], [2, 3]], margin=lambda s: s+1.)
    x = np.arange(4.)-2.
    target = dict.fromkeys(("h", "u", "v", "s"), x)
    fields = {k: (x-.5)[:, None] for k in target}
    # The reference margin is exactly zero on node 1, hence not floating.
    stats = physical_metrics(fields, target, **opts)
    assert stats["reference_floating_nodes"] == 1 and stats["floating_nodes"] == 2
    assert stats["floating_mismatch_fraction"] == .25
    assert stats["gl_distance_m"] == pytest.approx(50)
    assert stats["gl_h_mse_fraction"] == .5
    assert stats["h_spread"] is None
    stats = physical_metrics(dict(fields, s=np.ones((4, 1))), target, **opts)
    assert stats["gl_distance_m"] is None and stats["gl_crossings"] == 0
    with pytest.raises(ValueError, match="edge indices"):
        physical_metrics(fields, target, **dict(opts, edges=[[0, 4]]))


def test_serial_mesh_alignment_and_model_mask(tmp_path, monkeypatch):
    """Exercise a nonidentity node map and compare directly against native PIG."""
    fd = pytest.importorskip("firedrake")
    icepack = pytest.importorskip("icepack")
    example = Path(__file__).resolve().parents[2] / "applications/icepack_model/examples/idealized_pig"
    monkeypatch.syspath_prepend(str(example))
    import modelfunc as mf

    mesh = fd.RectangleMesh(3, 2, 3000., 2000., comm=fd.COMM_SELF)
    q = fd.FunctionSpace(mesh, "CG", 1)
    x, y = fd.SpatialCoordinate(mesh)
    bed = fd.Function(q, name="bed").interpolate(-400. + .01*y)
    h = fd.Function(q, name="thickness").interpolate(350. + .06*x)
    s = fd.Function(q, name="surface").assign(icepack.compute_surface(thickness=h, bed=bed))
    path = tmp_path / "geometry.h5"
    with fd.CheckpointFile(str(path), "w", comm=fd.COMM_SELF) as dst:
        dst.save_mesh(mesh)
        for field in (bed, h, s):
            dst.save_function(field)
    coords = np.column_stack([fd.Function(q).interpolate(c).dat.data_ro.copy() for c in (x, y)])
    sha = hashlib.sha256(np.round(coords, 3).tobytes())
    sha.update(str(coords.shape).encode())
    fingerprint = "coords-sha256:" + sha.hexdigest()[:32]
    rows = np.random.default_rng(40).permutation(len(coords))
    geo = geometry(path, rows, fingerprint)
    np.testing.assert_allclose(geo.pop("depth"), (h.dat.data_ro-s.dat.data_ro)[rows])
    np.testing.assert_allclose(geo["coordinates"], coords[rows])
    mask = mf.flotationMask(s, mf.flotationHeight(bed, q), q)[0].dat.data_ro.copy()[rows]
    assert 0 < mask.sum() < len(rows)
    states = dict(h=h.dat.data_ro[rows], s=s.dat.data_ro[rows], u=np.zeros(len(rows)), v=np.zeros(len(rows)))
    np.testing.assert_array_equal(geo["margin"](states["s"]) < 0, mask)
    result = physical_metrics({k: v[:, None] for k, v in states.items()}, states, **geo)
    assert result["gl_distance_m"] == 0 and result["gl_crossings"] > 0
    assert result["surface_balance_rms"] < 1e-9
    with pytest.raises(ValueError, match="coordinate order"):
        geometry(path, rows, "unrelated")


def test_first_floating_transition_requires_a_change():
    from ICESEE.applications.icepack_model.examples.idealized_pig.pace.pig_transition_timing import first_transition
    years = [75, 76, 77, 78]
    wet = np.array([[1, 1, 0, 0], [1, 0, 1, 0], [1, 1, 0, 0], [1, 1, 1, 0]], bool)
    np.testing.assert_array_equal(first_transition(wet, years), [-1, 77, 76, -1])


def test_triangle_integration_and_error_shares():
    from ICESEE.applications.icepack_model.examples.idealized_pig.pace.pig_transition_node import (
        mesh_weights, spatial_error,
    )
    xy = np.array([[0., 0.], [2., 0.], [0., 1.], [0., -3.]])
    cells = np.array([[0, 1, 2], [0, 1, 3]])
    areas, weights = mesh_weights(xy, cells)
    np.testing.assert_allclose(areas, [1., 3.])
    np.testing.assert_allclose(weights, [4/3, 4/3, 1/3, 1])
    result = spatial_error(np.ones(4), cells, areas, weights, 2)
    np.testing.assert_allclose([result["p1_rmse"], result["area_rmse"], result["rmse"]], 1.)
    assert result["area_mse_share"] == pytest.approx(1/12) and result["mse_share"] == .25
    result = spatial_error(xy[:, 0], cells, areas, weights, 1)
    assert result["p1_rmse"]**2 == pytest.approx(2/3)
    assert result["area_rmse"]**2 == pytest.approx(4/3)
    assert spatial_error(np.zeros(4), cells, areas, weights, 1)["mse_share"] is None
    with pytest.raises(ValueError):
        mesh_weights(xy, cells[:1])


def test_isolation_uses_all_immediate_neighbors():
    from ICESEE.applications.icepack_model.examples.idealized_pig.pace.pig_isolated_grounding import isolated
    edges = np.array([[0, 1], [2, 0], [1, 2]])
    np.testing.assert_array_equal(isolated(np.array([False, True, True, False]), edges), [1, 0, 0, 0])
    assert not isolated(np.array([False, True, False, False]), edges).any()


def test_slope_respects_area_orientation_and_offsets():
    from ICESEE.applications.icepack_model.examples.idealized_pig.pace.pig_initial_speed import slope_rms
    xy = np.array([[0., 0.], [2., 0.], [0., 1.], [0., -3.]])
    cells = np.array([[0, 1, 2], [0, 1, 3]])
    assert slope_rms(3*xy[:, 0]+4*xy[:, 1]-9, xy, cells) == 5.
    assert slope_rms(np.array([0., 0., 2., 0.]), xy, cells) == 1.
