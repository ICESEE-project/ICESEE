"""Offline PIG state and flotation checks in serial reference node order.

Use the fixed bed and the model's smoothed flotation criterion. A positive
melt rate is neither necessary nor sufficient to identify a grounding line.
"""
import hashlib

import numpy as np


def geometry(initial, surface_map, fingerprint, *, include_cells=False):
    """Load the compact input once. surface_map maps reference to native rows.

    Run with the PIG example on PYTHONPATH. Pop depth for the melt diagnostics
    and pass the remaining keywords to physical_metrics at each date.
    """
    import firedrake as fd
    import icepack
    from icepack.constants import ice_density, water_density
    import modelfunc as mf

    with fd.CheckpointFile(str(initial), "r", comm=fd.COMM_SELF) as src:
        mesh = src.load_mesh()
        bed, h, s = [src.load_function(mesh, name) for name in ("bed", "thickness", "surface")]
    q = fd.FunctionSpace(mesh, "CG", 1)
    coords = np.column_stack([fd.Function(q).interpolate(c).dat.data_ro.copy()
                              for c in fd.SpatialCoordinate(mesh)])
    rows = np.asarray(surface_map)
    if rows.dtype.kind not in "iu" or not np.array_equal(np.sort(rows), np.arange(len(coords))):
        raise ValueError("Invalid reference-to-native permutation")
    encoded = np.ascontiguousarray(np.round(coords, 3), dtype=np.float64)
    digest = hashlib.sha256(encoded.tobytes())
    digest.update(str(encoded.shape).encode())
    if "coords-sha256:" + digest.hexdigest()[:32] != fingerprint:
        raise ValueError("Checkpoint and geometry coordinate order differ")
    cells = np.argsort(rows)[q.cell_node_map().values]
    if cells.ndim != 2 or cells.shape[1] != 3:
        raise ValueError("Expected triangular CG1 geometry")
    pairs = np.vstack((cells[:, [0, 1]], cells[:, [1, 2]], cells[:, [2, 0]]))
    edges = np.unique(np.sort(pairs, axis=1), axis=0)
    surface = fd.Function(q)
    zf = mf.flotationHeight(bed, q)

    def margin(values):
        # Exactly the PIG flotationMask threshold, including its 100 m smoother.
        surface.dat.data[rows] = values
        smooth = mf.firedrakeSmooth(icepack.interpolate(surface-zf, q), alpha=100)
        return smooth.dat.data_ro[rows] + 1.

    return dict(**({"cells": cells} if include_cells else {}), coordinates=coords[rows], edges=edges, margin=margin,
                depth=(h.dat.data_ro-s.dat.data_ro)[rows], bed=bed.dat.data_ro[rows],
                freeboard=float(1 - ice_density / water_density))


def _crossings(gap, coords, edges):
    """Interpolate the zero contour along edges between floating and other nodes."""
    left, right = edges.T
    crossing = (gap[left] < 0) != (gap[right] < 0)
    i, j = left[crossing], right[crossing]
    fraction = gap[i] / (gap[i] - gap[j])
    points = coords[i] + fraction[:, None] * (coords[j] - coords[i])
    return np.unique(points, axis=0), np.unique(edges[crossing])


def _interface(predicted, observed, coordinates, edges, errors):
    from scipy.spatial import cKDTree

    coords, edges = np.asarray(coordinates, dtype=float), np.asarray(edges)
    if (coords.shape != (len(observed), 2) or not np.isfinite(coords).all()
            or edges.ndim != 2 or edges.shape[1] != 2 or edges.dtype.kind not in "iu"
            or not edges.size or edges.min() < 0 or edges.max() >= len(coords)):
        raise ValueError("Invalid PIG coordinates or edge indices")
    model, _ = _crossings(predicted, coords, edges)
    truth, band = _crossings(observed, coords, edges)
    result = dict(gl_crossings=len(model), gl_reference_crossings=len(truth),
                  gl_distance_m=None, gl_reference_band_nodes=len(band))
    if len(model) and len(truth):
        # Equal weight for each direction. This is a sampled contour diagnostic,
        # not an arc-length integral or signed retreat along the flowline.
        a = cKDTree(model).query(truth)[0]
        b = cKDTree(truth).query(model)[0]
        result["gl_distance_m"] = float((a.mean()+b.mean())/2)
    for field in ("h", "s", "speed"):
        error = errors[field]**2
        total = error.sum()
        result[f"gl_{field}_mse_fraction"] = float(error[band].sum()/total) if len(band) and total else None
    return result


def physical_metrics(fields, targets, *, margin=None, coordinates=None, edges=None,
                     bed=None, freeboard=None):
    """Score simultaneous fields (nodes, members) against vectors (nodes,).

    All variables must be in the same node and member order. Speed is the
    ensemble mean of member speeds. Velocity RMSE uses the mean vector.
    Flotation comes from the ensemble mean surface and the reference surface.
    Surface consistency is checked member by member before averaging squares.
    """
    names = ("h", "s", "u", "v")
    x = {k: np.asarray(fields[k], dtype=float) for k in names}
    y = {k: np.asarray(targets[k], dtype=float) for k in names}
    shape = x["h"].shape
    if (len(shape) != 2 or min(shape) < 1 or any(
            x[k].shape != shape or y[k].shape != shape[:1]
            or not np.isfinite(x[k]).all() or not np.isfinite(y[k]).all() for k in names)):
        raise ValueError("Expected finite, collocated PIG states and reference vectors")
    x["speed"] = np.hypot(x["u"], x["v"])
    y["speed"] = np.hypot(y["u"], y["v"])
    means = {k: a.mean(axis=1) for k, a in x.items()}
    errors = {k: means[k] - y[k] for k in x}
    out = {}
    for k, error in errors.items():
        out[f"{k}_rmse"] = float(np.sqrt(np.mean(error**2)))
        out[f"{k}_bias"] = float(error.mean())
        out[f"{k}_spread"] = float(np.sqrt(x[k].var(axis=1, ddof=1).mean())) if shape[1] > 1 else None
    out["velocity_rmse"] = float(np.hypot(out["u_rmse"], out["v_rmse"]))
    if bed is not None or freeboard is not None:
        bed = np.asarray(bed, dtype=float)
        if (bed.shape != shape[:1] or not np.isfinite(bed).all()
                or freeboard is None or not 0 < freeboard < 1):
            raise ValueError("Expected bed and ice freeboard fraction")
        # Icepack compute_surface uses the physical density ratio. The PIG
        # smoothed flotation diagnostic uses a separate effective water density.
        for prefix, data, b in [("", x, bed[:, None]), ("reference_", y, bed)]:
            residual = data["s"] - np.maximum(data["h"] + b, freeboard*data["h"])
            out[prefix+"surface_balance_rms"] = float(np.sqrt(np.mean(residual**2)))
    if coordinates is not None or edges is not None:
        if coordinates is None or edges is None or margin is None:
            raise ValueError("Grounding-line distances require coordinates, edges and a flotation margin")
    if margin is not None:
        gaps = [np.asarray(margin(s), dtype=float) for s in (means["s"], y["s"])]
        if any(g.shape != shape[:1] or not np.isfinite(g).all() for g in gaps):
            raise ValueError("Expected a finite flotation margin per node")
        floating, reference = [g < 0 for g in gaps]
        out.update(floating_nodes=int(floating.sum()), reference_floating_nodes=int(reference.sum()),
                   floating_mismatch_nodes=int((floating != reference).sum()),
                   floating_mismatch_fraction=float((floating != reference).mean()))
        if edges is not None:
            out.update(_interface(*gaps, coordinates, edges, errors))
    return out
