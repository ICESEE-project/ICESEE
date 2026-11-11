"""Small-case nodal binding shared by Icepack and whole-member ISSM.

Only valid for equal-size nodal fields and point observations. The application
must provide real physical coordinates in owned order; row numbers are never
used as surrogate distances.
"""
import numpy as np
from .distributed_adapter import DistributedAnalysisTargets, DistributedObservationCoordinates
from .letkf_cycle import LETKFRequest


def nodal_request(layout, node_coordinates, observation_ids, observation_values,
                  standard_deviations, *, global_nodes, owned_node_start, radius):
    coords = np.asarray(node_coordinates, dtype=float)
    rows = np.arange(layout.owned_size, dtype=np.int64)
    global_rows = layout.local_to_global_rows(rows)
    node_positions = global_rows % int(global_nodes) - int(owned_node_start)
    obs_ids = np.asarray(observation_ids, dtype=np.int64)
    obs_positions = obs_ids % int(global_nodes) - int(owned_node_start)
    if coords.ndim != 2 or np.any(node_positions < 0) or np.any(node_positions >= len(coords)) or np.any(obs_positions < 0) or np.any(obs_positions >= len(coords)):
        raise ValueError("nodal LETKF binding requires owned equal-size physical nodal fields")
    values=np.asarray(observation_values, dtype=float)
    sigma=np.asarray(standard_deviations, dtype=float)
    if sigma.shape != values.shape or obs_ids.shape != values.shape:
        raise ValueError("observation IDs/values/standard deviations must align")
    valid = np.isfinite(values)
    if np.any(~np.isfinite(sigma[valid])) or np.any(sigma[valid] <= 0):
        raise ValueError("accepted observations require positive physical standard deviations")
    return LETKFRequest(
        DistributedAnalysisTargets('nodal-state', rows, global_rows, coords[node_positions], ('point-state',)),
        DistributedObservationCoordinates('point-state', obs_ids[valid], coords[obs_positions[valid]]),
        values[valid], sigma[valid]**2, radius)
