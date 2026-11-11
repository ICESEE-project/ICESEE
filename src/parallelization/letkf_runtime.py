"""Small-case Mode-3 LETKF with streamed exact sufficient statistics.

One target at a time, scheduled across spatial owners. This deliberately trades
latency for a bounded workspace; it is not a continental-performance backend.
Input snapshots/metadata are additional to the incremental analysis budget.
"""
import hashlib
import json
import numpy as np
from ..EnKF.letkf import LETKFProducts, taper_weights
from .distributed_analysis import assemble_selected_ensemble_rows
from .distributed_runtime import LocalMemberEnsemble


def collective_check(topology, callback):
    error = None
    result = None
    try:
        result = callback()
    except Exception as exc:
        error = f"{type(exc).__name__}: {exc}"
    errors = topology.world.allgather(error)
    if any(errors):
        raise ValueError("LETKF collective refusal: " + "; ".join(e for e in errors if e))
    return result


def validate_letkf_config(kwargs):
    if str(kwargs.get("observation_error_model", "")).lower() != "diagonal":
        raise ValueError("LETKF requires explicit observation_error_model=diagonal")
    if kwargs.get("use_store_streaming_analysis"):
        raise NotImplementedError("LETKF store-only cycle not yet bound; snapshot path only")
    if kwargs.get("estimate_global_parameters", False):
        raise NotImplementedError("LETKF global parameter policy is unavailable")
    if kwargs.get("letkf_taper", "gaspari_cohn") not in ("gaspari_cohn", "top_hat"):
        raise ValueError("unsupported LETKF taper")
    if int(kwargs.get("Nens", 0)) < 2:
        raise ValueError("LETKF requires Nens >= 2")
    return dict(filter="LETKF", version=1, convention="unnormalized-symmetric-diagonal-v1",
                taper=kwargs.get("letkf_taper", "gaspari_cohn"),
                radius=kwargs.get("localization_radius"),
                error_model="diagonal")


def letkf_identity(kwargs):
    policy = validate_letkf_config(kwargs)
    for key in ("inflation_factor", "state_inflation_factor", "param_inflation_factor",
                "bed_inflation_factor", "base_seed", "inversion_start_time",
                "inversion_enabled", "vec_inputs", "observed_vars", "observed_params"):
        if key in kwargs:
            policy[key] = kwargs[key]
    for key in ("error_R", "letkf_node_coordinates"):
        if kwargs.get(key) is not None:
            a = np.asarray(kwargs[key], dtype="<f8")
            policy[key] = dict(shape=a.shape, sha256=hashlib.sha256(a.tobytes()).hexdigest())
    return hashlib.sha256(json.dumps(policy, sort_keys=True).encode()).hexdigest()


def apply_letkf_local(forecast, target, observations, values, variances,
                      read_observations, *, radius, topology, icesee_kwargs,
                      observation_chunk_size=128, controls=None):
    """Read only q observation rows or one state row across stable member IDs.

    read_observations(rows) returns local member-keyed H(x) columns for those
    owner-local observation positions, from the immutable forecast. All spatial
    owners contribute G/g jointly, with no observation-row replies or gathering.
    """
    n = int(icesee_kwargs["Nens"])
    q = int(observation_chunk_size)
    def preflight():
        validate_letkf_config(icesee_kwargs)
        for a in forecast.members.values():
            if np.asarray(a).shape != (forecast.layout.owned_size,) or not np.all(np.isfinite(a)):
                raise ValueError("forecast slabs must be finite owned rows")
        if q <= 0:
            raise ValueError("observation chunk size must be positive")
        if target.local_rows.size and (target.local_rows.min() < 0 or target.local_rows.max() >= forecast.layout.owned_size):
            raise ValueError("target leaves owned slab")
        if observations.coordinates.shape[1] != target.coordinates.shape[1]:
            raise ValueError("observation/target dimensions disagree")
        if np.asarray(values).shape != observations.observation_ids.shape or np.asarray(variances).shape != np.asarray(values).shape:
            raise ValueError("observation metadata/variances misaligned")
        if np.any(~np.isfinite(values)) or np.any(~np.isfinite(variances)) or np.any(np.asarray(variances) <= 0):
            raise ValueError("finite values and positive variances required; exclude missing/QC rows first")
        kinds = (observations.kind,) if hasattr(observations, "kind") else observations.kinds
        if set(kinds) - set(target.observation_kinds):
            raise ValueError("unaccepted observation kind")
        if not np.isfinite(radius) or radius <= 0:
            raise ValueError("positive physical localization radius required")
        # Conservative workspace reserve includes products, eigenvectors, state
        # row, observation copies and object-collective send/receive buffers.
        required = 8*(16*n*n + 8*q*n + 16*n)
        budget = float(icesee_kwargs.get("analysis_memory_budget_mb", 256))*1024**2
        if required > budget:
            raise MemoryError(f"LETKF workspace reserve {required} exceeds budget {budget}")
    collective_check(topology, preflight)
    descriptor = (letkf_identity(icesee_kwargs), radius, q, n)
    if len(set(topology.world.allgather(descriptor))) != 1:
        raise ValueError("LETKF ranks disagree on policy/batch configuration")
    fingerprint = hashlib.sha256()
    for a in (target.local_rows, target.coordinates, observations.observation_ids,
              observations.coordinates, values, variances):
        fingerprint.update(np.ascontiguousarray(a).tobytes())
    matches = topology.ensemble_comm.allgather(fingerprint.digest())
    collective_check(topology, lambda: _require(len(set(matches)) == 1, "ensemble metadata differs"))
    # Verify canonical observation IDs across spatial owners in bounded batches.
    for owner in range(topology.spatial_ranks):
        count = topology.spatial_comm.bcast(len(values) if topology.spatial_rank == owner else None, root=owner)
        for start in range(0, count, q):
            ids = topology.spatial_comm.bcast(observations.observation_ids[start:start+q] if topology.spatial_rank == owner else None, root=owner)
            duplicate = topology.spatial_rank != owner and np.isin(ids, observations.observation_ids).any()
            collective_check(topology, lambda: _require(not duplicate, "duplicate spatial observation ownership"))
    owners = topology.ensemble_comm.allgather(tuple(forecast.member_ids))
    collective_check(topology, lambda: _require(
        sorted(m for ids in owners for m in ids) == list(range(n)),
        "stable member ownership must cover each ID exactly once"))
    output = {m: a.copy() for m, a in forecast.members.items()}
    taper = icesee_kwargs.get("letkf_taper", "gaspari_cohn")
    for owner in range(topology.spatial_ranks):
        count = topology.spatial_comm.bcast(len(target.local_rows) if topology.spatial_rank == owner else None, root=owner)
        for index in range(count):
            coord = topology.spatial_comm.bcast(target.coordinates[index] if topology.spatial_rank == owner else None, root=owner)
            products = LETKFProducts.zeros(n)
            for batch in range(max(topology.world.allgather((len(values)+q-1)//q))):
                start = min(batch*q, len(values))
                rows = np.arange(start, min(start+q, len(values)))
                columns = collective_check(topology, lambda: read_observations(rows))
                def validate_columns():
                    for a in columns.values():
                        if np.asarray(a).shape != (len(rows),) or not np.all(np.isfinite(a)):
                            raise ValueError("observation source returned invalid member columns")
                collective_check(topology, validate_columns)
                matrix = collective_check(topology, lambda: assemble_selected_ensemble_rows(columns, np.arange(len(rows)), n, topology.ensemble_comm))
                def accumulate():
                    w = taper_weights(np.linalg.norm(observations.coordinates[rows]-coord, axis=1), radius, taper)
                    products.add_chunk(matrix, np.asarray(values)[rows], np.asarray(variances)[rows], w)
                # Other spatial ranks can have fewer batches; use only ensemble
                # checks here; all-world checks occur at the scheduled boundary.
                collective_check(topology, lambda: accumulate() if topology.is_ensemble_root else None)
            if topology.is_ensemble_root:
                gram = np.empty_like(products.gram)
                rhs = np.empty_like(products.rhs)
                topology.spatial_comm.Allreduce(products.gram, gram)
                topology.spatial_comm.Allreduce(products.rhs, rhs)
                products.gram, products.rhs = gram, rhs
                products.observation_rows = sum(topology.spatial_comm.allgather(products.observation_rows))
                transform = None
            else:
                transform = None
            transform = collective_check(topology, lambda: products.transform() if topology.is_ensemble_root else None)
            transform = topology.ensemble_comm.bcast(transform, root=0)
            selected = target.local_rows[index:index+1] if topology.spatial_rank == owner else np.empty(0, dtype=int)
            block = assemble_selected_ensemble_rows(forecast.members, selected, n, topology.ensemble_comm)
            analysis = block @ transform
            if controls is not None and selected.size:
                analysis = controls(analysis_vec=analysis, forecast_vec=block,
                                    global_rows=target.global_rows[index:index+1], icesee_kwargs=icesee_kwargs)
            for member in forecast.member_ids:
                output[member][selected] = analysis[:, member]
    return LocalMemberEnsemble(forecast.layout, output)


def _require(condition, message):
    if not condition:
        raise ValueError(message)
