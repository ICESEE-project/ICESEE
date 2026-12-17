"""Shared owned-row LETKF for snapshot and file-backed mode-3 cycles.

Co-located targets share a batched transform and owner-local observation
anomalies. The file-backed path keeps complete member arrays off the analysis
heap, while the snapshot path preserves its existing small-case interface.
Observation metadata/cache and MPI buffers remain subject to a checked budget.
"""
import hashlib
import json
from dataclasses import dataclass
import numpy as np
from scipy.spatial import cKDTree
from ..EnKF.letkf import LETKFProducts, taper_weights
from .distributed_analysis import assemble_selected_ensemble_rows
from .distributed_runtime import LocalMemberEnsemble


@dataclass(frozen=True)
class StoreForecastRows:
    """Only layout and member identity; state stays in an immutable store."""

    layout: object
    member_ids: tuple[int, ...]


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
    def canonical(value):
        if isinstance(value, np.ndarray):
            return canonical(value.tolist())
        if isinstance(value, np.generic):
            return value.item()
        if isinstance(value, dict):
            return {str(key): canonical(item) for key, item in value.items()}
        if isinstance(value, (list, tuple)):
            return [canonical(item) for item in value]
        return value

    policy = validate_letkf_config(kwargs)
    policy["identity_schema"] = "letkf-checkpoint-policy-v2"
    for key in (
        "Nens", "model_name", "model_solver", "execution_mode",
        "num_state_vars", "num_param_vars", "total_state_param_vars",
        "vec_inputs", "observed_vars", "observed_params", "localized_vars",
        "joint_estimation", "parameter_estimation", "joint_estimated_params",
        "observation_error_model", "sig_obs", "letkf_taper", "localization_radius",
        "inflation_factor", "state_inflation_factor", "param_inflation_factor",
        "bed_inflation_factor", "analysis_relaxation_factor",
        "analysis_relaxation_factors", "analysis_increment_limits",
        "frozen_analysis_vars", "geometry_projection_mode", "bed_update_domain",
        "bed_update_mode", "bed_relaxation_factor", "bed_max_update_per_cycle",
        "min_friction", "max_friction", "max_analysis_speed", "rho_ice",
        "rho_water", "base_seed", "seed", "sig_Q", "random_field_method",
        "length_scale", "process_noise_schedule", "inversion_start_time",
        "inversion_method",
    ):
        if key in kwargs:
            policy[key] = canonical(kwargs[key])
    policy["inversion_requested"] = canonical(kwargs.get(
        "_inversion_requested", kwargs.get("inversion_enabled", kwargs.get("inversion_flag", False))
    ))
    for key in ("error_R", "letkf_node_coordinates", "t"):
        if kwargs.get(key) is not None:
            a = np.asarray(kwargs[key], dtype="<f8")
            policy[key] = dict(shape=a.shape, sha256=hashlib.sha256(a.tobytes()).hexdigest())
    return hashlib.sha256(json.dumps(policy, sort_keys=True, allow_nan=False).encode()).hexdigest()


def _letkf_metadata_fingerprint(target, observations, values, variances):
    """Identify all metadata that must agree across ensemble slots."""
    fingerprint = hashlib.sha256()
    parts = getattr(observations, "observations", (observations,))
    fingerprint.update(json.dumps({
        "target_name": target.name,
        "accepted_observation_kinds": target.observation_kinds,
        "observation_parts": [(part.kind, len(part.observation_ids)) for part in parts],
    }, sort_keys=True).encode("utf-8"))
    for a in (target.local_rows, target.global_rows, target.coordinates,
              observations.observation_ids, observations.coordinates, values, variances):
        fingerprint.update(np.ascontiguousarray(a).tobytes())
    return fingerprint.digest()


def apply_letkf_local(forecast, target, observations, values, variances,
                      read_observations, *, radius, topology, icesee_kwargs,
                      observation_chunk_size=128, controls=None,
                      read_state_rows=None, write_analysis_rows=None,
                      state_row_chunk_size=4096, raw_analysis_rows=None):
    """Read only q observation rows or one state row across stable member IDs.

    read_observations(rows) returns local member-keyed H(x) columns for those
    owner-local observation positions, from the immutable forecast. All spatial
    owners contribute G/g jointly, with no observation-row replies or gathering.
    Optional state-row callbacks write to a separate analysis store while the
    forecast source stays immutable; they select the same batched transform.
    raw_analysis_rows, when provided, receives each owner's selected local
    rows and raw ensemble matrix before controls, in the original target batch.
    """
    n = int(icesee_kwargs["Nens"])
    q = int(observation_chunk_size)
    store_backed = read_state_rows is not None or write_analysis_rows is not None
    def preflight():
        validate_letkf_config(icesee_kwargs)
        if raw_analysis_rows is not None and not callable(raw_analysis_rows):
            raise ValueError("raw analysis row observer must be callable")
        if store_backed:
            if not callable(read_state_rows) or not callable(write_analysis_rows):
                raise ValueError("store-backed LETKF requires row read and write callbacks")
            if int(state_row_chunk_size) <= 0:
                raise ValueError("store-backed LETKF state row chunk must be positive")
            for start in range(0, forecast.layout.owned_size, int(state_row_chunk_size)):
                rows = np.arange(start, min(start + int(state_row_chunk_size),
                                            forecast.layout.owned_size))
                columns = read_state_rows(rows)
                if set(columns) != set(forecast.member_ids):
                    raise ValueError("forecast row source lacks local member coverage")
                for a in columns.values():
                    if np.asarray(a).shape != (len(rows),) or not np.isfinite(a).all():
                        raise ValueError("forecast row source must be finite owned rows")
        else:
            for a in forecast.members.values():
                if np.asarray(a).shape != (forecast.layout.owned_size,) or not np.all(np.isfinite(a)):
                    raise ValueError("forecast slabs must be finite owned rows")
        if q <= 0:
            raise ValueError("observation chunk size must be positive")
        if target.local_rows.size and (target.local_rows.min() < 0 or target.local_rows.max() >= forecast.layout.owned_size):
            raise ValueError("target leaves owned slab")
        if not np.array_equal(target.global_rows, forecast.layout.local_to_global_rows(target.local_rows)):
            raise ValueError("LETKF target has inconsistent global rows")
        if observations.coordinates.shape[1] != target.coordinates.shape[1]:
            raise ValueError("observation/target dimensions disagree")
        if not np.isfinite(observations.coordinates).all() or not np.isfinite(target.coordinates).all():
            raise ValueError("LETKF physical coordinates must be finite")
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
        budget_mb = float(icesee_kwargs.get("analysis_memory_budget_mb", 256))
        if not np.isfinite(budget_mb) or budget_mb <= 0:
            raise ValueError("analysis_memory_budget_mb must be finite and positive")
        budget = budget_mb * 1024**2
        if not np.isfinite(budget):
            raise ValueError("analysis_memory_budget_mb is too large to represent in bytes")
        if required > budget:
            raise MemoryError(f"LETKF workspace reserve {required} exceeds budget {budget}")
    collective_check(topology, preflight)
    target_chunk_size = int(icesee_kwargs.get("letkf_target_chunk_size", 1))
    collective_check(topology, lambda: _require(target_chunk_size > 0, "LETKF target chunk size must be positive"))
    if store_backed:
        collective_check(topology, lambda: _require(
            target_chunk_size > 1, "store-backed LETKF requires batched target chunks"))
    descriptor = (letkf_identity(icesee_kwargs), radius, q, n, target_chunk_size)
    if len(set(topology.world.allgather(descriptor))) != 1:
        raise ValueError("LETKF ranks disagree on policy/batch configuration")
    fingerprint = _letkf_metadata_fingerprint(target, observations, values, variances)
    matches = topology.ensemble_comm.allgather(fingerprint)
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
    if target_chunk_size > 1:
        return _apply_letkf_batched(
            forecast, target, observations, np.asarray(values), np.asarray(variances),
            read_observations, radius=radius, topology=topology,
            icesee_kwargs=icesee_kwargs, observation_chunk_size=q,
            target_chunk_size=target_chunk_size, controls=controls,
            read_state_rows=read_state_rows,
            write_analysis_rows=write_analysis_rows,
            raw_analysis_rows=raw_analysis_rows,
        )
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
            def update_one():
                analysis = block @ transform
                if selected.size and raw_analysis_rows is not None:
                    raw_analysis_rows(selected, analysis)
                if controls is not None and selected.size:
                    analysis = controls(analysis_vec=analysis, forecast_vec=block,
                                        global_rows=target.global_rows[index:index+1], icesee_kwargs=icesee_kwargs)
                return analysis
            analysis = collective_check(topology, update_one)
            for member in forecast.member_ids:
                output[member][selected] = analysis[:, member]
    return LocalMemberEnsemble(forecast.layout, output)


def _apply_letkf_batched(forecast, target, observations, values, variances,
                         read_observations, *, radius, topology, icesee_kwargs,
                         observation_chunk_size, target_chunk_size, controls,
                         read_state_rows=None, write_analysis_rows=None,
                         raw_analysis_rows=None):
    """Solve co-located targets together from owner-local observation products.

    Both snapshot and store-backed paths use this transform. Only this
    spatial owner's observation anomalies are cached within the checked
    byte budget. Every spatial rank joins each scheduled target batch.
    """
    n = int(icesee_kwargs["Nens"])
    q = observation_chunk_size
    m = len(values)
    budget = float(icesee_kwargs.get("analysis_memory_budget_mb", 256)) * 1024**2
    dimension = target.coordinates.shape[1]
    metadata_reserve = (m * (8 * n + 8 + 64)
                        + len(target.local_rows) * (64 + 8 * dimension))
    collective_check(topology, lambda: _require(
        metadata_reserve <= budget,
        f"LETKF batched metadata/cache reserve {metadata_reserve} exceeds budget {budget}"))
    unique_coords, first, inverse = np.unique(
        target.coordinates, axis=0, return_index=True, return_inverse=True)
    # Group targets by their first owned-row occurrence, not lexicographic
    # x/y order. On nodal block layouts this keeps each target batch near
    # contiguous node rows in every field, so a file-backed store serves a
    # batch with a few hyperslabs instead of one read/write per scattered row.
    spatial_order = np.argsort(first, kind="stable")
    old_to_new = np.empty(len(spatial_order), dtype=np.int64)
    old_to_new[spatial_order] = np.arange(len(spatial_order))
    unique_coords = unique_coords[spatial_order]
    inverse = old_to_new[inverse]
    order = np.argsort(inverse, kind="stable")
    offsets = np.concatenate(([0], np.cumsum(np.bincount(inverse, minlength=len(unique_coords)))))
    max_rows_per_coordinate = int(np.diff(offsets).max()) if len(unique_coords) else 0
    # This reserve covers cache, tree/index, grouping, products, transforms,
    # temporary neighbor IDs and state-row slabs. Forecast/output snapshots
    # (snapshot path), working files (store path), and native/MPI process
    # memory are accounted for separately.
    reserve = (m * (8 * n + 8 + 64) + len(target.local_rows) * (64 + 8 * dimension)
               + 8 * q * (4 * n + 4)
               + 8 * target_chunk_size * (8 * n * n + 8 * n
                                          + 4 * dimension + 4 * max_rows_per_coordinate * n))
    collective_check(topology, lambda: _require(
        reserve <= budget,
        f"LETKF batched workspace reserve {reserve} exceeds budget {budget}"))

    # Assemble each owner-local H(x_member) row once from immutable forecasts.
    # Only ensemble-slot zero keeps the complete member columns for its own
    # spatial observation shard. Ranks without members/observations join rounds.
    anomalies = np.empty((m, n), dtype=np.float64) if topology.is_ensemble_root else None
    innovations = np.empty(m, dtype=np.float64) if topology.is_ensemble_root else None
    rounds = max(topology.world.allgather((m + q - 1) // q))
    for batch in range(rounds):
        start = min(batch * q, m)
        rows = np.arange(start, min(start + q, m))
        columns = collective_check(topology, lambda: read_observations(rows))
        def validate_columns():
            for array in columns.values():
                if np.asarray(array).shape != (len(rows),) or not np.isfinite(array).all():
                    raise ValueError("observation source returned invalid member columns")
        collective_check(topology, validate_columns)
        matrix = collective_check(topology, lambda: assemble_selected_ensemble_rows(
            columns, np.arange(len(rows)), n, topology.ensemble_comm))
        if topology.is_ensemble_root and len(rows):
            mean = matrix.mean(axis=1)
            anomalies[rows] = matrix - mean[:, None]
            innovations[rows] = values[rows] - mean
    tree = collective_check(topology, lambda: cKDTree(observations.coordinates)
                            if topology.is_ensemble_root and m else None)
    output = ({member: array.copy() for member, array in forecast.members.items()}
              if write_analysis_rows is None else None)
    taper = icesee_kwargs.get("letkf_taper", "gaspari_cohn")

    for owner in range(topology.spatial_ranks):
        count = topology.spatial_comm.bcast(
            len(unique_coords) if topology.spatial_rank == owner else None, root=owner)
        for start in range(0, count, target_chunk_size):
            coords = topology.spatial_comm.bcast(
                unique_coords[start:start + target_chunk_size]
                if topology.spatial_rank == owner else None, root=owner)
            batch_size = len(coords)

            def accumulate_batch():
                gram = np.zeros((batch_size, n, n), dtype=np.float64)
                rhs = np.zeros((batch_size, n), dtype=np.float64)
                hits = np.zeros(batch_size, dtype=np.int64)
                if topology.is_ensemble_root and tree is not None:
                    for i, coord in enumerate(coords):
                        neighbors = np.asarray(tree.query_ball_point(coord, radius), dtype=np.int64)
                        neighbors.sort()
                        for k in range(0, len(neighbors), q):
                            ids = neighbors[k:k + q]
                            distance = np.linalg.norm(observations.coordinates[ids] - coord, axis=1)
                            weight = taper_weights(distance, radius, taper)
                            precision = weight / variances[ids]
                            b = anomalies[ids]
                            with np.errstate(over="raise", invalid="raise"):
                                gram[i] += b.T @ (precision[:, None] * b)
                                rhs[i] += b.T @ (precision * innovations[ids])
                            hits[i] += np.count_nonzero(weight)
                return gram, rhs, hits

            local = collective_check(topology, accumulate_batch)
            transforms = None
            if topology.is_ensemble_root:
                gram = np.empty_like(local[0])
                rhs = np.empty_like(local[1])
                hits = np.empty_like(local[2])
                topology.spatial_comm.Allreduce(local[0], gram)
                topology.spatial_comm.Allreduce(local[1], rhs)
                topology.spatial_comm.Allreduce(local[2], hits)
                # Every spatial root receives the same reduced products, but
                # only the target owner needs their transforms. Solving on
                # all roots repeated the eigensolver P_spatial times and
                # obscured strong-scaling behavior.
                transforms = collective_check(topology, lambda: np.stack([
                    LETKFProducts(gram[i], rhs[i], int(hits[i])).transform()
                    for i in range(batch_size)])
                    if topology.spatial_rank == owner else None)
            else:
                collective_check(topology, lambda: None)
            transforms = topology.ensemble_comm.bcast(transforms, root=0)

            if topology.spatial_rank == owner:
                positions = order[offsets[start]:offsets[start + batch_size]]
                selected = target.local_rows[positions]
                transform_indices = inverse[positions] - start
                global_rows = target.global_rows[positions]
            else:
                selected = np.empty(0, dtype=np.int64)
                transform_indices = np.empty(0, dtype=np.int64)
                global_rows = np.empty(0, dtype=np.int64)
            if read_state_rows is None:
                columns = forecast.members
                column_rows = selected
            else:
                columns = collective_check(topology, lambda: read_state_rows(selected))
                column_rows = np.arange(len(selected), dtype=np.int64)
            block = assemble_selected_ensemble_rows(
                columns, column_rows, n, topology.ensemble_comm)
            def update_rows():
                if not len(selected):
                    return np.empty((0, n), dtype=np.float64)
                analysis = np.einsum("ri,rij->rj", block, transforms[transform_indices])
                if raw_analysis_rows is not None:
                    raw_analysis_rows(selected, analysis)
                if controls is not None:
                    analysis = controls(analysis_vec=analysis, forecast_vec=block,
                                        global_rows=global_rows, icesee_kwargs=icesee_kwargs)
                return analysis
            analysis = collective_check(topology, update_rows)
            if write_analysis_rows is None:
                for member in forecast.member_ids:
                    output[member][selected] = analysis[:, member]
            else:
                collective_check(topology, lambda: write_analysis_rows(selected, analysis))
    return LocalMemberEnsemble(forecast.layout, output) if output is not None else None


def _require(condition, message):
    if not condition:
        raise ValueError(message)
