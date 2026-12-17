"""Explicit model-time schedules and node-based observation coverage."""

from __future__ import annotations

import hashlib
import json
from collections.abc import Mapping
from dataclasses import dataclass

import numpy as np

CONFIG_KEYS = (
    "observation_times",
    "observation_time_windows",
    "observation_selection",
    "observation_selection_by_time",
)


def observed_fields(options):
    fields = list(options.get("observed_vars", ())) + list(options.get("observed_params", ()))
    return list(dict.fromkeys(fields or options.get("all_observed", ())))


def configuration_identity(options):
    payload = {key: options[key] for key in CONFIG_KEYS if key in options}
    if not payload:
        return None
    payload["observed_fields"] = observed_fields(options)
    payload["vec_inputs"] = list(options.get("vec_inputs", ()))
    raw = json.dumps(
        payload,
        sort_keys=True,
        allow_nan=False,
        default=lambda x: np.asarray(x).tolist(),
    ).encode()
    return "observation-coverage-v2-" + hashlib.sha256(raw).hexdigest()


def explicit_schedule(options, time_grid):
    """Return actual grid times and columns; never silently round explicit times."""
    if "observation_times" not in options and "observation_time_windows" not in options:
        return None
    if "observation_times" in options and "observation_time_windows" in options:
        raise ValueError(
            "Choose observation_times or observation_time_windows, not both"
        )
    grid = np.asarray(time_grid, dtype=float)
    if (
        grid.ndim != 1
        or grid.size < 2
        or not np.isfinite(grid).all()
        or np.any(np.diff(grid) <= 0)
    ):
        raise ValueError(
            "observation schedule requires a finite, increasing model time grid"
        )
    if "observation_times" in options:
        raw = np.asarray(options["observation_times"], dtype=float)
        if raw.ndim != 1:
            raise ValueError("observation_times must be a one-dimensional list")
    else:
        windows = options["observation_time_windows"]
        if not isinstance(windows, (list, tuple)):
            raise ValueError("observation_time_windows must be a list")
        values = []
        for item in windows:
            if not isinstance(item, Mapping) or set(item) != {"start", "stop", "step"}:
                raise ValueError(
                    "Each observation window requires start, stop and step"
                )
            start, stop, step = (float(item[key]) for key in ("start", "stop", "step"))
            if not np.isfinite([start, stop, step]).all() or step <= 0 or stop < start:
                raise ValueError(
                    "observation windows need finite start <= stop and positive step"
                )
            count = int(np.floor((stop - start) / step + 1e-10)) + 1
            if count > len(grid):
                raise ValueError("observation window is denser than the model grid")
            values.extend(start + np.arange(count) * step)
        raw = np.asarray(values, dtype=float)
    if not np.isfinite(raw).all() or np.any(np.diff(raw) <= 0):
        raise ValueError(
            "observation times must be finite, unique and strictly increasing"
        )
    columns = []
    for value in raw:
        col = int(np.argmin(abs(grid - value)))
        tolerance = max(1e-10, abs(value) * np.finfo(float).eps * 32)
        if col == 0 or not np.isclose(grid[col], value, rtol=0, atol=tolerance):
            raise ValueError(
                f"Observation time {value:g} must match a model grid point after t[0]"
            )
        columns.append(col)
    columns = np.asarray(columns, dtype=np.int64)
    if len(np.unique(columns)) != len(columns):
        raise ValueError("Multiple observation times map to one model state")
    return grid[columns], columns, len(columns)


def _selection_specs(options):
    names = set(options.get("vec_inputs", []))
    observed = observed_fields(options)
    if observed:
        names.intersection_update(observed)
    static = options.get("observation_selection", {})
    entries = options.get("observation_selection_by_time", [])
    if not isinstance(static, Mapping) or set(static) - names:
        raise ValueError(
            "observation_selection must map observed field names to selectors"
        )
    if not isinstance(entries, (list, tuple)):
        raise ValueError("observation_selection_by_time must be a list")
    seen = set()
    for entry in entries:
        if not isinstance(entry, Mapping) or set(entry) != {"time", "fields"}:
            raise ValueError("Observation coverage entries require time and fields")
        time = float(entry["time"])
        if not np.isfinite(time) or time in seen:
            raise ValueError("Observation coverage times must be finite and unique")
        seen.add(time)
        if not isinstance(entry["fields"], Mapping) or set(entry["fields"]) - names:
            raise ValueError(
                "Observation coverage fields must name observed variables"
            )
    return static, entries


def _selector_mask(spec, size, coordinates):
    if not isinstance(spec, Mapping):
        raise ValueError("An observation selector must be a mapping")
    keys = set(spec)
    methods = keys & {"indices", "mask", "coordinates"}
    if len(methods) != 1 or keys - {"indices", "mask", "coordinates", "tolerance"}:
        raise ValueError(
            "Choose exactly one observation selector: indices, mask or coordinates"
        )
    method = next(iter(methods))
    if method != "coordinates" and "tolerance" in spec:
        raise ValueError("tolerance applies only to coordinate selectors")
    if method == "mask":
        mask = np.asarray(spec["mask"])
        if (
            mask.shape != (size,)
            or mask.dtype.kind not in "biu"
            or not np.isin(mask, [0, 1]).all()
        ):
            raise ValueError("observation mask must contain one boolean per field node")
        return mask.astype(bool)
    if method == "indices":
        ids = np.asarray(spec["indices"])
        if ids.ndim != 1 or ids.size and ids.dtype.kind not in "iu":
            raise ValueError(
                "observation indices must be a one-dimensional integer list"
            )
        ids = ids.astype(np.int64)
        if np.any(ids < 0) or np.any(ids >= size) or len(np.unique(ids)) != len(ids):
            raise ValueError("observation indices must be unique and within the field")
    else:
        from scipy.spatial import cKDTree

        points = np.asarray(coordinates, dtype=float)
        requested = np.asarray(spec["coordinates"], dtype=float)
        tolerance = float(spec.get("tolerance", np.nan))
        if points.ndim != 2 or points.shape[0] != size or not np.isfinite(points).all():
            raise ValueError(
                "coordinate observations require registered canonical field-node coordinates"
            )
        if requested.size == 0:
            requested = np.empty((0, points.shape[1]))
        if (
            requested.ndim != 2
            or requested.shape[1] != points.shape[1]
            or not np.isfinite(requested).all()
        ):
            raise ValueError(
                "observation coordinates must match the mesh coordinate dimension"
            )
        if not np.isfinite(tolerance) or tolerance < 0:
            raise ValueError(
                "coordinate selectors require an explicit nonnegative tolerance in mesh units"
            )
        if size == 0 and len(requested):
            raise ValueError("coordinate observations require a nonempty field")
        if not len(requested):
            return np.zeros(size, dtype=bool)
        distance, ids = cKDTree(points).query(requested, k=min(2, size))
        if size > 1:
            if np.any(np.isclose(distance[:, 0], distance[:, 1], rtol=0, atol=1e-10)):
                raise ValueError(
                    "observation coordinates have ambiguous nearest nodes; use explicit indices"
                )
            distance, ids = distance[:, 0], ids[:, 0]
        if np.any(distance > tolerance) or len(np.unique(ids)) != len(ids):
            raise ValueError(
                "observation coordinates are outside tolerance or map to duplicate nodes"
            )
    mask = np.zeros(size, dtype=bool)
    mask[ids] = True
    return mask


def field_coordinates(options, field):
    """Use explicitly registered canonical coordinates; never initiate MPI here."""
    coordinates = options.get(
        "observation_node_coordinates",
        options.get("_observation_coordinates", options.get("mesh_coords")),
    )
    return coordinates.get(field) if isinstance(coordinates, Mapping) else coordinates


def field_mask(field, size, options, *, column=None, coordinates=None):
    static, entries = _selection_specs(options)
    spec = static.get(field)
    if not entries:
        return (
            np.ones(size, dtype=bool)
            if spec is None
            else _selector_mask(spec, size, coordinates)
        )
    times = options.get("obs_t")
    if times is None:
        indices = options.get("obs_index", options.get("ind_m"))
        if indices is None or "t" not in options:
            raise ValueError("time-varying observations require the physical observation schedule")
        times = np.asarray(options["t"])[np.asarray(indices, dtype=int)]
    times = np.asarray(times, dtype=float)
    if times.ndim != 1 or not np.isfinite(times).all() or np.any(np.diff(times) <= 0):
        raise ValueError("Observation schedule times must be finite and strictly increasing")
    requested = np.asarray([entry["time"] for entry in entries], dtype=float)
    left = np.searchsorted(times, requested - 1e-10)
    right = np.searchsorted(times, requested + 1e-10, side="right")
    if np.any(right - left != 1):
        raise ValueError("Observation coverage time must match exactly one time in the observation schedule")
    if len(np.unique(left)) != len(left):
        raise ValueError("Multiple observation coverage overrides map to one event")
    field_overrides = {
        event: entry["fields"][field]
        for event, entry in zip(left, entries) if field in entry["fields"]
    }
    if column is None:
        # The static operator needs each node active in at least one event.
        if len(field_overrides) < len(times):
            mask = np.ones(size, dtype=bool) if spec is None else _selector_mask(spec, size, coordinates)
        else:
            mask = np.zeros(size, dtype=bool)
        for override in field_overrides.values():
            mask |= _selector_mask(override, size, coordinates)
        return mask
    if not 0 <= column < len(times):
        raise ValueError("Observation column is outside the observation schedule")
    spec = field_overrides.get(column, spec)
    return (
        np.ones(size, dtype=bool)
        if spec is None
        else _selector_mask(spec, size, coordinates)
    )


def filter_state_rows(rows, options, *, column=None, coordinates=None):
    """Select canonical state blocks without changing their row order."""
    rows = np.asarray(rows, dtype=np.int64)
    if not options.get("observation_selection") and not options.get(
        "observation_selection_by_time"
    ):
        return rows
    names = list(options.get("vec_inputs", []))
    nd = int(options["nd"])
    variable_sizes = options.get("var_nd")
    if variable_sizes is None:
        if not names or nd % len(names):
            raise ValueError(
                "Observation selection needs declared field sizes for this state layout"
            )
        sizes = [nd // len(names)] * len(names)
    elif isinstance(variable_sizes, Mapping):
        sizes = [int(variable_sizes[name]) for name in names]
    else:
        sizes = [int(size) for size in variable_sizes]
    if len(sizes) != len(names) or sum(sizes) != nd or any(size < 0 for size in sizes):
        raise ValueError("Observation field sizes do not match the state layout")
    keep = np.zeros(len(rows), dtype=bool)
    offset = 0
    for name, size in zip(names, sizes):
        positions = np.flatnonzero((rows >= offset) & (rows < offset + size))
        mask = field_mask(
            name,
            size,
            options,
            column=column,
            coordinates=field_coordinates(options, name) if coordinates is None else (
                coordinates.get(name) if isinstance(coordinates, Mapping) else coordinates
            ),
        )
        keep[positions] = mask[rows[positions] - offset]
        offset += size
    return rows[keep]


@dataclass(frozen=True)
class ActiveObservationPlan:
    candidates: np.ndarray
    columns: tuple[np.ndarray, ...]
    active_columns: np.ndarray

    def local_selection(self, column, local_positions):
        active = np.isin(self.candidates, self.columns[int(column)])
        positions = np.flatnonzero(active)
        offsets = np.full(len(active), -1, dtype=np.int64)
        offsets[positions] = np.arange(len(positions))
        local_positions = np.asarray(local_positions, dtype=np.int64)
        local_keep = active[local_positions]
        return positions, local_keep, offsets[local_positions[local_keep]]


def active_plan(candidates, observations, options, *, coordinates=None):
    from ICESEE.src.utils.localization import active_observation_std

    candidates = np.asarray(candidates, dtype=np.int64)
    data = np.asarray(observations)
    if (
        candidates.ndim != 1
        or len(np.unique(candidates)) != len(candidates)
        or data.ndim != 2
        or np.any(candidates < 0)
        or np.any(candidates >= data.shape[0])
    ):
        raise ValueError(
            "Invalid canonical observation candidates or observation matrix"
        )
    expected = int(options.get("number_obs_instants", data.shape[1]))
    if data.shape[1] != expected:
        raise ValueError(
            "Cached observation columns do not match the configured schedule"
        )
    columns = []
    for column in range(data.shape[1]):
        rows = filter_state_rows(
            candidates, options, column=column, coordinates=coordinates
        )
        rows = rows[~np.isnan(data[rows, column])]
        if not np.isfinite(data[rows, column]).all():
            raise ValueError("Active observations contain infinity")
        if (
            len(rows)
            and str(options.get("enkf_observation_error_mode", "")).lower()
            == "stochastic_r"
        ):
            active_observation_std(options, column, rows)
        columns.append(rows)
    return ActiveObservationPlan(
        candidates,
        tuple(columns),
        np.array([i for i, rows in enumerate(columns) if len(rows)], dtype=np.int64),
    )


def _coordinate_match_digest(options):
    """Identify the actual canonical nodes used by coordinate-based selectors."""
    static, entries = _selection_specs(options)
    selections = [static, *(entry["fields"] for entry in entries)]
    digest = hashlib.sha256()
    found = False
    for selection in selections:
        for field, selector in sorted(selection.items()):
            if not isinstance(selector, Mapping) or "coordinates" not in selector:
                continue
            coords = field_coordinates(options, field)
            if coords is None:
                raise ValueError(f"Missing canonical coordinates to verify observation locations for {field}")
            rows = np.flatnonzero(_selector_mask(selector, len(coords), coords))
            digest.update(np.asarray([rows.size], dtype="<i8").tobytes())
            digest.update(rows.astype("<i8", copy=False).tobytes())
            found = True
    return digest.hexdigest() if found else None


def _synthetic_observation_seed(options):
    return int(options.get("synthetic_observation_seed",
               int(options.get("base_seed", options.get("seed", 42))) + 2000003))


def write_artifact_metadata(handle, options):
    identity = configuration_identity(options)
    handle.attrs["observation_configuration_id"] = (
        identity or "legacy-regular-all-nodes"
    )
    handle.attrs["observed_fields"] = json.dumps(observed_fields(options))
    handle.attrs["observed_field_layout"] = json.dumps(list(options.get("vec_inputs", ())))
    handle.attrs["synthetic_observation_seed"] = _synthetic_observation_seed(options)
    if "sig_obs" in options:
        handle.attrs["observation_std_by_field"] = np.asarray(options["sig_obs"], dtype=float).ravel()
    matches = _coordinate_match_digest(options)
    if matches is not None:
        handle.attrs["observation_coordinate_matches"] = matches
    handle.attrs["R_layout"] = "observations_by_state"
    handle.attrs["R_quantity"] = "standard_deviation"
    for key, values in (("obs_index", options["ind_m"]), ("obs_t", options["obs_t"])):
        if key not in handle:
            handle.create_dataset(key, data=np.asarray(values))


def validate_artifact(handle, options, indices):
    expected = configuration_identity(options) or "legacy-regular-all-nodes"
    actual = handle.attrs.get("observation_configuration_id")
    if isinstance(actual, bytes):
        actual = actual.decode()
    if (
        actual is not None
        and actual != expected
        or actual is None
        and configuration_identity(options) is not None
    ):
        raise ValueError(
            "Cached observations use another coverage configuration; regenerate observations"
        )
    if "observed_fields" in handle.attrs:
        if json.loads(handle.attrs["observed_fields"]) != observed_fields(options) or (
            json.loads(handle.attrs["observed_field_layout"]) != list(options.get("vec_inputs", ()))
        ):
            raise ValueError("Cached observed fields differ; regenerate observations from cached truth")
    if "observation_std_by_field" in handle.attrs and "sig_obs" in options:
        if not np.array_equal(handle.attrs["observation_std_by_field"], np.asarray(options["sig_obs"], dtype=float).ravel()):
            raise ValueError("Cached observation standard deviations differ; regenerate observations from cached truth")
    if "synthetic_observation_seed" in handle.attrs and handle.attrs["synthetic_observation_seed"] != _synthetic_observation_seed(options):
        raise ValueError("Cached observation seed differs; regenerate observations from cached truth")
    if "observation_coordinate_matches" in handle.attrs:
        if handle.attrs["observation_coordinate_matches"] != _coordinate_match_digest(options):
            raise ValueError("Cached observation coordinates select different nodes; regenerate observations from cached truth")
    index_key = "obs_index" if "obs_index" in handle else "ind_m"
    if index_key in handle and not np.array_equal(handle[index_key][:], indices):
        raise ValueError("Cached observation times differ; regenerate observations from cached truth")
    if "obs_t" in handle:
        times = options.get("obs_t")
        if times is None and "t" in options:
            times = np.asarray(options["t"])[np.asarray(indices, dtype=int)]
        if times is not None:
            saved = np.asarray(handle["obs_t"])
            if saved.shape != np.shape(times) or not np.allclose(saved, times, rtol=0, atol=1e-10):
                raise ValueError("Cached physical observation times differ; regenerate observations from cached truth")


def prepare_availability(options, path):
    """Collectively validate an artifact and identify empty observation columns.

    Only world root reads observation rows. Errors are broadcast before any rank
    enters the forecast loop, including ranks with no model ownership.
    """
    import h5py

    comm = options.get("comm_world")
    rank = comm.Get_rank() if comm is not None else 0
    payload = None
    if rank == 0:
        try:
            with h5py.File(path, "r") as handle:
                validate_artifact(handle, options, options["obs_index"])
                if "hu_obs" not in handle and "hu_obs_compact" in handle:
                    data = handle["hu_obs_compact"]
                    if data.shape[1] != int(options["number_obs_instants"]):
                        raise ValueError(
                            "Compact observation columns do not match the configured schedule"
                        )
                    availability = []
                    for column in range(data.shape[1]):
                        values = data[:, column]
                        keep = (
                            np.asarray(handle["obs_active"][:, column], dtype=bool)
                            if "obs_active" in handle
                            else np.ones(len(values), dtype=bool)
                        )
                        keep &= ~np.isnan(values)
                        if not np.isfinite(values[keep]).all():
                            raise ValueError(
                                "Active compact observations contain infinity"
                            )
                        if (
                            str(options.get("enkf_observation_error_mode", "")).lower()
                            == "stochastic_r"
                        ):
                            sigma = np.asarray(handle["obs_std"][:])[keep]
                            if not np.isfinite(sigma).all() or np.any(sigma <= 0):
                                raise ValueError(
                                    "Active compact observation errors must be finite and positive"
                                )
                        availability.append(bool(np.any(keep)))
                    payload = (np.asarray(availability, dtype=bool), None)
                else:
                    payload = (_dense_availability(handle, options), None)
        except Exception as exc:
            payload = (None, f"{type(exc).__name__}: {exc}")
    availability, error = comm.bcast(payload, root=0) if comm is not None else payload
    if error:
        raise ValueError("Observation coverage validation failed: " + error)
    return availability


def _dense_availability(handle, options):
    from ICESEE.src.utils.utils import UtilsFunctions
    from ICESEE.src.utils.tools import load_bed_masks_from_h5

    data = handle["hu_obs"]
    if data.ndim != 2 or data.shape[1] != int(options["number_obs_instants"]):
        raise ValueError("Observation matrix does not match the configured schedule")
    canonical = dict(
        options,
        nd=data.shape[0],
        default_run=True,
        even_distribution=True,
        subcomm=None,
        comm_world=None,
    )
    static, cols, snapshots, mapping = load_bed_masks_from_h5(handle)
    canonical.update(
        bed_mask_map_static=static, bed_mask_map_cols=cols, bed_snap_cols=snapshots
    )
    utils = UtilsFunctions(canonical)
    availability = []
    for column in range(data.shape[1]):
        rows = utils.H_indices(data.shape[0], km=column)
        rows = np.sort(rows)
        values = data[rows, column]
        rows = rows[~np.isnan(values)]
        if not np.isfinite(values[~np.isnan(values)]).all():
            raise ValueError("Active observations contain infinity")
        if (
            rows.size
            and str(options.get("enkf_observation_error_mode", "")).lower()
            == "stochastic_r"
        ):
            from ICESEE.src.utils.localization import active_observation_std

            errors = handle["R"]
            if errors.ndim == 1:
                sigma = errors[rows]
            elif errors.shape[0] == data.shape[1] and errors.shape[1] == data.shape[0]:
                sigma = errors[column, rows]
            elif errors.shape == data.shape:
                sigma = errors[rows, column]
            else:
                raise ValueError("Observation error array has an incompatible shape")
            active_observation_std({"error_R": sigma}, 0, np.arange(len(rows)))
        availability.append(bool(rows.size))
    return np.asarray(availability, dtype=bool)


def artifact_active_mask(handle, rows, column, options, *, partition=slice(None)):
    """Identify usable observations in this partition of the operator rows."""
    rows = np.asarray(rows, dtype=np.int64)
    selected = rows[partition]
    if "hu_obs_compact" in handle:
        data = handle["hu_obs_compact"]
        if data.shape[0] != len(rows) or (
            "obs_indices" in handle
            and not np.array_equal(handle["obs_indices"][partition], selected)
        ):
            raise ValueError(
                "Compact observation registry differs from analysis row ordering"
            )
        values = data[partition, int(column)]
        keep = (
            np.asarray(handle["obs_active"][partition, int(column)], dtype=bool)
            if "obs_active" in handle
            else np.ones(len(selected), dtype=bool)
        )
    else:
        order = np.argsort(selected)
        values = np.empty(len(selected))
        values[order] = handle["hu_obs"][selected[order], int(column)]
        keep = np.ones(len(selected), dtype=bool)
    keep &= ~np.isnan(values)
    if options.get("observation_selection") or options.get("observation_selection_by_time"):
        keep &= np.isin(selected, filter_state_rows(selected, options, column=column))
    if not np.isfinite(values[keep]).all():
        raise ValueError("Active observations contain infinity")
    return keep


def artifact_observation_std(handle, rows, column, positions):
    """Read compact or dense observation errors in the supplied operator order."""
    if "obs_std" in handle:
        # Positions are monotone even when canonical state rows are permuted.
        sigma = np.asarray(handle["obs_std"][positions], dtype=float)
    elif "R" in handle:
        errors = handle["R"]
        selected = rows[positions]
        order = np.argsort(selected)
        sigma = np.empty(len(selected))
        if errors.ndim == 1:
            sigma[order] = errors[selected[order]]
        elif handle.attrs.get("R_layout") == "observations_by_state" or (
            errors.shape[0] == handle["hu_obs"].shape[1]
        ):
            sigma[order] = errors[int(column), selected[order]]
        else:
            sigma[order] = errors[selected[order], int(column)]
    else:
        raise ValueError("stochastic_R requires obs_std or R standard deviations")
    if not np.isfinite(sigma).all() or np.any(sigma <= 0):
        raise ValueError("Active observation errors must be finite positive standard deviations")
    return sigma


def bind_experiment_identity(options):
    """Make changed observation coverage incompatible with an old restart."""
    identity = configuration_identity(options)
    if identity is None:
        return options
    existing = options.get("scientific_experiment_id")
    if existing != identity and not str(existing or "").endswith(":" + identity):
        options["scientific_experiment_id"] = (
            str(existing) + ":" + identity if existing else identity
        )
    return options
