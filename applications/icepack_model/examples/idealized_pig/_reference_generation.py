"""Independent truth/background generation without ensemble allocation."""
import json
from pathlib import Path


def observation_perturbation_streams(options, m_obs):
    """Bind stochastic EnKF perturbations to survey columns, including skipped dates.

    Paired schedules can keep the original draws at shared dates by assigning
    distinct new IDs to inserted surveys. Preserve historical restart IDs when
    the original one-based column order is implicit.
    """
    import hashlib
    key = "observation_perturbation_stream_ids"
    if key not in options:
        return range(1, m_obs + 1), ""
    if (str(options.get("filter_type", "EnKF")).lower() != "enkf"
            or str(options.get("enkf_observation_error_mode", "")).lower() != "stochastic_r"):
        raise ValueError(f"{key} requires EnKF with stochastic_R")
    ids = options[key]
    if (not isinstance(ids, list) or len(ids) != m_obs
            or any(type(value) is not int or value <= 0 for value in ids)
            or len(set(ids)) != m_obs):
        raise ValueError(f"{key} must be a list of {m_obs} unique positive integers")
    payload = json.dumps([int(options.get("base_seed", 42)), ids], separators=(",", ":"))
    return tuple(ids), ":enkf-perturbations-v1:" + hashlib.sha256(payload.encode()).hexdigest()


def observation_file_sha256(path):
    """Pin the exact external observations used by a restartable run."""
    import hashlib
    digest = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def require_consistent_observation_arrays(world, observations, errors):
    """Collectively refuse rank-local differences in loaded observation data."""
    import hashlib
    import numpy as np
    error, value = None, None
    try:
        digest = hashlib.sha256()
        for array in (observations, errors):
            data = np.asarray(array)
            if data.dtype.kind not in 'fiu':
                raise ValueError('observation arrays must have real numeric dtypes')
            data = np.ascontiguousarray(data)
            digest.update(data.dtype.str.encode('ascii') + b'\0')
            digest.update(np.asarray([data.ndim], dtype='<i8').tobytes())
            digest.update(np.asarray(data.shape, dtype='<i8').tobytes())
            if data.size:
                digest.update(memoryview(data).cast('B'))
        value = digest.hexdigest()
    except Exception as exc:
        error = f'{type(exc).__name__}: {exc}'
    peers = world.allgather((error, value))
    failures = [item[0] for item in peers if item[0]]
    if failures:
        raise ValueError('external observation array hashing failed: ' + '; '.join(failures))
    if any(item[1] != value for item in peers):
        raise ValueError('external observation arrays differ across ranks')
    return value


def validate_external_active_plan(plan, options):
    """Reject a silent no-observation analysis; validate errors only where active."""
    from ICESEE.src.utils.localization import active_observation_std
    counts = [len(rows) for rows in plan.columns]
    if options.get('analysis_enabled', True) and not any(counts):
        raise ValueError('external analysis is enabled but no finite active observations exist')
    for column, rows in enumerate(plan.columns):
        if len(rows):
            active_observation_std(options, column, rows)
    return {'active_events': sum(count > 0 for count in counts), 'active_rows_total': sum(counts)}


def external_observation_path(options):
    """Select an explicitly external, read-only packed observation artifact.

    This path is distinct from synthetic reference reuse. Never put an input
    inside the writable output directory, which may be cleaned on a fresh run.
    """
    value = options.get('observation_data_file')
    if value is None:
        return None
    if not isinstance(value, (str, Path)) or not str(value).strip():
        raise ValueError('observation_data_file must name an external observation file')
    if options.get('reference_data_path') or options.get('reference_generation_only'):
        raise ValueError('external observations cannot be combined with synthetic reference generation or reuse')
    if options.get('diagnostic_fork_checkpoint'):
        raise ValueError('external observations do not support synthetic diagnostic forks')
    if not options.get('resume_from_checkpoint', False) and options.get('initial_perturbation_vars'):
        raise ValueError('PIG mode 3 cold start does not apply initial_perturbation_vars; use a supported initial ensemble instead')
    from ._geometry_prior import geometry_prior
    prior = geometry_prior(options)
    if not options.get('resume_from_checkpoint', False) and prior is None and options.get('pig_allow_shared_geometry_prior') is not True:
        raise ValueError('external cold start requires pig_allow_shared_geometry_prior=true to acknowledge identical initial geometry')
    if any(bool(options.get(k, False)) for k in
           ('generate_true_state', 'generate_nurged_state', 'generate_synthetic_obs')):
        raise ValueError('external observations require all synthetic generation flags to be false')
    filter_type = str(options.get('filter_type', 'EnKF')).upper()
    if filter_type == 'ENKF' and str(options.get('enkf_observation_error_mode', '')).lower() != 'stochastic_r':
        raise ValueError('external EnKF observations require stochastic_R so supplied observation errors are used')
    if filter_type == 'LETKF' and str(options.get('observation_error_model', '')).lower() != 'diagonal':
        raise ValueError('external LETKF observations require a diagonal observation-error model')
    if filter_type not in {'ENKF', 'LETKF'}:
        raise ValueError('external observations support only EnKF and LETKF in PIG mode 3')
    path = Path(value).expanduser().resolve()
    output = Path(options.get('data_path') or '_modelrun_datasets').expanduser().resolve()
    if path == output or output in path.parents:
        raise ValueError('external observation file must be outside the output directory')
    if not path.is_file():
        raise FileNotFoundError(f'external observation file not found: {path}')
    return path


def validate_external_observation_artifact(handle, options, nd, indices):
    """Check the explicitly declared packed, node-aligned observation contract.

    R holds standard deviations, not variances. Field units are required as
    metadata; this reader does not convert or independently verify those units.
    Missing observations are NaN; active values and errors are checked after
    applying the configured observation coverage in ``active_plan``.
    """
    import hashlib
    import numpy as np
    from ICESEE.src.utils.observation_coverage import observed_fields, validate_artifact

    def text_attr(name):
        value = handle.attrs.get(name)
        return value.decode('utf-8') if isinstance(value, bytes) else value

    if text_attr('R_quantity') != 'standard_deviation' or text_attr('R_layout') != 'observations_by_state':
        raise ValueError('external observations must declare R_quantity=standard_deviation and R_layout=observations_by_state')
    if text_attr('observation_operator') != 'identity_state_rows':
        raise ValueError('external observations currently require observation_operator=identity_state_rows')
    if text_attr('observation_time_units') != 'model_years_since_start':
        raise ValueError('external observation_time_units must be model_years_since_start; no time conversion is performed')
    file_origin = text_attr('observation_time_origin')
    expected_origin = options.get('observation_time_origin')
    if (not isinstance(file_origin, str) or not file_origin.strip()
            or not isinstance(expected_origin, str) or not expected_origin.strip()
            or file_origin != expected_origin):
        raise ValueError('external observation_time_origin must exactly match the configured nonempty origin; no calendar conversion is performed')
    calendar = text_attr('observation_calendar')
    expected_calendar = options.get('observation_calendar')
    if (not isinstance(calendar, str) or not calendar.strip()
            or not isinstance(expected_calendar, str) or not expected_calendar.strip()
            or calendar != expected_calendar):
        raise ValueError('external observation_calendar must match the configured calendar; no conversion is performed')
    try:
        units = json.loads(text_attr('observation_units'))
    except (TypeError, ValueError) as exc:
        raise ValueError('external observations require observation_units as a JSON field-to-unit mapping') from exc
    fields = observed_fields(options)
    if (not isinstance(units, dict) or not fields
            or any(not isinstance(units.get(field), str) or not units[field].strip() for field in fields)):
        raise ValueError('observation_units must declare a nonempty unit for every observed field')
    expected_units = options.get('observation_expected_units')
    if (not isinstance(expected_units, dict)
            or set(expected_units) != set(fields)
            or any(not isinstance(expected_units.get(field), str)
                   or not expected_units[field].strip() for field in fields)):
        raise ValueError('observation_expected_units must explicitly name every observed field and its model units')
    if any(units[field] != expected_units[field] for field in fields):
        raise ValueError('observation units do not match observation_expected_units; no conversion is performed')
    try:
        declared_fields = json.loads(text_attr('observed_fields'))
        declared_layout = json.loads(text_attr('observed_field_layout'))
    except (TypeError, ValueError) as exc:
        raise ValueError('external observations require observed_fields and observed_field_layout JSON metadata') from exc
    if declared_fields != fields or declared_layout != list(options.get('vec_inputs', ())):
        raise ValueError('external observed fields or packed state layout do not match configuration')
    coordinate_system = text_attr('observation_coordinate_system')
    expected_coordinate_system = options.get('observation_coordinate_system')
    if (not isinstance(coordinate_system, str) or not coordinate_system.strip()
            or not isinstance(expected_coordinate_system, str) or not expected_coordinate_system.strip()
            or coordinate_system != expected_coordinate_system):
        raise ValueError('external observation_coordinate_system must match the configured coordinate system; no conversion is performed')
    coordinate_units = text_attr('observation_coordinate_units')
    expected_coordinate_units = options.get('observation_coordinate_units')
    if (not isinstance(coordinate_units, str) or not coordinate_units.strip()
            or not isinstance(expected_coordinate_units, str) or not expected_coordinate_units.strip()
            or coordinate_units != expected_coordinate_units):
        raise ValueError('external observation_coordinate_units must match the configured units; no conversion is performed')
    layout = list(options.get('vec_inputs', ()))
    coordinates = np.asarray(options.get('_observation_coordinates'), dtype=float)
    if (not layout or int(nd) % len(layout) != 0
            or coordinates.shape != (int(nd) // len(layout), 2)
            or not np.isfinite(coordinates).all()):
        raise ValueError('external observations require finite canonical PIG node coordinates matching every state field')
    if len(np.unique(coordinates, axis=0)) != len(coordinates):
        raise ValueError('external observation binding requires unique canonical node coordinates')
    shape = np.asarray(coordinates.shape, dtype='<i8').tobytes()
    expected_hash = hashlib.sha256(shape + np.ascontiguousarray(coordinates, dtype='<f8').tobytes()).hexdigest()
    if text_attr('observation_node_coordinates_sha256') != expected_hash:
        raise ValueError('external observation node-coordinate hash does not match the current canonical mesh ordering')
    events = np.asarray(indices, dtype=int)
    if ('hu_obs' not in handle or 'R' not in handle
            or handle['hu_obs'].shape != (int(nd), len(events))
            or handle['R'].shape != (len(events), int(nd))):
        raise ValueError('external observations require hu_obs[state,event] and R[event,state] matching the configured grid')
    if handle['hu_obs'].dtype.kind not in 'fiu' or handle['R'].dtype.kind not in 'fiu':
        raise ValueError('external observation arrays must have real numeric dtypes')
    if 'obs_index' not in handle or 'obs_t' not in handle:
        raise ValueError('external observations require explicit obs_index and obs_t datasets')
    grid = np.asarray(options.get('t', []), dtype=float)
    physical_times = np.asarray(handle['obs_t'][:], dtype=float)
    if (events.ndim != 1 or np.any(events <= 0) or np.any(np.diff(events) <= 0)
            or grid.ndim != 1 or len(grid) < 2 or not np.isfinite(grid).all()
            or (events.size and int(events[-1]) >= len(grid))
            or physical_times.shape != events.shape or not np.isfinite(physical_times).all()
            or not np.allclose(physical_times, grid[events], rtol=0, atol=1e-10)):
        raise ValueError('external observation times must match distinct positive model-grid times')
    # Synthetic-generator seed and per-field synthetic sigmas are irrelevant
    # to real observations, whose actual per-event errors are stored in R.
    class CoverageOnly:
        attrs = {key: handle.attrs[key] for key in handle.attrs
                 if key not in {'synthetic_observation_seed', 'observation_std_by_field'}}
        def __contains__(self, name):
            return name in handle
        def __getitem__(self, name):
            return handle[name]
    try:
        validate_artifact(CoverageOnly(), options, events)
    except ValueError as exc:
        raise ValueError('external observation metadata or schedule is incompatible with the configured coverage') from exc


def build_reference_context(options, initialize_model, comm):
    names = ('h', 'h0', 's', 's0', 'u', 'bed', 'zF', 'grounded', 'floating',
             'A0', 'beta0', 'smb', 'basal_melt_field', 'Q', 'V', 'solver')
    values = initialize_model(**dict(options, comm=comm))
    if len(values) != len(names):
        raise ValueError('reference initializer returned an unexpected field layout')
    options.update(zip(names, values))
    options['comm'] = comm
    options['nd'] = int(options['h0'].dat.data.size*options['total_state_param_vars'])
    return options['nd']


def validate_reference_only(options, world_size):
    if not options.get('reference_generation_only', False):
        return False
    if world_size != 1:
        raise ValueError('reference_generation_only requires one MPI rank')
    if any(options.get(key) for key in ('resume_from_checkpoint', 'diagnostic_fork_checkpoint',
                                       'reference_data_path', 'run_stop_time')):
        raise ValueError('reference generation requires a fresh full trajectory')
    truth = bool(options.get('generate_true_state', False))
    background = bool(options.get('generate_nurged_state', False))
    if truth == background:
        raise ValueError('select exactly one of truth or background generation')
    if options.get('generate_synthetic_obs', False) and not truth:
        raise ValueError('generate observations in the truth job only')
    return True


def existing_references_match(options, nd, *, require_truth=False):
    """Allow regeneration only in a directory with no reference artifacts."""
    import h5py
    from ICESEE.src.utils.observation_coverage import validate_artifact

    obs_path = Path(options["synthetic_obs_file"])
    truth_path = Path(options["true_nurged_file"])
    if not any(path.exists() or path.is_symlink() for path in (obs_path, truth_path)):
        return False
    with h5py.File(obs_path, "r") as obs:
        validate_artifact(obs, options, options.get("obs_index", []))
        shape = obs["hu_obs"].shape
        if ("R" not in obs or len(shape) != 2 or shape[0] != nd
                or shape[1] != int(options.get("number_obs_instants", shape[1]))):
            raise ValueError("Cached observations disagree with the configured state or schedule")
    if require_truth or options.get("generate_true_state", True):
        with h5py.File(truth_path, "r") as truth:
            if truth["true_state"].shape != (nd, int(options["nt"]) + 1):
                raise ValueError("Cached truth does not match the configured time grid")
    return True


def finish_reference_generation(options, h5_module):
    path = Path(options['data_path'])
    name = 'true_state' if options.get('generate_true_state') else 'nurged_state'
    expected = (int(options['nd']), int(options['nt']) + 1)
    with h5_module.File(options['true_nurged_file'], 'r') as handle:
        if handle[name].shape != expected:
            raise ValueError('generated reference shape disagrees with configured time grid')
    manifest = dict(generation_complete=True, dataset=name, shape=expected,
                    dt=float(options['dt']), final_time=float(options['nt'])*float(options['dt']),
                    basal_melt_spatial_policy=options.get('basal_melt_spatial_policy', 'evolving_depth'),
                    scientific_experiment_id=options.get('scientific_experiment_id'))
    temporary = path/'reference_manifest.json.tmp'
    temporary.write_text(json.dumps(manifest, indent=2)+'\n')
    temporary.replace(path/'reference_manifest.json')
    return manifest
