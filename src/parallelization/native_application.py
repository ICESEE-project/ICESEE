"""Shared application-independent Mode-3 orchestration.

Setup and adapters supply model fields and physics. Analysis policies must
explicitly advertise scientific features they implement. The default policy
uses one spatial rank/member; spatial adapters require an explicit policy.
Existing specialized runners remain available during parity validation.
"""
from __future__ import annotations
from ICESEE.src.utils.timestep_contract import (
    TIME_GRID_CONTRACT, observation_is_due, observation_cycle_steps, completed_observations,
    prepare_timestep_contract,
)
import os
import h5py
import numpy as np
from mpi4py import MPI
from ICESEE.applications.supported_models import SupportedModels
from ICESEE.src.EnKF._generate_synthetic_observations import (
    generate_synthetic_observations,
)
from ICESEE.src.EnKF._generate_true_wrong_state import generate_true_wrong_state
from ICESEE.src.parallelization.distributed_checkpoint import (
    save_distributed_checkpoint,
)
from ICESEE.src.parallelization.distributed_mode3_registry import (
    register_execution_mode_3,
)
from ICESEE.src.parallelization.distributed_native_cycle import (
    NativeObservationBatch,
    run_native_global_analysis_cycle,
)
from ICESEE.src.parallelization.distributed_native_runtime import (
    initialize_native_member_pool,
)
from ICESEE.src.parallelization.distributed_topology import (
    create_distributed_topology,
    register_topology_run_metadata,
)
from ICESEE.src.utils.icesee_context import (
    normalize_execution_mode,
    normalize_icesee_kwargs,
)
from ICESEE.src.utils.localization import active_observation_std, prepare_random_field_coordinates
from ICESEE.src.utils.tools import save_all_data
from ICESEE.src.utils.performance import emit_performance_report, register_run_metadata
from ICESEE.src.utils.utils import UtilsFunctions

_SUPPORTED_ERROR_MODES = {"legacy_prior_anomalies", "stochastic_r"}
_DEFAULT_RUN_ID = "native-application-mode3"

def run_native_application(*, adapter, setup, analysis_cycle=run_native_global_analysis_cycle, supported_features=(), **icesee_kwargs):
    """Shared native lifecycle; model physics is supplied by setup and adapter.

    Models may provide an analysis-cycle policy for localization/inference.
    Unsupported scientific options are rejected rather than silently dropped.
    """
    if icesee_kwargs.get("resume_from_checkpoint", False):
        raise NotImplementedError(
            "This native application policy has no validated restart binding; "
            "refusing to overwrite a requested resume")
    for key in ("localization_flag", "inference_plugin_enabled", "inversion_flag"):
        if icesee_kwargs.get(key, False) and key not in supported_features:
            raise NotImplementedError(f"Native application policy does not implement {key}")
    if not callable(setup) or not callable(analysis_cycle):
        raise TypeError("setup and analysis_cycle must be callable")

    icesee_kwargs = normalize_icesee_kwargs(icesee_kwargs)
    normalize_execution_mode(icesee_kwargs, expected=3)

    if int(icesee_kwargs.get("model_nprocs") or 1) != 1:
        raise NotImplementedError("This whole-member policy requires model_nprocs=1; register a spatial policy")
    world = MPI.COMM_WORLD
    world_rank = int(world.Get_rank())

    global_start_time = MPI.Wtime()
    time_forecast_step = 0.0
    time_forecast_file_writing = 0.0

    model = icesee_kwargs.get("model_name")
    Nens = int(icesee_kwargs["Nens"])

    model_module = SupportedModels(
        model=model, verbose=icesee_kwargs.get("verbose")
    ).call_model()
    icesee_kwargs.update(
        {
            "model_module": model_module,
            "vec_inputs_old": icesee_kwargs.get("vec_inputs"),
            "model_nprocs": icesee_kwargs.get("model_nprocs") or 1,
        }
    )
    icesee_kwargs["observed_vars_params"] = list(
        icesee_kwargs.get("observed_vars", [])
    ) + list(icesee_kwargs.get("observed_params", []))
    icesee_kwargs["all_observed"] = icesee_kwargs["observed_vars_params"]

    # --- static config: rank-independent, no broadcast needed (see module
    # docstring). ---
    icesee_kwargs = setup(icesee_kwargs)
    nt = int(icesee_kwargs["nt"])
    nd = int(icesee_kwargs["nd"])
    prepare_random_field_coordinates(icesee_kwargs)

    _modelrun_datasets = icesee_kwargs.get("data_path") or "_modelrun_datasets"
    os.environ["ICESEE_RESULTS_DIR"] = str(_modelrun_datasets)
    from ICESEE.src.utils.observation_coverage import bind_experiment_identity
    bind_experiment_identity(icesee_kwargs)
    prepare_timestep_contract(world, _modelrun_datasets, time_grid=icesee_kwargs.get("t"),
                              process_noise_normalization=icesee_kwargs.get("process_noise_normalization", "legacy_run_length"),
                              scientific_experiment_id=icesee_kwargs.get("scientific_experiment_id"))
    if world_rank == 0 and not os.path.exists(_modelrun_datasets):
        os.makedirs(_modelrun_datasets, exist_ok=True)
    world.Barrier()

    _true_nurged = f"{_modelrun_datasets}/true_nurged_states.h5"
    _synthetic_obs = f"{_modelrun_datasets}/synthetic_obs.h5"
    icesee_kwargs.update(
        {"true_nurged_file": _true_nurged, "synthetic_obs_file": _synthetic_obs}
    )

    # --- setup phase: real world root only (see module docstring -- the
    # two generic generators hardcode a single-rank identity and would race
    # or duplicate-write if run from every rank). Non-root ranks keep this
    # timing at 0.0; the MPI.MAX reduction below picks up root's real
    # value, matching modes 0/1/2's timing-aggregation pattern. ---
    true_wrong_time = 0.0
    observation_time = 0.0
    setup_error = None
    if world_rank == 0:
        try:
            _t = MPI.Wtime()
            icesee_kwargs = generate_true_wrong_state(**icesee_kwargs)
            true_wrong_time = MPI.Wtime() - _t
            _t = MPI.Wtime()
            icesee_kwargs = generate_synthetic_observations(**icesee_kwargs)
            observation_time = MPI.Wtime() - _t
        except Exception as exc:
            setup_error = f"{type(exc).__name__}: {exc}"
    setup_error = world.bcast(setup_error,root=0)
    if setup_error:
        raise RuntimeError("Native reference setup failed: "+setup_error)
    world.Barrier()

    with h5py.File(_synthetic_obs, "r") as f:
        hu_obs = f["hu_obs"][:]
        error_R = f["R"][:]
    icesee_kwargs["error_R"] = error_R

    topology = create_distributed_topology(world, spatial_ranks=1)
    pool = initialize_native_member_pool(adapter, topology, icesee_kwargs)

    obs_indices = np.asarray(
        UtilsFunctions(icesee_kwargs).JObs_indices(nd), dtype=np.int64
    )
    error_mode = str(
        icesee_kwargs.get("enkf_observation_error_mode", "legacy_prior_anomalies")
    ).lower()
    if error_mode not in _SUPPORTED_ERROR_MODES:
        raise NotImplementedError(
            "Native runtime supports "
            "'legacy_prior_anomalies' and 'stochastic_R' observation-error "
            f"modes; got {error_mode!r}. See the module docstring for why "
            "'generated_R' is not (yet) supported here."
        )
    base_seed = int(icesee_kwargs.get("base_seed", 42))

    obs_t, ind_m, m_obs = UtilsFunctions(icesee_kwargs).generate_observation_schedule(
        **icesee_kwargs
    )
    icesee_kwargs.update(
        {"obs_t": obs_t, "obs_index": ind_m, "number_obs_instants": m_obs, "m_obs": m_obs}
    )
    from ICESEE.src.utils.observation_coverage import active_plan, validate_artifact, configuration_identity
    with h5py.File(_synthetic_obs,"r") as handle:
        validate_artifact(handle,icesee_kwargs,ind_m)
    observation_plan = active_plan(obs_indices,hu_obs,icesee_kwargs)
    km = 0
    analysis_events = 0
    if callable(getattr(analysis_cycle, "initialize", None)):
        analysis_cycle.initialize(pool, adapter, topology=topology,
                                  icesee_kwargs=icesee_kwargs)

    run_id = str(icesee_kwargs.get("run_id", _DEFAULT_RUN_ID))
    coverage_id = configuration_identity(icesee_kwargs)
    if coverage_id is not None:
        run_id += ":"+coverage_id
    history_root = os.path.join(_modelrun_datasets, "_mode3_state_history")
    initial_root = os.path.join(history_root, "initial_condition")
    steps_root = os.path.join(history_root, "steps")

    # --- initial (pre-forecast) native ensemble, written once before the
    # timestep loop -- the mode-3 equivalent of modes 0-2's ensemble column
    # 0 (see module docstring for the checkpoint directory layout). ---
    init_file_time = 0.0
    _t = MPI.Wtime()
    save_distributed_checkpoint(
        initial_root,
        0,
        pool.snapshot_owned(),
        topology,
        run_id=run_id,
        metadata={"Nens": Nens, "description": "initial (pre-forecast) ensemble"},
    )
    init_file_time = MPI.Wtime() - _t

    for k in range(nt):
        icesee_kwargs.update(k=k, km=km)
        event_due = observation_is_due(k, km, ind_m[:m_obs])
        do_analysis = event_due and bool(observation_plan.columns[km].size)
        icesee_kwargs["_analysis_event_active"] = bool(do_analysis)
        batches = []
        if do_analysis:
            active_rows = observation_plan.columns[km]
            d = np.asarray(hu_obs[active_rows,km],dtype=np.float64)
            member_errors = None
            if error_mode == "stochastic_r":
                sigma = active_observation_std(icesee_kwargs, km, active_rows)
                obs_seed = base_seed + 1000003 * (km + 1)
                rng = np.random.default_rng(obs_seed)
                eta = rng.standard_normal((active_rows.size, Nens)) * sigma[:, None]
                eta -= np.mean(eta, axis=1, keepdims=True)
                member_errors = {
                    member_id: eta[:, member_id] for member_id in pool.member_ids
                }
            batches.append(
                NativeObservationBatch(
                    observation_ids=active_rows,
                    values=d,
                    member_errors=member_errors,
                    observation_variances=(sigma**2 if error_mode=="stochastic_r" else None),
                )
            )

        # run_native_global_analysis_cycle fuses the forecast and (when
        # scheduled) analysis update into one call at this API boundary, so
        # unlike modes 0-2 the two cannot be timed separately here; the
        # combined per-step cost is reported as forecast_step_time.
        _t = MPI.Wtime()
        result = analysis_cycle(
            pool,
            adapter,
            k,
            batches,
            number_of_batches=(1 if do_analysis else 0),
            topology=topology,
            icesee_kwargs=icesee_kwargs,
            error_mode=error_mode,
        )
        time_forecast_step += MPI.Wtime() - _t
        if do_analysis:
            analysis_events += 1
        if event_due:
            km += 1

        _t = MPI.Wtime()
        save_distributed_checkpoint(
            steps_root,
            k,
            result.local_analysis,
            topology,
            run_id=run_id,
            metadata={
                "Nens": Nens,
                "observation_rows": result.observation_rows,
                "error_mode": error_mode,
                "did_analysis": do_analysis,
            },
        )
        time_forecast_file_writing += MPI.Wtime() - _t

    world.Barrier()

    analysis_file_time = 0.0
    if world_rank == 0:
        Lx = icesee_kwargs.get("Lx", 1.0)
        Ly = icesee_kwargs.get("Ly", 1.0)
        nx = icesee_kwargs.get("nx", 1)
        ny = icesee_kwargs.get("ny", 1)
        b_in = icesee_kwargs.get("b_in", 0.0)
        b_out = icesee_kwargs.get("b_out", 0.0)
        _t = MPI.Wtime()
        save_all_data(
            icesee_kwargs,
            data_path=_modelrun_datasets,
            nofilter=True,
            t=icesee_kwargs["t"],
            b_io=np.array([b_in, b_out]),
            Lxy=np.array([Lx, Ly]),
            nxy=np.array([nx, ny]),
            obs_max_time=np.array([icesee_kwargs["obs_max_time"]]),
            obs_index=icesee_kwargs["obs_index"],
            run_mode=np.array([icesee_kwargs["execution_flag"]]),
        )
        analysis_file_time = MPI.Wtime() - _t

    # ─────────────────────────────────────────────────────────────
    #  End Timer and Aggregate Elapsed Time Across Ranks
    # ─────────────────────────────────────────────────────────────
    global_elapsed_time = MPI.Wtime() - global_start_time

    register_run_metadata(
        execution_mode=icesee_kwargs.get("execution_mode"),
        model=icesee_kwargs.get("model_name"),
        forecast_steps=nt,
        analysis_events=analysis_events,
    )
    if callable(getattr(analysis_cycle, "close", None)):
        analysis_cycle.close()
    register_topology_run_metadata(topology, Nens)
    # Analyses are fused into the forecast step, so there is no separate
    # analysis timer: not measured when analyses ran, no events otherwise.
    emit_performance_report(
        world,
        elapsed_s=global_elapsed_time,
        phases={"true_wrong_state": true_wrong_time, "observation_generation": observation_time, "forecast_step": time_forecast_step, "init_file_io": init_file_time, "forecast_file_io": time_forecast_file_writing, "analysis_file_io": analysis_file_time, "analysis_step": None if analysis_events else 0.0},
        counts={"forecast_step": nt, "analysis_step": analysis_events},
        output_dir=_modelrun_datasets,
    )

    return icesee_kwargs
