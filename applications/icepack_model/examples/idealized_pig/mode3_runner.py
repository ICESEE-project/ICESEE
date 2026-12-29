# ==============================================================================
# @des: Production execution_mode 3 DA-cycle runner for the idealized_pig
#       Icepack application. Registers itself with
#       ``src/parallelization/distributed_mode3_registry.py`` at import time.
# @date: 2026-08-25
# @author: Brian Kyanjo
# ==============================================================================
"""Native distributed assimilation for Idealized PIG.

World rank zero prepares the reference mesh and optional synthetic inputs. Each model
group initializes persistent Firedrake fields on its spatial communicator;
initial thickness is shared unless a spatial prior is requested. Observation rows are mapped from serial
geometry to distributed ownership before analysis.

The supported observation-error modes are legacy_prior_anomalies and
stochastic_R. Full hu_obs and R arrays are currently loaded on every rank.

Restart state is written as owned-row HDF5 shards under
<data_path>/_mode3_state_history/, with a manifest committed after all shards.
Initial state is in initial_condition/checkpoint_00000000; step k checkpoints
contain state after cycle k (history column k+1). Retention and resume use
Mode3CheckpointManager. Full-history retention can additionally materialize
icesee_ensemble_data.h5 in serial reference numbering after the run. Flowline
diagnostics are separate HDF5 files."""

from __future__ import annotations

from ICESEE.src.utils.timestep_contract import (
    TIME_GRID_CONTRACT, observation_is_due, observation_cycle_steps, completed_observations,
    prepare_timestep_contract, format_analysis_event,
)
import os
import gc

import h5py
import numpy as np
from mpi4py import MPI
from firedrake import COMM_SELF as _REFERENCE_COMM

from ICESEE.applications.icepack_model.examples.idealized_pig._icepack_model import (
    initialize_model,
)
from ICESEE.applications.icepack_model.examples.idealized_pig._icepack_native import (
    IDEALIZED_PIG_NATIVE_ADAPTER,
    node_coordinates,
    owned_node_layout,
    release_model_context,
)
from ICESEE.applications.icepack_model.icepack_utils._reference_numbering import (
    match_owned_nodes_to_reference,
    reference_to_layout_permutation,
    translate_observation_ids,
)
from ICESEE.applications.supported_models import SupportedModels
from ICESEE.src.EnKF._generate_synthetic_observations import (
    generate_synthetic_observations,
)
from ICESEE.src.EnKF._generate_true_wrong_state import generate_true_wrong_state
from ICESEE.src.parallelization._mpi_analysis_functions import apply_analysis_controls_local
from ICESEE.src.parallelization.analysis_diagnostics import (
    prepare_analysis_diagnostics, publish_analysis_diagnostics,
)
from ICESEE.src.parallelization.native_process_noise import (
    NativeProcessNoiseAdapter, canonical_noise_identity,
)
from ICESEE.src.parallelization.mode3_checkpointing import (
    HISTORY_DIRNAME,
    CheckpointPolicy,
    Mode3CheckpointManager,
    fresh_start_plan,
    ResumePlan,
)
from ICESEE.src.parallelization.distributed_history_export import (
    finalize_ensemble_history,
    prepare_reference_layout,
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
    native_layout_fingerprint,
    restore_native_member_pool,
)
from ICESEE.src.parallelization.distributed_streaming_runtime import (
    run_native_store_streaming_analysis_cycle,
)
from ICESEE.src.parallelization.letkf_cycle import run_native_letkf_store_cycle
from ICESEE.src.parallelization.parallel_mpi.model_capabilities import (
    validate_node_local_model_groups,
)
from ICESEE.src.parallelization.distributed_topology import (
    create_distributed_topology,
    register_topology_run_metadata,
)
from ICESEE.src.utils.icesee_context import (
    normalize_execution_mode,
    normalize_icesee_kwargs,
)
from ICESEE.src.utils.init_trace import init_trace_enabled, trace_init, traced_init
from ICESEE.src.utils.localization import active_observation_std
from ICESEE.src.utils.performance import (
    emit_performance_report,
    record_phase,
    register_io_provider,
    register_package_versions,
    register_run_metadata,
)
from ICESEE.src.utils.tools import save_all_data
from ICESEE.src.utils.utils import UtilsFunctions

_SUPPORTED_ERROR_MODES = {"legacy_prior_anomalies", "stochastic_r"}
_DEFAULT_RUN_ID = "icepack-idealized-pig-mode3"


def _release_model_topology(topology):
    """Collectively release owned splits before PyOP2's interpreter teardown.

    PyOP2 attaches an inner communicator to the user spatial communicator.
    Free the owning outer communicator while those attributes and inner
    communicators are still valid; never free COMM_WORLD here.
    """
    release_model_context(topology)
    gc.collect()
    seen = set()
    for name in ("ensemble_comm", "spatial_comm"):
        comm = getattr(topology, name, None)
        if comm is None or comm is getattr(topology, "world", None) or id(comm) in seen:
            continue
        seen.add(id(comm))
        comm.Free()


def _build_reference_setup_context(icesee_kwargs: dict) -> int:
    """Rebuild a correct, single-rank reference context and return ``nd``.

    Only ever called from the real MPI world root (see module docstring).
    Overrides every Firedrake-object kwarg ``generate_true_wrong_state``/
    ``generate_synthetic_observations`` need, using ``comm=MPI.COMM_SELF``
    so the resulting node counts are global regardless of world size.
    """

    ref_kwargs = dict(icesee_kwargs)
    ref_kwargs["comm"] = _REFERENCE_COMM
    (
        h,
        h0,
        s,
        s0,
        u,
        bed,
        zF,
        grounded,
        floating,
        A0,
        beta0,
        smb,
        basal_melt_field,
        Q,
        V,
        forward_solver,
    ) = initialize_model(**ref_kwargs)

    nd = int(h0.dat.data.size * icesee_kwargs["total_state_param_vars"])
    icesee_kwargs.update(
        {
            "h": h,
            "h0": h0,
            "s": s,
            "s0": s0,
            "u": u,
            "bed": bed,
            "zF": zF,
            "grounded": grounded,
            "floating": floating,
            "A0": A0,
            "beta0": beta0,
            "smb": smb,
            "basal_melt_field": basal_melt_field,
            "Q": Q,
            "V": V,
            "solver": forward_solver,
            "nd": nd,
        }
    )
    return nd


def run_icepack_execution_mode_3(**icesee_kwargs):
    """Drive idealized_pig's full mode-3 DA cycle. Registered under ``"icepack"``."""

    icesee_kwargs = normalize_icesee_kwargs(icesee_kwargs)
    world = MPI.COMM_WORLD
    # A rank must not independently omit a collective analysis callback or
    # fail configuration while its peers enter one. Check routing before the
    # model, policy initialization, or any rank-dependent analysis branch.
    from ._analysis_safeguards import validate_increment_routing
    validate_increment_routing(world, icesee_kwargs)
    from ._melt_forcing import (
        configure_melt_experiment, resolve_stop_step, validate_reference_config, diagnostic_fork_info,
        trend_settings, learned_melt_trend, update_melt_history, restore_melt_history,
    )
    icesee_kwargs.pop("_learned_melt_trend", None)
    icesee_kwargs.pop("_analyzed_melt_amplitudes", None)
    configure_melt_experiment(icesee_kwargs)
    from ._thickness_analysis import CollocatedThicknessAnalysis, thickness_analysis_policy
    thickness_policy = thickness_analysis_policy(icesee_kwargs)
    normalize_execution_mode(icesee_kwargs, expected=3)

    world_rank = int(world.Get_rank())
    from ICESEE.src.parallelization.letkf_runtime import collective_check, validate_letkf_config, letkf_identity
    from ICESEE.src.parallelization.letkf_bindings import nodal_request
    from types import SimpleNamespace
    is_letkf = str(icesee_kwargs.get("filter_type", "EnKF")).upper() == "LETKF"
    if is_letkf:
        collective_check(SimpleNamespace(world=world), lambda: validate_letkf_config(icesee_kwargs))
    from ._reference_generation import (validate_reference_only, finish_reference_generation,
        existing_references_match, external_observation_path, validate_external_observation_artifact,
        observation_file_sha256, require_consistent_observation_arrays, validate_external_active_plan,
        observation_perturbation_streams)
    external_observations = collective_check(SimpleNamespace(world=world),
        lambda: external_observation_path(icesee_kwargs))
    save_means = icesee_kwargs.get("pig_save_forecast_means", False)
    source_names = world.allgather((str(external_observations) if external_observations else None, save_means))
    if any(name != source_names[0] for name in source_names):
        raise ValueError('external observation source or forecast means setting differs across ranks')
    if save_means:
        def check_mean_export():
            if (save_means is not True or not external_observations
                    or not icesee_kwargs.get("analysis_stage_diagnostics")
                    or int(icesee_kwargs.get("model_nprocs") or 1) != 1):
                raise ValueError("pig_save_forecast_means requires external observations, "
                                 "analysis_stage_diagnostics and one rank per member")
        collective_check(SimpleNamespace(world=world), check_mean_export)
    reference_only = validate_reference_only(icesee_kwargs, world.Get_size())

    global_start_time = MPI.Wtime()
    time_forecast_step = 0.0
    time_forecast_file_writing = 0.0

    model = icesee_kwargs.get("model_name")
    Nens = int(icesee_kwargs["Nens"])
    nt = int(icesee_kwargs["nt"])
    stop_step = resolve_stop_step(icesee_kwargs)
    export_history = bool(icesee_kwargs.get("mode3_export_ensemble_history", False))
    export_rows = int(icesee_kwargs.get("mode3_export_row_chunk_size", 8192))
    checkpoint_policy = CheckpointPolicy.from_kwargs(icesee_kwargs)
    if export_history and (checkpoint_policy.every != 1 or checkpoint_policy.keep_last != 0):
        raise ValueError("Mode-3 plotting history requires checkpoint_every=1 and checkpoint_keep_last=0")
    if export_history and export_rows < 1:
        raise ValueError("mode3_export_row_chunk_size must be positive")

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

    _modelrun_datasets = icesee_kwargs.get("data_path") or "_modelrun_datasets"
    os.environ["ICESEE_RESULTS_DIR"] = str(_modelrun_datasets)
    prepare_timestep_contract(world, _modelrun_datasets, time_grid=icesee_kwargs.get("t"),
                              process_noise_normalization=icesee_kwargs.get("process_noise_normalization", "legacy_run_length"),
                              scientific_experiment_id=icesee_kwargs.get("scientific_experiment_id"))
    if world_rank == 0 and not os.path.exists(_modelrun_datasets):
        os.makedirs(_modelrun_datasets, exist_ok=True)
    trace_init("mode3 runner entered", Nens=Nens, nt=nt,
               model_nprocs=icesee_kwargs.get("model_nprocs"))
    with traced_init("mode3 barrier (data_path ready)"):
        world.Barrier()

    reference_root = icesee_kwargs.get("reference_data_path") or _modelrun_datasets
    _true_nurged = None if external_observations else f"{reference_root}/true_nurged_states.h5"
    _synthetic_obs = str(external_observations) if external_observations else f"{reference_root}/synthetic_obs.h5"
    icesee_kwargs.update(
        {"true_nurged_file": _true_nurged, "synthetic_obs_file": _synthetic_obs}
    )

    # Preserve model_nprocs across truth and observation setup.
    _model_nprocs_before_true_wrong_state = icesee_kwargs.get("model_nprocs")

    resume = bool(icesee_kwargs.get("resume_from_checkpoint", False))
    true_wrong_time = 0.0
    observation_time = 0.0
    nd = None
    reference_coords = None
    setup_error = None
    observation_source_sha256 = None
    if world_rank == 0:
        try:
            # The single-rank reference model the truth is generated with is set
            # up here; it is reported as its own phase so that True/Wrong State
            # Time covers trajectory generation only, as in modes 0-2.
            _t = MPI.Wtime()
            with traced_init("truth model setup (COMM_SELF reference)"):
                nd = _build_reference_setup_context(icesee_kwargs)
                # Truth and observation rows use this serial numbering.
                reference_coords = node_coordinates(icesee_kwargs["Q"])
                icesee_kwargs["_observation_coordinates"] = reference_coords
            record_phase("truth_model_setup", MPI.Wtime() - _t)

            if external_observations:
                observation_source_sha256 = observation_file_sha256(external_observations)
                print(f"[ICESEE] external observations: {external_observations} sha256={observation_source_sha256}", flush=True)
            elif icesee_kwargs.get("reference_data_path"):
                validate_reference_config(icesee_kwargs)
                if not existing_references_match(icesee_kwargs, nd, require_truth=True):
                    raise FileNotFoundError(f"Missing cached reference files in {reference_root}")
                print(f"[ICESEE] read-only references: {reference_root}", flush=True)
            elif resume and existing_references_match(icesee_kwargs, nd):
                print(
                    "[ICESEE] resume: reusing existing "
                    f"{_true_nurged} and {_synthetic_obs}",
                    flush=True,
                )
                record_phase("truth_generation", 0.0, operations=0)
                record_phase("wrong_reference_generation", 0.0, operations=0)
            else:
                _t = MPI.Wtime()
                with traced_init("truth generation", nd=nd):
                    icesee_kwargs = generate_true_wrong_state(**icesee_kwargs)
                true_wrong_time = MPI.Wtime() - _t

                _t = MPI.Wtime()
                with traced_init("observation generation"):
                    if not reference_only or icesee_kwargs.get('generate_synthetic_obs', False):
                        icesee_kwargs = generate_synthetic_observations(**icesee_kwargs)
                observation_time = MPI.Wtime() - _t

        except Exception as exc:
            import traceback
            setup_error = traceback.format_exc()
    setup_error = world.bcast(setup_error, root=0)
    if setup_error:
        raise RuntimeError(f"reference setup failed: {setup_error}")
    observation_source_sha256 = world.bcast(observation_source_sha256, root=0)

    with traced_init("mode3 barrier (truth/observations ready)"):
        world.Barrier()

    icesee_kwargs["model_nprocs"] = _model_nprocs_before_true_wrong_state

    if reference_only:
        return finish_reference_generation(icesee_kwargs, h5py)

    nd = int(world.bcast(nd, root=0))
    icesee_kwargs["nd"] = nd
    reference_coords = world.bcast(reference_coords, root=0)
    icesee_kwargs["_observation_coordinates"] = reference_coords

    # External input is validated against the configured schedule and shape
    # before reading the potentially large state-by-event arrays.
    if external_observations:
        obs_t, ind_m, m_obs = collective_check(SimpleNamespace(world=world), lambda:
            UtilsFunctions(icesee_kwargs).generate_observation_schedule(**icesee_kwargs))
        icesee_kwargs.update({"obs_t": obs_t, "obs_index": ind_m,
                              "number_obs_instants": m_obs, "m_obs": m_obs})

    def _read_observations():
        with h5py.File(_synthetic_obs, "r") as f:
            if external_observations:
                validate_external_observation_artifact(f, icesee_kwargs, nd, ind_m)
            return f["hu_obs"][:], f["R"][:]
    if external_observations:
        hu_obs, error_R = collective_check(SimpleNamespace(world=world), _read_observations)
        arrays_sha256 = require_consistent_observation_arrays(world, hu_obs, error_R)
        if world_rank == 0:
            print(f"[ICESEE] external observation arrays sha256={arrays_sha256}", flush=True)
    else:
        hu_obs, error_R = _read_observations()
    icesee_kwargs["error_R"] = error_R

    with traced_init("topology communicator creation",
                     model_nprocs=icesee_kwargs["model_nprocs"]):
        topology = create_distributed_topology(
            world, spatial_ranks=int(icesee_kwargs["model_nprocs"])
        )
    # The per-group model setup below opens the initialization checkpoint
    # collectively on topology.spatial_comm; refuse node-spanning groups
    # before reaching it (see model_capabilities.py).
    _spatial_ranks = int(icesee_kwargs["model_nprocs"])
    validate_node_local_model_groups(
        model, world, lambda r: r // _spatial_ranks, _spatial_ranks
    )
    _group = getattr(topology, "ensemble_slot", None)
    if init_trace_enabled():
        trace_init(
            "topology",
            group=_group,
            groups=getattr(topology, "ensemble_groups", None),
            model_rank=getattr(topology, "spatial_rank", None),
            model_comm=getattr(topology, "spatial_comm", None),
            ensemble_comm=getattr(topology, "ensemble_comm", None),
        )
    adapter = IDEALIZED_PIG_NATIVE_ADAPTER

    if not external_observations:
        obs_t, ind_m, m_obs = UtilsFunctions(icesee_kwargs).generate_observation_schedule(
            **icesee_kwargs
        )
        icesee_kwargs.update(
            {"obs_t": obs_t, "obs_index": ind_m, "number_obs_instants": m_obs, "m_obs": m_obs}
        )

    stream_ids, stream_identity = collective_check(
        topology, lambda: observation_perturbation_streams(icesee_kwargs, m_obs))
    if any(peer != stream_identity for peer in world.allgather(stream_identity)):
        raise ValueError("Observation perturbation streams differ across ranks")

    if "observation_times" in icesee_kwargs or "observation_time_windows" in icesee_kwargs:
        observation_max_time = float(obs_t[-1]) if m_obs else 0.0
    else:
        observation_max_time = float(icesee_kwargs["obs_max_time"])

    from ICESEE.src.utils.observation_coverage import active_plan, validate_artifact, configuration_identity
    def _validate_observations():
        with h5py.File(_synthetic_obs, "r") as handle:
            if external_observations:
                validate_external_observation_artifact(handle, icesee_kwargs, nd, ind_m)
            else:
                validate_artifact(handle, icesee_kwargs, ind_m)
    if external_observations:
        collective_check(SimpleNamespace(world=world), _validate_observations)
        # The loaded observations must correspond to the pinned input; reject
        # replacement during setup rather than silently associating another
        # data set with the checkpoint identity.
        recheck_error = None
        if world_rank == 0:
            try:
                if observation_file_sha256(external_observations) != observation_source_sha256:
                    raise ValueError('external observations changed during setup')
            except Exception as exc:
                recheck_error = f'{type(exc).__name__}: {exc}'
        recheck_error = world.bcast(recheck_error, root=0)
        if recheck_error:
            raise ValueError(recheck_error)
    else:
        _validate_observations()
    obs_indices = np.asarray(UtilsFunctions(icesee_kwargs).JObs_indices(nd), dtype=np.int64)
    def _active_observations():
        plan = active_plan(obs_indices, hu_obs, icesee_kwargs, coordinates=reference_coords)
        if external_observations:
            validate_external_active_plan(plan, icesee_kwargs)
        return plan
    observation_plan = (collective_check(SimpleNamespace(world=world), _active_observations)
                        if external_observations else _active_observations())
    if external_observations and world_rank == 0:
        active_events = sum(bool(len(rows)) for rows in observation_plan.columns)
        active_rows = sum(len(rows) for rows in observation_plan.columns)
        print(f"[ICESEE] external observations: active_events={active_events} active_rows_total={active_rows}", flush=True)
    active_indices = np.asarray(ind_m)[observation_plan.active_columns]
    fork = None
    fork_error = None
    if world_rank == 0:
        try:
            fork = diagnostic_fork_info(icesee_kwargs)
        except Exception as exc:
            fork_error = f"{type(exc).__name__}: {exc}"
    fork, fork_error = world.bcast((fork, fork_error), root=0)
    if fork_error:
        raise ValueError(fork_error)
    if fork:
        icesee_kwargs["process_noise_start_step"] = fork["next_step"]
    run_id = str(icesee_kwargs.get("run_id", _DEFAULT_RUN_ID)) + ":time-grid-v2:native-controls-v1:" + canonical_noise_identity(icesee_kwargs)
    run_id += stream_identity
    if save_means:
        run_id += ":forecast-means-v1"
    if observation_source_sha256 is not None:
        run_id += ":external-observations-sha256:" + observation_source_sha256
    if is_letkf:
        run_id += ":LETKF:" + letkf_identity(icesee_kwargs)
    from ICESEE.src.parallelization.forecast_recovery import ForecastRecoveryPolicy
    recovery_policy = ForecastRecoveryPolicy.from_options(icesee_kwargs)
    if recovery_policy is not None:
        import hashlib
        import json
        recovery_digest = hashlib.sha256(json.dumps(recovery_policy.describe(), sort_keys=True).encode()).hexdigest()[:16]
        run_id += ":forecast-recovery:" + recovery_digest
    if fork:
        run_id += ":diagnostic-fork:" + fork["manifest_sha256"]
    if icesee_kwargs.get("scientific_experiment_id"):
        run_id += ":" + icesee_kwargs["scientific_experiment_id"]
    coverage_id = configuration_identity(icesee_kwargs)
    if coverage_id is not None:
        run_id += ":" + coverage_id
    preanalysis = None
    if icesee_kwargs.get("pig_preanalysis_checkpoint"):
        from ._first_survey import preanalysis_parent
        steps = observation_cycle_steps(active_indices, nt).tolist()
        error = None
        if world_rank == 0:
            try:
                preanalysis = preanalysis_parent(icesee_kwargs, run_id, steps)
            except Exception as exc:
                error = f"{type(exc).__name__}: {exc}"
        preanalysis, error = world.bcast((preanalysis, error), root=0)
        if error:
            raise ValueError(error)
        run_id += f":first-survey-v1:{preanalysis['policy']}:{preanalysis['sha']}"
    reforecast = None
    if icesee_kwargs.get("pig_reforecast_checkpoint"):
        from ._reforecast import ReforecastNoise, parent_state, reforecast_plan
        steps = observation_cycle_steps(active_indices, nt).tolist()
        error = None
        if world_rank == 0:
            try:
                reforecast = parent_state(icesee_kwargs, run_id, steps)
            except Exception as exc:
                error = f"{type(exc).__name__}: {exc}"
        reforecast, error = world.bcast((reforecast, error), root=0)
        if error:
            raise ValueError(error)
        run_id += f":reforecast-v1:{reforecast['policy']}:{reforecast['sha']}"
        if world_rank == 0:
            print(f"[ICESEE] reforecast {reforecast}", flush=True)
    checkpoints = Mode3CheckpointManager(
        os.path.join(_modelrun_datasets, HISTORY_DIRNAME),
        run_id=run_id,
        topology=topology,
        number_of_members=Nens,
        nt=nt,
        analysis_steps=(observation_cycle_steps(active_indices, nt).tolist()
                        if icesee_kwargs.get("analysis_enabled", True) else []),
        policy=checkpoint_policy,
        time_grid=icesee_kwargs.get("t"),
        layout_fingerprint=native_layout_fingerprint(adapter, topology, icesee_kwargs),
    )
    if save_means:
        def check_mean_schedule():
            if any(not checkpoints.should_write(step, True) for step in checkpoints.analysis_steps):
                raise ValueError("pig_save_forecast_means requires a checkpoint at every analysis")
        collective_check(topology, check_mean_schedule)
    plan = checkpoints.prepare_resume() if resume else fresh_start_plan()
    if fork and not resume:
        from pathlib import Path
        plan = ResumePlan(True, Path(fork["path"]), fork["completed_step"], fork["next_step"], 0,
                          notes=("diagnostic fork; new scientific policies start from the recorded parent state",))
    restore_id = None if fork and not resume else run_id
    if reforecast:
        if not resume:
            plan = reforecast_plan(reforecast)
            restore_id = reforecast["run_id"]
        elif plan.start_step < reforecast["start"] or plan.analyses_completed != reforecast["events"]:
            raise ValueError("Reforecast restart cannot precede the last analysis")
    if preanalysis:
        if not resume:
            from pathlib import Path
            plan = ResumePlan(True, Path(preanalysis["path"]), preanalysis["start"]-1,
                              preanalysis["start"], 0, notes=("First-survey sensitivity",))
            restore_id = preanalysis["run_id"]
        elif plan.start_step < preanalysis["start"]:
            raise ValueError("First-survey restart precedes its parent")
    checkpoints.report_plan(plan)

    trend = trend_settings(icesee_kwargs)
    melt_history = []
    if trend:
        if plan.checkpoint_path is not None:
            import json
            def read_trend():
                manifest = json.loads((plan.checkpoint_path / "manifest.json").read_text())
                times = [icesee_kwargs["t"][step + 1] for step in checkpoints.analysis_steps
                         if step <= plan.completed_step]
                return restore_melt_history(manifest["metadata"], times, icesee_kwargs)
            melt_history = checkpoints._on_root(read_trend)
        icesee_kwargs["_learned_melt_trend"] = learned_melt_trend(melt_history, trend)

    if reforecast and reforecast["policy"] in ("fitted", "trend"):
        from ._reforecast import estimate_residual, member_trends
        fitted = estimate_residual(melt_history, icesee_kwargs["_learned_melt_trend"],
                                   float(icesee_kwargs["process_noise_correlation_time"]))
        icesee_kwargs["_fitted_melt_residual"] = fitted
        if reforecast["policy"] == "trend":
            slopes = member_trends(melt_history, icesee_kwargs["_learned_melt_trend"], fitted[2], icesee_kwargs)
            icesee_kwargs["_member_melt_trends"] = slopes
            if world_rank == 0:
                print(f"[ICESEE] melt trend mean={slopes.mean()} sd={slopes.std(ddof=1)}", flush=True)
        if world_rank == 0:
            print(f"[ICESEE] fitted residual time={fitted[0]} mean={fitted[1]} sd={fitted[2]}", flush=True)

    ensemble_init_time = 0.0
    restart_restore_time = 0.0
    _t = MPI.Wtime()

    if plan.checkpoint_path is not None:
        # Resume from the last valid committed checkpoint.
        # Do not regenerate the initial ensemble.
        with traced_init("ensemble restoration (native member pool)", group=_group):
            pool, _ = restore_native_member_pool(
                adapter,
                topology,
                icesee_kwargs,
                plan.checkpoint_path,
                expected_run_id=restore_id,
            )

        restart_restore_time = MPI.Wtime() - _t

    else:
        with traced_init("ensemble initialization (native member pool)", group=_group):
            pool = initialize_native_member_pool(
                adapter, topology, icesee_kwargs
            )

        if init_trace_enabled():
            trace_init(
                "members assigned",
                group=_group,
                members=list(getattr(pool, "member_ids", [])),
            )

        ensemble_init_time = MPI.Wtime() - _t

    # Route a fixed canonical superset once; each event selects its available rows.
    owned_start, global_nodes, owned_coords = owned_node_layout(
        topology=topology, icesee_kwargs=icesee_kwargs
    )
    if global_nodes * int(icesee_kwargs["total_state_param_vars"]) != nd:
        raise RuntimeError(
            f"distributed layout has {global_nodes} nodes per variable but the "
            f"reference state has nd={nd}"
        )
    owned_reference_nodes = match_owned_nodes_to_reference(reference_coords, owned_coords)
    reference_to_layout = reference_to_layout_permutation(
        owned_start,
        owned_reference_nodes,
        topology.spatial_comm,
        global_nodes,
    )
    if reforecast and reforecast["policy"] == "bounded_surface" and not resume:
        from ._surface_band import apply_band
        apply_band(pool, adapter, topology, icesee_kwargs, plan.completed_step,
                   observation_plan, hu_obs, reference_to_layout)
    if export_history:
        prepare_reference_layout(
            world, checkpoints.history_root, run_id=run_id,
            layout_id=pool.layout.layout_id,
            row_maps={block.name: reference_to_layout for block in pool.layout.blocks},
        )
    # Apply the same configured forecast noise as modes 1/2, at the native
    # model boundary. Forecast noise is keyed
    # in serial reference numbering, then scattered to physical owned rows.
    canonical_rows = np.concatenate([
        block.global_offset + owned_reference_nodes for block in pool.layout.blocks
    ])
    noise_class = ReforecastNoise if reforecast else NativeProcessNoiseAdapter
    adapter = noise_class(
        adapter, topology=topology, canonical_rows=canonical_rows,
        reference_coords=reference_coords, icesee_kwargs=icesee_kwargs,
        workspace_budget_mb=icesee_kwargs.get("native_noise_workspace_mb", 256),
        **({"start": reforecast["start"]} if reforecast else {}),
    )
    if world_rank == 0:
        print("[ICESEE] Native forecast noise: canonical configured schedule; "
              "bounded leader compatibility workspace",flush=True)
    del reference_coords
    obs_positions, obs_local_indices = pool.route_observation_ids(
        translate_observation_ids(obs_indices, reference_to_layout),
        adapter,
        topology=topology,
        icesee_kwargs=icesee_kwargs,
    )
    error_mode = str(
        icesee_kwargs.get("enkf_observation_error_mode", "legacy_prior_anomalies")
    ).lower()
    if error_mode not in _SUPPORTED_ERROR_MODES:
        raise NotImplementedError(
            "execution_mode 3's idealized_pig runner supports "
            "'legacy_prior_anomalies' and 'stochastic_R' observation-error "
            f"modes; got {error_mode!r}. See the module docstring for why "
            "'generated_R' is not (yet) supported here."
        )
    base_seed = int(icesee_kwargs.get("base_seed", 42))
    # Analyses already applied before the restored checkpoint (0 when
    # starting fresh); the loop continues the same schedule from there.
    from ICESEE.src.utils.timestep_contract import completed_observations
    km = int(completed_observations(ind_m, plan.start_step))
    analyses_completed = plan.analyses_completed

    # --- initial (pre-forecast) native ensemble, written once before the
    # timestep loop -- the mode-3 equivalent of modes 0-2's ensemble column
    # 0 (see module docstring for the checkpoint directory layout). A
    # resumed run keeps the one its original run wrote. ---
    # Checkpoint write counters for the performance summary; bytes are the
    # owned state rows handed to the checkpoint writer.
    checkpoint_io = {"bytes_written": 0.0, "write_time_s": 0.0, "writes": 0}
    register_io_provider("checkpoint", lambda: checkpoint_io)

    def _record_checkpoint(snapshot, seconds):
        members = getattr(snapshot, "members", None)
        if isinstance(members, dict):
            checkpoint_io["bytes_written"] += sum(
                getattr(array, "nbytes", 0) for array in members.values()
            )
        elif hasattr(snapshot, "read_rows"):
            checkpoint_io["bytes_written"] += (
                snapshot.layout.owned_size * len(snapshot.member_ids)
                * np.dtype(snapshot.dtype).itemsize
            )
        checkpoint_io["write_time_s"] += seconds
        checkpoint_io["writes"] += 1

    checkpoints.storage_preflight(
        start_step=plan.start_step,
        end_step=stop_step,
        bytes_per_checkpoint=int(pool.layout.global_size) * Nens * np.dtype(np.float64).itemsize,
        files_per_checkpoint=int(world.Get_size()) + 1,
        include_initial=True,
    )

    init_file_time = 0.0
    store_only = bool(icesee_kwargs.get("use_store_streaming_analysis"))
    if store_only and not hasattr(pool, "checkpoint_row_source"):
        raise ValueError(
            "store-streaming analysis requires a streaming native member pool"
        )
    if fork and not resume:
        checkpoints.commit_step(plan.completed_step,
                                pool.checkpoint_row_source() if store_only else pool.snapshot_owned(),
                                did_analysis=False,
                                analyses_completed=0, extra={"diagnostic_parent": fork})
    if not plan.resumed:
        _initial_snapshot = (
            pool.checkpoint_row_source() if store_only else pool.snapshot_owned()
        )
        _t = MPI.Wtime()
        checkpoints.write_initial(
            _initial_snapshot, extra={
                "description": "initial (pre-forecast) ensemble",
                "observation_columns": np.asarray(ind_m, dtype=int).tolist(),
                "observation_max_time": observation_max_time,
                "execution_flag": int(icesee_kwargs["execution_flag"]),
            }
        )
        init_file_time = MPI.Wtime() - _t
        _record_checkpoint(_initial_snapshot, init_file_time)
        del _initial_snapshot
    time_analysis_cycle_steps = 0.0
    analyses_this_run = 0

    if stop_step < plan.start_step:
        raise ValueError("run_stop_time precedes the restored state")
    from ICESEE.src.parallelization.run_control import CycleStopController, atomic_json
    with CycleStopController(icesee_kwargs, world, elapsed=MPI.Wtime() - global_start_time) as segment:
        for k in range(plan.start_step, stop_step):
            event_due = observation_is_due(k, km, ind_m[:m_obs])
            do_analysis = (bool(icesee_kwargs.get("analysis_enabled", True)) and event_due
                           and observation_plan.columns[km].size > 0)
            icesee_kwargs["_analysis_event_active"] = bool(do_analysis)
            icesee_kwargs["_defer_melt"] = bool(preanalysis and preanalysis["policy"] == "defer"
                                                and do_analysis and analyses_completed == 0)
            if trend and do_analysis:
                icesee_kwargs["_analyzed_melt_amplitudes"] = {}
            batches = []
            if do_analysis:
                _, local_keep, active_positions = observation_plan.local_selection(km, obs_positions)
                active_rows = observation_plan.columns[km]
                d = np.asarray(hu_obs[active_rows, km], dtype=np.float64)[active_positions]
                member_errors = None
                sigma = None
                if is_letkf or error_mode == "stochastic_r":
                    sigma = active_observation_std(icesee_kwargs, km, active_rows)
                if error_mode == "stochastic_r" and not is_letkf:
                    obs_seed = base_seed + 1000003 * stream_ids[km]
                    rng = np.random.default_rng(obs_seed)
                    eta = rng.standard_normal((active_rows.size, Nens)) * sigma[:, None]
                    eta -= np.mean(eta, axis=1, keepdims=True)
                    member_errors = {
                        member_id: eta[active_positions, member_id]
                        for member_id in pool.member_ids
                    }
                batches.append(
                    NativeObservationBatch(
                        observation_ids=obs_local_indices[local_keep],
                        values=d,
                        member_errors=member_errors,
                        observation_variances=(sigma[active_positions] ** 2
                                               if error_mode == "stochastic_r" and not is_letkf else None),
                    )
                )

            diagnostic = None
            if do_analysis and icesee_kwargs.get("analysis_stage_diagnostics", False):
                diagnostic = prepare_analysis_diagnostics(
                    pool.layout, Nens, topology, truth_file=_true_nurged,
                    reference_rows=canonical_rows, column=k+1,
                    forecast_mean_fields=("h", "s", "basal_melt_field") if save_means else (),
                    identity_observations=((obs_local_indices[local_keep], d, sigma[active_positions])
                                           if sigma is not None else None),
                    field_lower_bounds={'h':float(icesee_kwargs['hThresh'])})

            # Report individual step wall times when verbose output is enabled.
            _t = MPI.Wtime()
            cycle_fn = (
                run_native_store_streaming_analysis_cycle
                if icesee_kwargs.get("use_store_streaming_analysis")
                else run_native_global_analysis_cycle
            )
            diagnostic_options = {"analysis_diagnostics": diagnostic} if diagnostic is not None else {}
            row_controls = apply_analysis_controls_local
            if do_analysis and thickness_policy == "collocated_surface":
                thickness_analysis = CollocatedThicknessAnalysis(pool.layout)
                diagnostic_options["observation_row_analysis"] = thickness_analysis
                row_controls = thickness_analysis.apply_controls
            if icesee_kwargs.get("pig_analysis_increment_policy", "unchanged") != "unchanged":
                from ._analysis_safeguards import constrain_analysis_increment
                control = constrain_analysis_increment
                if do_analysis and icesee_kwargs.get("pig_flotation_contraction"):
                    from functools import partial
                    control = partial(control, surface_rows=obs_local_indices[local_keep])
                diagnostic_options["analysis_ensemble_controls"] = control
            requests = []
            if is_letkf and do_analysis:
                requests = [nodal_request(
                    pool.layout, owned_coords, obs_local_indices[local_keep], d, sigma[active_positions],
                    global_nodes=global_nodes, owned_node_start=owned_start,
                    radius=icesee_kwargs["localization_radius"])]
            if is_letkf:
                if store_only and diagnostic_options:
                    raise NotImplementedError(
                        "store-backed LETKF does not support the requested PIG analysis diagnostics or ensemble controls")
                if not store_only:
                    diagnostic_options["letkf_requests"] = requests
            elif store_only:
                diagnostic_options["return_snapshot"] = False
            try:
                if store_only and is_letkf:
                    result = run_native_letkf_store_cycle(
                        pool, adapter, k, requests, topology=topology,
                        icesee_kwargs=icesee_kwargs, analysis_row_controls=row_controls)
                else:
                    result = cycle_fn(
                        pool, adapter, k, batches,
                        number_of_batches=(1 if do_analysis else 0),
                        topology=topology, icesee_kwargs=icesee_kwargs,
                        error_mode=error_mode, analysis_row_controls=row_controls,
                        **diagnostic_options,
                    )
            except RuntimeError as exc:
                if diagnostic is not None and str(exc).startswith(('native analysis finalization failed:', 'native analysis increment control failed:')):
                    rejected = diagnostic.finish()
                    rejected.update(status='rejected_uncommitted', failure=str(exc))
                    publish_analysis_diagnostics(
                        os.path.join(_modelrun_datasets, '_analysis_rejections'), rejected,
                        topology=topology, run_id=run_id, timestep=k,
                        model_time=float(icesee_kwargs['t'][k+1]))
                raise
            _step_wall = MPI.Wtime() - _t
            if trend and do_analysis:
                melt_history = update_melt_history(
                    world, icesee_kwargs.pop("_analyzed_melt_amplitudes"),
                    icesee_kwargs["t"][k+1], melt_history, icesee_kwargs)
                slope = learned_melt_trend(melt_history, trend)
                icesee_kwargs["_learned_melt_trend"] = slope
                if world_rank == 0:
                    print(f"[ICESEE] analyzed melt time={melt_history[-1][0]:g} "
                          f"amplitude={melt_history[-1][1]:.6g} next_drift={slope:.6g}", flush=True)
                if diagnostic is not None:
                    result.diagnostics["melt_amplitude"] = melt_history[-1][1]
                    result.diagnostics["next_melt_trend"] = slope
            mean_metadata = {}
            if diagnostic is not None:
                if save_means:
                    mean_metadata["forecast_means_sha256"] = checkpoints._on_root(
                        lambda: diagnostic.write_forecast_means(
                            os.path.join(_modelrun_datasets, "_forecast_means"),
                            run_id=run_id, timestep=k, model_time=float(icesee_kwargs["t"][k+1])))
                    result.diagnostics.update(mean_metadata)
                publish_analysis_diagnostics(
                    os.path.join(_modelrun_datasets, "_analysis_diagnostics"), result.diagnostics,
                    topology=topology, run_id=run_id, timestep=k,
                    model_time=float(icesee_kwargs["t"][k+1]))
            time_forecast_step += _step_wall
            if do_analysis:
                time_analysis_cycle_steps += _step_wall
            # Report individual step wall times when verbose output is enabled.
            if icesee_kwargs.get("verbose") and world_rank == 0:
                print(f"[ICESEE] mode3 forecast step {k}: wall={_step_wall:.4f}s did_analysis={do_analysis}", flush=True)
            if do_analysis:
                if world_rank == 0:
                    print(format_analysis_event(k, km, icesee_kwargs), flush=True)
                analyses_completed += 1
                analyses_this_run += 1
            if event_due:
                if not do_analysis and world_rank == 0:
                    print(f"[ICESEE] observation column {km} skipped: no active analysis", flush=True)
                km += 1

            # Restart checkpoint of the finalized physical state after cycle k.
            # The native cycle refreshes result.local_analysis after finalization; it is
            # exactly the pool's live state. Retention prunes older rolling
            # checkpoints only after this one has committed.
            checkpoint_state = pool.checkpoint_row_source() if store_only else result.local_analysis
            _t = MPI.Wtime()
            _written = checkpoints.commit_step(
                k,
                checkpoint_state,
                did_analysis=do_analysis,
                analyses_completed=analyses_completed,
                extra={"observation_rows": result.observation_rows, "error_mode": error_mode,
                       "gain_formulation": icesee_kwargs.get("enkf_gain_formulation", "sampled_factor"),
                       "pig_thickness_analysis": thickness_policy,
                       "diagnostic_parent": fork,
                       **({"reforecast_parent_sha256": reforecast["sha"]} if reforecast else {}),
                       **({"preanalysis_parent_sha256": preanalysis["sha"],
                           "melt_update_deferred": icesee_kwargs["_defer_melt"]} if preanalysis else {}),
                       **mean_metadata,
                       **({"melt_amplitude_history": melt_history} if trend else {})},
            )
            if _written is not None:
                _checkpoint_s = MPI.Wtime() - _t
                time_forecast_file_writing += _checkpoint_s
                _record_checkpoint(checkpoint_state, _checkpoint_s)

            if segment.enabled and segment.after_commit(k + 1 - plan.start_step):
                stop_step = k + 1
                break
    world.Barrier()

    history_export_time = 0.0
    if segment.enabled:
        report_error = None
        if world_rank == 0:
            try:
                atomic_json(os.path.join(_modelrun_datasets, "_continuation", "segment.json"),
                    dict(run_id=run_id, next_step=stop_step, nt=nt, model_time=float(icesee_kwargs["t"][stop_step]),
                         complete=stop_step == nt, reason=segment.reason or "requested_stop",
                         analyses_completed=analyses_completed))
            except Exception as exc:
                report_error = f"{type(exc).__name__}: {exc}"
        report_error = world.bcast(report_error, root=0)
        if report_error:
            raise RuntimeError("continuation report failed: " + report_error)

    # Intermediate segments retain committed shards; aggregate only on completion.
    if export_history and (not segment.enabled or stop_step == nt):
        _t = MPI.Wtime()
        with traced_init("native ensemble history finalization"):
            finalize_ensemble_history(world, _modelrun_datasets, row_chunk_size=export_rows,
                                      allow_partial=stop_step < nt)
        if world_rank == 0:
            history_export_time = MPI.Wtime() - _t

    # Inactive-member store I/O stats (Gate 11) and cleanup (Gate 3):
    # every rank owns and cleans up only its OWN store file -- no
    # additional cross-rank coordination needed beyond the barrier above,
    # since ownership never changes and no rank ever opens another rank's
    # file. Durable checkpoints (the checkpoint manager's roots) are a
    # completely separate, untouched mechanism -- this only ever removes
    # the TEMPORARY working store, never a checkpoint.
    _store = getattr(pool, "_store", None)
    if _store is not None and hasattr(_store, "stats"):
        if icesee_kwargs.get("member_store_backend", "memory") != "memory":
            print(
                f"[ICESEE] mode3 member-store stats (world_rank={world_rank}): "
                f"{_store.stats}",
                flush=True,
            )
        if hasattr(_store, "close"):
            _store.close()
        if hasattr(_store, "file_paths"):
            for _fp in _store.file_paths():
                try:
                    os.remove(_fp)
                except OSError:
                    pass
                # Cosmetic only (Phase 25): try to remove the now-possibly-
                # empty run/parent directories. No new synchronization --
                # whichever rank happens to remove the last file in a
                # shared directory succeeds; every other rank's rmdir on
                # a still-non-empty directory just raises OSError, caught
                # and ignored. Never removes data_path itself.
                _parent = os.path.dirname(_fp)
                for _ in range(2):
                    try:
                        os.rmdir(_parent)
                    except OSError:
                        break
                    _parent = os.path.dirname(_parent)

    analysis_file_time = history_export_time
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
            obs_max_time=np.array([observation_max_time]),
            obs_index=icesee_kwargs["obs_index"],
            run_mode=np.array([icesee_kwargs["execution_flag"]]),
        )
        analysis_file_time += MPI.Wtime() - _t

    # ─────────────────────────────────────────────────────────────
    #  End Timer and Aggregate Elapsed Time Across Ranks
    # ─────────────────────────────────────────────────────────────
    global_elapsed_time = MPI.Wtime() - global_start_time

    steps_run = stop_step - plan.start_step
    register_run_metadata(
        execution_mode=icesee_kwargs.get("execution_mode"),
        model=icesee_kwargs.get("model_name"),
        forecast_steps=steps_run,
        analysis_events=analyses_this_run,
        checkpoints=checkpoint_io["writes"],
        checkpoint_policy=checkpoints.policy.describe(),
        checkpoints_pruned=len(checkpoints.pruned),
        ensemble_history_export=export_history,
        resumed_from_step=plan.completed_step if plan.resumed else None,
        member_store_backend=icesee_kwargs.get("member_store_backend", "memory"),
        store_streaming_analysis=bool(icesee_kwargs.get("use_store_streaming_analysis", False)),
    )
    adapter.close()
    register_topology_run_metadata(topology, Nens)
    register_package_versions("petsc4py", "firedrake", "icepack")
    # The native cycle fuses each analysis into its forecast step, so there
    # is no separate analysis timer: "analysis_step" is not measured when
    # analyses ran (and has no events when none did), and the steps that
    # carried an analysis are timed as "forecast_step/with_analysis", a
    # subset of "forecast_step". There
    # is no separate ensemble-mean phase. Forecast timing includes process
    # noise and deterministic AR replay when restoring a checkpoint.
    emit_performance_report(
        world,
        elapsed_s=global_elapsed_time,
        phases={
            "true_wrong_state": true_wrong_time,
            "observation_generation": observation_time,
            "ensemble_init": ensemble_init_time,
            "restart_restore": restart_restore_time,
            "forecast_step": time_forecast_step,
            "analysis_step": None if analyses_this_run else 0.0,
            "forecast_step/with_analysis": time_analysis_cycle_steps,
            "init_file_io": init_file_time,
            "forecast_file_io": time_forecast_file_writing,
            "analysis_file_io": analysis_file_time,
            "analysis_file_io/ensemble_history_export": history_export_time,
        },
        counts={
            "forecast_step": steps_run,
            "analysis_step": analyses_this_run,
            "forecast_step/with_analysis": analyses_this_run,
            # A resumed run restores the ensemble instead of initializing it.
            "ensemble_init": 0 if plan.resumed else 1,
            "restart_restore": 1 if plan.resumed else 0,
            "analysis_file_io/ensemble_history_export": int(export_history and world_rank == 0),
        },
        output_dir=_modelrun_datasets,
    )

    pool = None
    _release_model_topology(topology)
    return icesee_kwargs


register_execution_mode_3(
    "icepack",
    run_icepack_execution_mode_3,
    notes=(
        "Production mode-3 DA-cycle runner for idealized_pig using "
        "IDEALIZED_PIG_NATIVE_ADAPTER (_icepack_native.py) and "
        "src/parallelization/distributed_native_cycle.py. Per-timestep "
        "output uses rank-sharded distributed checkpoints. With full retention, "
        "bounded finalization publishes icesee_ensemble_data.h5 in serial "
        "reference row order for plotting."
    ),
)
