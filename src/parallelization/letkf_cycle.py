"""Persistent native forecast/LETKF/finalize lifecycle, snapshot small-case path."""
from dataclasses import dataclass, field
import os
import time
import numpy as np
from .letkf_runtime import (
    StoreForecastRows, apply_letkf_local, collective_check,
    validate_letkf_config, letkf_identity,
)
from .distributed_native_cycle import NativeLocalCycleResult, _collective_native_call
from .distributed_runtime import LocalMemberEnsemble
from .distributed_checkpoint import save_distributed_checkpoint
from .distributed_native_runtime import apply_native_memberwise_inversion
from .distributed_streaming_runtime import (
    put_selected_ensemble_rows_to_store, selected_ensemble_rows_from_store,
)


@dataclass(frozen=True)
class LETKFRequest:
    target: object
    observations: object
    values: np.ndarray
    variances: np.ndarray
    radius: float


@dataclass(frozen=True)
class LETKFCycleResult(NativeLocalCycleResult):
    phase_times: dict[str, float] = field(default_factory=dict)
    diagnostics: dict | None = None

    @property
    def observation_rows(self):
        return self.observation_row_uses


def run_native_letkf_analysis_cycle(pool, adapter, timestep, requests, *, topology,
                                    icesee_kwargs, observation_chunk_size=128,
                                    analysis_row_controls=None, checkpoint_request=None,
                                    apply_inversion=False, analysis_diagnostics=None,
                                    analysis_ensemble_controls=None,
                                    state_row_chunk_size=4096):
    """All requests read the same immutable forecast; finalize exactly once.

    Requests must have disjoint state rows. Physical variances are aligned with
    canonical observation IDs. Existing checkpoint storage is reused, with filter
    identity recorded; this path retains owned snapshots and is not store-only.
    """
    def validate():
        validate_letkf_config(icesee_kwargs)
        if int(timestep) < 0:
            raise ValueError("timestep must be nonnegative")
        if int(state_row_chunk_size) <= 0:
            raise ValueError("state row chunk size must be positive")
        rows = np.concatenate([r.target.local_rows for r in requests]) if requests else np.empty(0)
        if len(np.unique(rows)) != len(rows):
            raise ValueError("LETKF requests overlap state rows")
    collective_check(topology, validate)
    counts = topology.world.allgather(len(requests))
    if len(set(counts)) != 1:
        raise ValueError("LETKF request counts differ")
    phase_times = {name: 0.0 for name in (
        "forecast_bridge_call", "observation_evaluation", "letkf_analysis_compute",
        "analysis_finalization", "inversion", "post_finalize_snapshot", "checkpoint")}
    _start = time.perf_counter()
    forecast = _collective_native_call(topology, lambda: pool.forecast_with_adapter(
        timestep, adapter, topology=topology, icesee_kwargs=icesee_kwargs), "forecast")
    phase_times["forecast_bridge_call"] += time.perf_counter() - _start
    if analysis_diagnostics is not None:
        analysis_diagnostics.observe_snapshot("forecast", forecast, row_chunk_size=int(state_row_chunk_size))
    output = {m: a.copy() for m,a in forecast.members.items()}
    raw_output = ({m: a.copy() for m, a in forecast.members.items()}
                  if analysis_diagnostics is not None else None)
    def capture_raw(rows, block):
        for member in forecast.member_ids:
            raw_output[member][rows] = block[:, member]
    for request in requests:
        def read(rows):
            _observe_start = time.perf_counter()
            result = pool.observe_with_adapter(request.observations.observation_ids[rows], adapter,
                                               topology=topology, icesee_kwargs=icesee_kwargs)
            phase_times["observation_evaluation"] += time.perf_counter() - _observe_start
            return result
        _analysis_start = time.perf_counter()
        _previous_observation_time = phase_times["observation_evaluation"]
        updated = apply_letkf_local(forecast, request.target, request.observations,
                                   request.values, request.variances, read,
                                   radius=request.radius, topology=topology,
                                   icesee_kwargs=icesee_kwargs,
                                   observation_chunk_size=int(icesee_kwargs.get("observation_row_chunk_size", 0) or observation_chunk_size),
                                   controls=analysis_row_controls,
                                   raw_analysis_rows=(capture_raw if raw_output is not None else None))
        phase_times["letkf_analysis_compute"] += max(0.0,
            time.perf_counter() - _analysis_start -
            (phase_times["observation_evaluation"] - _previous_observation_time)
        )
        for m in forecast.member_ids:
            output[m][request.target.local_rows] = updated.members[m][request.target.local_rows]
    analysis = LocalMemberEnsemble(forecast.layout, output)
    if analysis_diagnostics is not None:
        raw_snapshot = LocalMemberEnsemble(forecast.layout, raw_output)
        analysis_diagnostics.observe_snapshot("raw_analysis", raw_snapshot, row_chunk_size=int(state_row_chunk_size))
        del raw_snapshot, raw_output
        analysis_diagnostics.observe_snapshot("controlled_analysis", analysis, row_chunk_size=int(state_row_chunk_size))
    if requests and analysis_ensemble_controls is not None:
        analysis = _collective_native_call(topology,
            lambda: analysis_ensemble_controls(analysis, forecast, topology=topology,
                icesee_kwargs=dict(icesee_kwargs, k=timestep)), "analysis increment control")
    _start = time.perf_counter()
    _collective_native_call(topology, lambda: pool.restore_and_finalize(
        analysis, forecast, timestep, adapter, topology=topology,
        icesee_kwargs=icesee_kwargs), "analysis finalization")
    phase_times["analysis_finalization"] += time.perf_counter() - _start
    diagnostics = None
    if analysis_diagnostics is not None:
        balanced = pool.snapshot_owned()
        analysis_diagnostics.observe_snapshot("balanced_analysis", balanced, row_chunk_size=int(state_row_chunk_size))
        diagnostics = analysis_diagnostics.finish()
    if apply_inversion:
        _start = time.perf_counter()
        apply_native_memberwise_inversion(pool, adapter, timestep, topology=topology, icesee_kwargs=icesee_kwargs)
        phase_times["inversion"] += time.perf_counter() - _start
    # Finalization may enforce geometry/constraints: checkpoint its actual fields.
    _start = time.perf_counter()
    analysis = pool.snapshot_owned()
    phase_times["post_finalize_snapshot"] += time.perf_counter() - _start
    checkpoint = None
    if checkpoint_request:
        metadata = dict(checkpoint_request.metadata or {})
        metadata.update(filter_type="LETKF", filter_identity=letkf_identity(icesee_kwargs), cycle_timestep=int(timestep))
        _start = time.perf_counter()
        checkpoint = save_distributed_checkpoint(checkpoint_request.root, timestep, analysis, topology,
                                                 run_id=checkpoint_request.run_id, metadata=metadata)
        phase_times["checkpoint"] += time.perf_counter() - _start
    uses = sum(len(r.values) for r in requests)
    if topology.is_ensemble_root:
        uses = sum(topology.spatial_comm.allgather(uses))
    uses = topology.ensemble_comm.bcast(uses if topology.is_ensemble_root else None, root=0)
    return LETKFCycleResult(forecast, analysis, len(requests), uses, checkpoint,
                            phase_times=phase_times, diagnostics=diagnostics)


def run_native_letkf_store_cycle(pool, adapter, timestep, requests, *, topology,
                                 icesee_kwargs, observation_chunk_size=128,
                                 analysis_row_controls=None, checkpoint_request=None):
    """Forecast and analyze from immutable file-backed member rows.

    The same ``apply_letkf_local`` batched transform serves both storage
    policies. A temporary copy receives analyzed rows while the forecast
    store remains unchanged for every request and observation operator.
    """
    def validate():
        validate_letkf_config(icesee_kwargs)
        if int(timestep) < 0:
            raise ValueError("timestep must be nonnegative")
        if int(icesee_kwargs.get("letkf_target_chunk_size", 1)) < 2:
            raise ValueError("store-backed LETKF requires batched target chunks")
        backend = getattr(pool._store, "_inner", pool._store)
        if (not hasattr(pool, "forecast_streaming") or
                not callable(getattr(backend, "clone_for_analysis", None))):
            raise ValueError("store-backed LETKF requires a cloneable streaming member pool")
        if any(icesee_kwargs.get(key) for key in (
            "_inversion_requested", "inversion_enabled", "inversion_flag"
        )):
            raise NotImplementedError("store-backed native inversion is unavailable")
        rows = np.concatenate([r.target.local_rows for r in requests]) if requests else np.empty(0)
        if np.unique(rows).size != rows.size:
            raise ValueError("LETKF requests overlap state rows")
    collective_check(topology, validate)
    if len(set(topology.world.allgather(len(requests)))) != 1:
        raise ValueError("LETKF request counts differ")
    phase_times = {name: 0.0 for name in (
        "forecast_bridge_call", "observation_evaluation", "letkf_analysis_compute",
        "analysis_finalization", "inversion", "post_finalize_snapshot", "checkpoint",
        "forecast_store_clone")}
    start = time.perf_counter()
    pool.forecast_streaming(timestep, adapter, topology=topology, icesee_kwargs=icesee_kwargs)
    phase_times["forecast_bridge_call"] += time.perf_counter() - start
    source = pool._store
    analysis_store = None
    if requests:
        start = time.perf_counter()
        clone_error = None
        try:
            analysis_store = source.clone_for_analysis(int(timestep))
        except Exception as exc:
            clone_error = f"{type(exc).__name__}: {exc}"
        clone_errors = topology.world.allgather(clone_error)
        if any(clone_errors):
            if analysis_store is not None:
                _discard_analysis_store(analysis_store)
            raise ValueError("LETKF forecast clone refused: " +
                             "; ".join(error for error in clone_errors if error))
        phase_times["forecast_store_clone"] += time.perf_counter() - start
    forecast = StoreForecastRows(pool.layout, pool.member_ids)
    try:
        for request in requests:
            def read_state(rows):
                return selected_ensemble_rows_from_store(
                    source, pool.member_ids, rows, pool.layout.owned_size)

            def write_analysis(rows, values):
                put_selected_ensemble_rows_to_store(
                    analysis_store, pool.member_ids, rows, values,
                    pool.layout.owned_size, int(icesee_kwargs["Nens"]))

            def read_observations(rows):
                observe_start = time.perf_counter()
                result = pool.observe_with_adapter(
                    request.observations.observation_ids[rows], adapter,
                    topology=topology, icesee_kwargs=icesee_kwargs)
                phase_times["observation_evaluation"] += time.perf_counter() - observe_start
                return result

            start = time.perf_counter()
            previous_observation_time = phase_times["observation_evaluation"]
            apply_letkf_local(
                forecast, request.target, request.observations,
                request.values, request.variances, read_observations,
                radius=request.radius, topology=topology, icesee_kwargs=icesee_kwargs,
                observation_chunk_size=int(icesee_kwargs.get(
                    "observation_row_chunk_size", 0) or observation_chunk_size),
                controls=analysis_row_controls,
                read_state_rows=read_state, write_analysis_rows=write_analysis,
                state_row_chunk_size=int(icesee_kwargs.get("state_row_chunk_size", 4096)),
            )
            phase_times["letkf_analysis_compute"] += max(
                0.0, time.perf_counter() - start -
                (phase_times["observation_evaluation"] - previous_observation_time))
        if analysis_store is not None:
            pool.replace_store_after_analysis(analysis_store)
            analysis_store = None
    finally:
        if analysis_store is not None:
            _discard_analysis_store(analysis_store)
    start = time.perf_counter()
    pool.finalize_all_from_store(
        adapter, timestep, topology=topology, icesee_kwargs=icesee_kwargs)
    phase_times["analysis_finalization"] += time.perf_counter() - start
    checkpoint = None
    if checkpoint_request:
        metadata = dict(checkpoint_request.metadata or {})
        metadata.update(filter_type="LETKF", filter_identity=letkf_identity(icesee_kwargs),
                        cycle_timestep=int(timestep))
        start = time.perf_counter()
        checkpoint = save_distributed_checkpoint(
            checkpoint_request.root, timestep, pool.checkpoint_row_source(), topology,
            run_id=checkpoint_request.run_id, metadata=metadata)
        phase_times["checkpoint"] += time.perf_counter() - start
    uses = sum(len(request.values) for request in requests)
    if topology.is_ensemble_root:
        uses = sum(topology.spatial_comm.allgather(uses))
    uses = topology.ensemble_comm.bcast(uses if topology.is_ensemble_root else None, root=0)
    return LETKFCycleResult(None, None, len(requests), uses, checkpoint,
                            phase_times=phase_times)


def _discard_analysis_store(store):
    paths = tuple(store.file_paths())
    store.close()
    for path in paths:
        try:
            os.unlink(path)
        except FileNotFoundError:
            pass
