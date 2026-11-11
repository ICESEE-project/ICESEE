"""Persistent native forecast/LETKF/finalize lifecycle, snapshot small-case path."""
from dataclasses import dataclass, field
import time
import numpy as np
from .letkf_runtime import apply_letkf_local, collective_check, validate_letkf_config, letkf_identity
from .distributed_native_cycle import NativeLocalCycleResult
from .distributed_runtime import LocalMemberEnsemble
from .distributed_checkpoint import save_distributed_checkpoint
from .distributed_native_runtime import apply_native_memberwise_inversion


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

    @property
    def observation_rows(self):
        return self.observation_row_uses


def run_native_letkf_analysis_cycle(pool, adapter, timestep, requests, *, topology,
                                    icesee_kwargs, observation_chunk_size=128,
                                    analysis_row_controls=None, checkpoint_request=None,
                                    apply_inversion=False):
    """All requests read the same immutable forecast; finalize exactly once.

    Requests must have disjoint state rows. Physical variances are aligned with
    canonical observation IDs. Existing checkpoint storage is reused, with filter
    identity recorded; this path retains owned snapshots and is not store-only.
    """
    def validate():
        validate_letkf_config(icesee_kwargs)
        if int(timestep) < 0:
            raise ValueError("timestep must be nonnegative")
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
    forecast = pool.forecast_with_adapter(timestep, adapter, topology=topology, icesee_kwargs=icesee_kwargs)
    phase_times["forecast_bridge_call"] += time.perf_counter() - _start
    output = {m: a.copy() for m,a in forecast.members.items()}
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
                                   controls=analysis_row_controls)
        phase_times["letkf_analysis_compute"] += max(0.0,
            time.perf_counter() - _analysis_start -
            (phase_times["observation_evaluation"] - _previous_observation_time)
        )
        for m in forecast.member_ids:
            output[m][request.target.local_rows] = updated.members[m][request.target.local_rows]
    analysis = LocalMemberEnsemble(forecast.layout, output)
    _start = time.perf_counter()
    pool.restore_and_finalize(analysis, forecast, timestep, adapter,
                              topology=topology, icesee_kwargs=icesee_kwargs)
    phase_times["analysis_finalization"] += time.perf_counter() - _start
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
                            phase_times=phase_times)
