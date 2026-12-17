"""Resident LETKF preserves the native analysis control and reporting order."""
import numpy as np
import pytest

from src.parallelization.analysis_diagnostics import NativeAnalysisDiagnostics
from src.parallelization.distributed_adapter import DistributedAnalysisTargets
from src.parallelization.distributed_native_cycle import run_native_global_analysis_cycle
from src.parallelization.distributed_native_runtime import NativeDistributedMemberPool
from src.parallelization.distributed_runtime import LocalMemberEnsemble
from src.parallelization.letkf_bindings import nodal_request
from src.parallelization.letkf_cycle import LETKFRequest
from src.tests.test_distributed_native_cycle import _Adapter, _member, _topology


def _request(layout):
    full = nodal_request(layout, np.arange(5)[:, None], np.array([0, 4]),
                         np.array([2., 7.]), np.ones(2), global_nodes=5,
                         owned_node_start=0, radius=6.)
    t = full.target
    rows = np.array([1, 3])
    target = DistributedAnalysisTargets(t.name, t.local_rows[rows], t.global_rows[rows],
                                        t.coordinates[rows], t.observation_kinds)
    return LETKFRequest(target, full.observations, full.values, full.variances, full.radius)


def _run(*, diagnostics=None, ensemble_control=None, row_control=None):
    pool = NativeDistributedMemberPool({m: _member(m) for m in range(3)})
    topology = _topology()
    return run_native_global_analysis_cycle(
        pool, _Adapter(), 1, [], number_of_batches=0, topology=topology,
        icesee_kwargs=dict(Nens=3, filter_type="LETKF", observation_error_model="diagonal",
                           letkf_target_chunk_size=2), error_mode="unused",
        letkf_requests=[_request(pool.layout)], analysis_diagnostics=diagnostics,
        analysis_ensemble_controls=ensemble_control, analysis_row_controls=row_control,
        state_row_chunk_size=1)


class _Recorder:
    def __init__(self):
        self.stages = {}

    def observe_snapshot(self, stage, snapshot, *, row_chunk_size):
        self.stages[stage] = np.column_stack([snapshot.members[m].copy() for m in range(3)])

    def finish(self):
        return {"stages": tuple(self.stages)}


def test_raw_controlled_balanced_stages_match_and_controls_only_touch_targets():
    events = []
    def rows(*, analysis_vec, forecast_vec, global_rows, icesee_kwargs):
        events.append(("row", tuple(global_rows)))
        return analysis_vec + 2

    baseline = _run(row_control=rows)
    recorder = _Recorder()
    events.clear()
    def ensemble(analysis, forecast, *, topology, icesee_kwargs):
        events.append(("ensemble", icesee_kwargs["k"]))
        np.testing.assert_allclose(np.column_stack([analysis.members[m] for m in range(3)]),
                                   recorder.stages["controlled_analysis"])
        return LocalMemberEnsemble(analysis.layout, {m: a + 3 for m, a in analysis.members.items()})
    result = _run(diagnostics=recorder, row_control=rows, ensemble_control=ensemble)
    assert tuple(recorder.stages) == ("forecast", "raw_analysis", "controlled_analysis", "balanced_analysis")
    raw, controlled = recorder.stages["raw_analysis"], recorder.stages["controlled_analysis"]
    np.testing.assert_allclose(controlled[[1, 3]], raw[[1, 3]] + 2)
    np.testing.assert_array_equal(controlled[[0, 2, 4]], raw[[0, 2, 4]])
    np.testing.assert_allclose(controlled, np.column_stack([baseline.local_analysis.members[m] for m in range(3)]))
    np.testing.assert_allclose(recorder.stages["balanced_analysis"], controlled + 3)
    assert events == [("row", (np.int64(1), np.int64(3))), ("ensemble", 1)]
    assert result.diagnostics["stages"] == tuple(recorder.stages)


def test_real_analysis_diagnostics_records_complete_stages():
    layout = NativeDistributedMemberPool({m: _member(m) for m in range(3)}).layout
    diagnostics = NativeAnalysisDiagnostics(layout, 3, _topology())
    result = _run(diagnostics=diagnostics)
    for stage in ("forecast", "raw_analysis", "controlled_analysis", "balanced_analysis"):
        assert result.diagnostics["stages"][stage]["state"]["rows"] == 5
        assert result.diagnostics["stages"][stage]["state"]["nonfinite_rows"] == 0


def test_ensemble_control_failure_stops_before_finalization():
    def refuse(*args, **kwargs):
        raise ValueError("synthetic unsafe analysis")
    with pytest.raises(RuntimeError, match="native analysis increment control failed.*unsafe analysis"):
        _run(ensemble_control=refuse)


def test_no_analysis_keeps_forecast_and_skips_both_controls():
    pool = NativeDistributedMemberPool({m: _member(m) for m in range(3)})
    recorder = _Recorder()
    def unexpected(*args, **kwargs):
        pytest.fail("analysis controls must not run without requests")
    result = run_native_global_analysis_cycle(
        pool, _Adapter(), 1, [], number_of_batches=0, topology=_topology(),
        icesee_kwargs=dict(Nens=3, filter_type="LETKF", observation_error_model="diagonal"),
        error_mode="unused", letkf_requests=[], analysis_diagnostics=recorder,
        analysis_ensemble_controls=unexpected, analysis_row_controls=unexpected,
        state_row_chunk_size=1)
    assert result.observation_rows == 0
    for stage in ("raw_analysis", "controlled_analysis", "balanced_analysis"):
        np.testing.assert_array_equal(recorder.stages[stage], recorder.stages["forecast"])


def test_raw_capture_preserves_colocated_control_batch():
    from src.parallelization.distributed_adapter import DistributedStateLayout
    from src.parallelization.letkf_runtime import apply_letkf_local
    layout = DistributedStateLayout(4, 0, 4)
    forecast = LocalMemberEnsemble(layout, {m: np.array([1., 2., 3., 4.]) + m for m in range(3)})
    request = nodal_request(layout, np.array([[0.], [1.]]), np.array([0, 1]),
                            np.array([0., 1.]), np.ones(2), global_nodes=2,
                            owned_node_start=0, radius=3.)
    raw = {}
    def capture(rows, block):
        raw.update({int(row): block[i].copy() for i, row in enumerate(rows)})
    def require_colocation(*, analysis_vec, forecast_vec, global_rows, icesee_kwargs):
        assert set(global_rows) == {0, 1, 2, 3}
        return analysis_vec + 5
    result = apply_letkf_local(
        forecast, request.target, request.observations, request.values, request.variances,
        lambda rows: {m: a[rows] for m, a in forecast.members.items()},
        radius=3., topology=_topology(), controls=require_colocation,
        raw_analysis_rows=capture,
        icesee_kwargs=dict(Nens=3, observation_error_model="diagonal", letkf_target_chunk_size=2))
    assert set(raw) == {0, 1, 2, 3}
    for row in range(4):
        np.testing.assert_allclose([result.members[m][row] for m in range(3)], raw[row] + 5)


def test_raw_capture_also_precedes_unbatched_controls():
    from src.parallelization.distributed_adapter import DistributedStateLayout
    from src.parallelization.letkf_runtime import apply_letkf_local
    layout = DistributedStateLayout(2, 0, 2)
    forecast = LocalMemberEnsemble(layout, {m: np.array([1., 2.]) + m for m in range(3)})
    request = nodal_request(layout, np.array([[0.], [1.]]), np.array([0]),
                            np.array([0.]), np.ones(1), global_nodes=2,
                            owned_node_start=0, radius=3.)
    raw = {}
    result = apply_letkf_local(
        forecast, request.target, request.observations, request.values, request.variances,
        lambda rows: {m: a[rows] for m, a in forecast.members.items()},
        radius=3., topology=_topology(),
        controls=lambda *, analysis_vec, **_: analysis_vec + 5,
        raw_analysis_rows=lambda rows, block: raw.update({int(rows[0]): block[0].copy()}),
        icesee_kwargs=dict(Nens=3, observation_error_model="diagonal", letkf_target_chunk_size=1))
    for row in range(2):
        np.testing.assert_allclose([result.members[m][row] for m in range(3)], raw[row] + 5)
