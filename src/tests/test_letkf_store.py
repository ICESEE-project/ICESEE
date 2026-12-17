"""Store-backed LETKF must use the snapshot path's transform without snapshots."""

import numpy as np
import pytest

from ICESEE.src.parallelization.distributed_adapter import DistributedAnalysisTargets
from ICESEE.src.parallelization.distributed_checkpoint import load_distributed_checkpoint
from ICESEE.src.parallelization.distributed_member_store import InstrumentedInactiveMemberStore
from ICESEE.src.parallelization.distributed_member_store_hdf5 import HDF5MemberMajorStore
from ICESEE.src.parallelization.distributed_native_cycle import (
    NativeCheckpointRequest, run_native_global_analysis_cycle,
)
from ICESEE.src.parallelization.distributed_native_runtime import NativeDistributedMemberPool
from ICESEE.src.parallelization.distributed_streaming_runtime import (
    StreamingNativeDistributedMemberPool, extract_rows_from_store,
)
from ICESEE.src.parallelization.letkf_bindings import nodal_request
from ICESEE.src.parallelization.letkf_cycle import LETKFRequest, run_native_letkf_store_cycle
from ICESEE.src.tests.test_distributed_native_cycle import _topology
from ICESEE.src.tests.test_distributed_streaming_runtime import _CycleFakeAdapter


def _requests(request, split):
    if not split:
        return [request]
    result = []
    for part, positions in enumerate((np.array([0, 1]), np.array([2, 3, 4]))):
        target = request.target
        subset = DistributedAnalysisTargets(
            f"nodal-state-{part}", target.local_rows[positions],
            target.global_rows[positions], target.coordinates[positions],
            target.observation_kinds)
        result.append(LETKFRequest(subset, request.observations,
                                   request.values, request.variances, request.radius))
    return result


@pytest.mark.parametrize("split", [False, True])
def test_file_backed_letkf_matches_snapshot_and_commits_without_snapshot(tmp_path, split):
    topology = _topology()
    adapter = _CycleFakeAdapter()
    reference = NativeDistributedMemberPool({
        m: adapter.initialize_native_member(m, topology=topology, icesee_kwargs={})
        for m in range(3)})
    kwargs = dict(Nens=3, filter_type="LETKF", observation_error_model="diagonal",
                  letkf_target_chunk_size=2, observation_row_chunk_size=1,
                  analysis_memory_budget_mb=1)
    physical_coordinates = np.array([4., 1., 3., 0., 2.])[:, None]
    request = nodal_request(
        reference.layout, physical_coordinates, np.array([0, 4]),
        np.array([2., 7.]), np.ones(2), global_nodes=5,
        owned_node_start=0, radius=6.)
    expected = run_native_global_analysis_cycle(
        reference, adapter, 1, [], number_of_batches=0,
        topology=topology, icesee_kwargs=kwargs, error_mode="unused",
        letkf_requests=_requests(request, split))

    backend = HDF5MemberMajorStore(str(tmp_path / "working"), 0, 5)
    store = InstrumentedInactiveMemberStore(backend)
    streaming = StreamingNativeDistributedMemberPool(
        adapter, topology, kwargs, (0, 1, 2), store=store)
    old_path = backend.file_paths()[0]
    streaming.snapshot_owned = lambda **_: (_ for _ in ()).throw(
        AssertionError("LETKF requested a whole-member snapshot"))
    stored_request = nodal_request(
        streaming.layout, physical_coordinates, np.array([0, 4]),
        np.array([2., 7.]), np.ones(2), global_nodes=5,
        owned_node_start=0, radius=6.)
    result = run_native_letkf_store_cycle(
        streaming, adapter, 1, _requests(stored_request, split), topology=topology,
        icesee_kwargs={**kwargs, "use_store_streaming_analysis": True},
        checkpoint_request=NativeCheckpointRequest(tmp_path / "checkpoint", "store-letkf"))
    assert result.local_forecast is None and result.local_analysis is None
    assert result.observation_rows == (4 if split else 2)
    assert not __import__("os").path.exists(old_path)
    assert store.stats["clone_count"] == 1
    assert store.stats["clone_bytes"] > 0
    assert store.stats["whole_get_count"] == 6  # forecast/finalize one member at a time
    assert store.stats["bulk_get_count"] > 0
    assert store.stats["bulk_put_count"] > 0
    restored, _ = load_distributed_checkpoint(
        result.checkpoint.path, streaming.layout, topology, number_of_members=3)
    for member in range(3):
        actual = streaming.checkpoint_row_source().read_rows(member, slice(0, 5))
        np.testing.assert_array_equal(actual, expected.local_analysis.members[member])
        np.testing.assert_array_equal(restored.members[member], actual)
    streaming._store.close()


def test_analysis_clone_preserves_forecast_rows(tmp_path):
    source = HDF5MemberMajorStore(str(tmp_path), 0, 4)
    source.put(0, np.array([1., 2., 3., 4.]))
    analysis = source.clone_for_analysis(7)
    assert __import__("os").path.getsize(analysis.file_paths()[0]) > 0
    analysis.put_rows(0, slice(1, 3), np.array([20., 30.]))
    np.testing.assert_array_equal(source.get_rows(0, slice(0, 4)), [1., 2., 3., 4.])
    np.testing.assert_array_equal(analysis.get_rows(0, slice(0, 4)), [1., 20., 30., 4.])
    analysis.close()
    source.close()


def test_store_observations_refuse_unported_member_operator(tmp_path):
    adapter = _CycleFakeAdapter()
    backend = HDF5MemberMajorStore(str(tmp_path), 0, 5)
    pool = StreamingNativeDistributedMemberPool(
        adapter, _topology(), {}, (0, 1),
        store=InstrumentedInactiveMemberStore(backend))
    adapter.store_identity_observation = False
    with pytest.raises(NotImplementedError, match="bounded observe_stored_member_rows"):
        pool.observe_with_adapter(
            np.array([0]), adapter, topology=_topology(), icesee_kwargs={'filter_type': 'LETKF'})
    adapter.observe_stored_member_rows = lambda member, rows, *, layout, store, **_: (
        extract_rows_from_store(layout, store, member, rows) + 1.0)
    observed = pool.observe_with_adapter(
        np.array([0, 4]), adapter, topology=_topology(), icesee_kwargs={'filter_type': 'LETKF'})
    np.testing.assert_array_equal(observed[0], [1., 5.])
    np.testing.assert_array_equal(observed[1], [11., 15.])
    pool._store.close()
