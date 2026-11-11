import numpy as np
import pytest
from src.tests.test_distributed_native_cycle import _member, _Adapter, _topology
from src.parallelization.distributed_native_runtime import NativeDistributedMemberPool
from src.parallelization.distributed_native_cycle import run_native_global_analysis_cycle, NativeCheckpointRequest, restore_native_pool_from_checkpoint
from src.parallelization.letkf_bindings import nodal_request
from src.utils.filter_policy import validate_filter_selection
from src.EnKF.letkf import analyze, taper_weights


@pytest.mark.parametrize('target_chunk_size', [1, 2])
def test_actual_dispatch_checkpoint_recovery(tmp_path, target_chunk_size):
    topology=_topology(); adapter=_Adapter()
    pool=NativeDistributedMemberPool({m:_member(m) for m in range(3)})
    kwargs=dict(Nens=3,filter_type='LETKF',observation_error_model='diagonal',
                letkf_target_chunk_size=target_chunk_size)
    request=nodal_request(pool.layout,np.arange(5)[:,None],np.array([0,4]),np.array([2.,7.]),np.ones(2),global_nodes=5,owned_node_start=0,radius=6.)
    result=run_native_global_analysis_cycle(pool,adapter,1,[],number_of_batches=0,topology=topology,icesee_kwargs=kwargs,error_mode='unused',letkf_requests=[request],checkpoint_request=NativeCheckpointRequest(tmp_path,'letkf-test'))
    forecast=np.column_stack([result.local_forecast.members[m] for m in range(3)])
    for j in range(5):
        w=taper_weights(np.abs(np.array([0,4])-j),6.)
        expected=analyze(forecast[j:j+1],forecast[[0,4]],[2,7],[1,1],w)[0]
        np.testing.assert_allclose([result.local_analysis.members[m][j] for m in range(3)],expected,atol=1e-12)
    fresh=NativeDistributedMemberPool({m:_member(m) for m in range(3)})
    checkpoint=restore_native_pool_from_checkpoint(fresh,result.checkpoint.path,topology,number_of_members=3,expected_run_id='letkf-test')
    assert checkpoint.metadata['filter_type']=='LETKF'
    for m in range(3): np.testing.assert_array_equal(fresh.snapshot_owned().members[m],result.local_analysis.members[m])


def test_batched_colocated_fields_share_exact_transform():
    from src.parallelization.distributed_adapter import DistributedStateLayout
    from src.parallelization.distributed_runtime import LocalMemberEnsemble
    from src.parallelization.letkf_runtime import apply_letkf_local

    x = np.random.default_rng(93).normal(size=(4, 3))
    forecast = LocalMemberEnsemble(
        DistributedStateLayout(4, 0, 4), {member: x[:, member] for member in range(3)})
    request = nodal_request(
        forecast.layout, np.array([[0.], [1.]]), np.array([0, 1]),
        np.array([0.2, -0.4]), np.array([0.5, 1.2]),
        global_nodes=2, owned_node_start=0, radius=2.)
    result = apply_letkf_local(
        forecast, request.target, request.observations, request.values,
        request.variances, lambda rows: {m: x[rows, m] for m in range(3)},
        radius=2., topology=_topology(),
        icesee_kwargs=dict(Nens=3, observation_error_model='diagonal',
                           letkf_target_chunk_size=2), observation_chunk_size=1)
    for row in range(4):
        weight = taper_weights(np.abs(np.array([0, 1]) - row % 2), 2.)
        expected = analyze(x[row:row + 1], x[:2], [0.2, -0.4],
                           [0.25, 1.44], weight)[0]
        np.testing.assert_allclose([result.members[m][row] for m in range(3)], expected,
                                   atol=1e-12)


def test_no_silent_fallback():
    with pytest.raises(ValueError,match='no EnKF fallback'):
        run_native_global_analysis_cycle(None,None,0,[],number_of_batches=0,topology=None,icesee_kwargs={'filter_type':'LETKF'},error_mode='unused')
    with pytest.raises(ValueError,match='Unknown filter'):
        validate_filter_selection({'filter_type':'LEKTF'})


def test_budget_refused():
    from src.parallelization.letkf_runtime import apply_letkf_local
    pool=NativeDistributedMemberPool({m:_member(m) for m in range(3)}); f=pool.snapshot_owned()
    r=nodal_request(pool.layout,np.arange(5)[:,None],np.array([0]),np.array([2.]),np.ones(1),global_nodes=5,owned_node_start=0,radius=6.)
    with pytest.raises(ValueError,match='workspace reserve'):
        apply_letkf_local(f,r.target,r.observations,r.values,r.variances,lambda rows: {},radius=6,topology=_topology(),icesee_kwargs=dict(Nens=3,observation_error_model='diagonal',analysis_memory_budget_mb=.0001))
