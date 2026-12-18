from types import SimpleNamespace as NS
import numpy as np
import pytest
from ICESEE.src.parallelization.distributed_adapter import DistributedBlockStateLayout, DistributedStateBlockLayout
from ICESEE.src.parallelization.distributed_runtime import LocalMemberEnsemble
from ICESEE.applications.icepack_model.examples.idealized_pig._analysis_safeguards import (
    constrain_analysis_increment, analysis_increment_settings,
)
from ICESEE.applications.icepack_model.examples.idealized_pig._melt_forcing import melt_experiment_identity


def case():
    layout=DistributedBlockStateLayout((DistributedStateBlockLayout('h',0,2,0,2),
        DistributedStateBlockLayout('basal_melt_field',2,2,0,2)))
    prior=LocalMemberEnsemble(layout,{0:np.array([30.,50.,20.,40.]),1:np.array([31.,51.,21.,41.])})
    analysis=LocalMemberEnsemble(layout,{0:np.array([12.,60.,30.,50.]),1:np.array([20.,60.,30.,50.])})
    options=dict(execution_mode=3,pig_analysis_state_policy='diagnostic_balance',
        pig_analysis_increment_policy='bounded_uniform',hThresh=30.,pig_max_thickness_projection=3.)
    topology=NS(world=NS(allgather=lambda x:[x]),world_rank=0)
    return prior,analysis,options,topology


def test_one_uniform_factor_preserves_every_field_increment_and_guard():
    prior,analysis,options,topology=case()
    result=constrain_analysis_increment(analysis,prior,topology=topology,icesee_kwargs=options)
    expected=(3.*(1-1e-6))/18.
    for mid in prior.member_ids:
        np.testing.assert_allclose(result.members[mid],prior.members[mid]+expected*(analysis.members[mid]-prior.members[mid]))
        assert np.min(result.members[mid][:2]) > 27.
    np.testing.assert_array_equal(prior.members[0],[30,50,20,40])


def test_remote_owned_constraint_limits_every_local_member():
    prior,analysis,options,topology=case()
    topology.world.allgather=lambda x:[x,x] if isinstance(x,dict) else [x,(None,.1,0.)]
    result=constrain_analysis_increment(analysis,prior,topology=topology,icesee_kwargs=options)
    np.testing.assert_allclose(result.members[1],prior.members[1]+.1*(analysis.members[1]-prior.members[1]))


def test_fatal_input_and_tiny_analysis_steps_are_not_accepted():
    prior,analysis,options,topology=case()
    with pytest.raises(RuntimeError,match='minimum|below'):
        constrain_analysis_increment(analysis,prior,topology=topology,icesee_kwargs=dict(options,pig_min_analysis_step=.5))
    prior.members[0][0]=25
    with pytest.raises(RuntimeError,match='forecast thickness'):
        constrain_analysis_increment(analysis,prior,topology=topology,icesee_kwargs=options)


def test_disabled_policy_preserves_object_and_identity_changes_when_enabled():
    prior,analysis,options,topology=case()
    assert constrain_analysis_increment(analysis,prior,topology=topology,icesee_kwargs={}) is analysis
    base=dict(options,basal_melt_forecast='estimated_field',vec_inputs=['h','u','v','s','basal_melt_field'],
        basal_melt_bounds=[0,120],basal_melt_prior_scale_bounds=[0,2],pig_analysis_increment_policy='unchanged')
    assert melt_experiment_identity(base)!=melt_experiment_identity(dict(base,pig_analysis_increment_policy='bounded_uniform'))


def test_adaptive_checkpoint_identity_includes_each_fallback_limit():
    _, _, options, _ = case()
    base = dict(options, basal_melt_forecast='estimated_field',
        vec_inputs=['h','u','v','s','basal_melt_field'], basal_melt_bounds=[0,120],
        basal_melt_prior_scale_bounds=[0,2], pig_analysis_increment_policy='bounded_adaptive',
        pig_local_collocation_verified=True,
        pig_local_fallback_threshold=.5, pig_local_min_analysis_step=.01,
        pig_max_local_limited_fraction=.1)
    identity = melt_experiment_identity(base)
    for key, value in [('pig_local_fallback_threshold', .6),
                       ('pig_local_min_analysis_step', .02),
                       ('pig_max_local_limited_fraction', .2)]:
        assert identity != melt_experiment_identity(dict(base, **{key: value}))
    assert identity != melt_experiment_identity(dict(base, pig_analysis_increment_policy='bounded_uniform'))


@pytest.mark.parametrize('changes',[{'pig_min_analysis_step':0},{'pig_max_thickness_projection':float('nan')},
    {'use_store_streaming_analysis':True},{'pig_analysis_increment_policy':'typo'}])
def test_invalid_policy_is_rejected(changes):
    _,_,options,_=case()
    with pytest.raises(ValueError):analysis_increment_settings(dict(options,**changes))
