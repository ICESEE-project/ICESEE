"""Rejection diagnostics preserve the analysis and identify ownership."""
import json
from types import SimpleNamespace

import numpy as np
import pytest

from ICESEE.src.parallelization.distributed_adapter import DistributedBlockStateLayout, DistributedStateBlockLayout
from ICESEE.src.parallelization.distributed_runtime import LocalMemberEnsemble
from ICESEE.applications.icepack_model.examples.idealized_pig._analysis_safeguards import constrain_analysis_increment


def test_rejection_reports_minimum_and_limiting_points_without_mutation(capsys):
    layout = DistributedBlockStateLayout((DistributedStateBlockLayout('h',0,2,0,2),))
    prior = LocalMemberEnsemble(layout,{0:np.array([30.,100.]), 1:np.array([31.,31.])})
    proposed = LocalMemberEnsemble(layout,{0:np.array([0.,-100.]),1:np.array([-20.,28.])})
    snapshot = {key:value.copy() for key,value in proposed.members.items()}
    topology = SimpleNamespace(world=SimpleNamespace(allgather=lambda x:[x]),world_rank=0)
    options=dict(execution_mode=3,pig_analysis_state_policy='diagnostic_balance',
        pig_analysis_increment_policy='bounded_uniform',hThresh=30.,pig_max_thickness_projection=3.,
        pig_min_analysis_step=.1,pig_analysis_rejection_diagnostics=True,k=578,
        pig_diagnostic_owned_reference_rows=np.array([1,0]),
        pig_diagnostic_reference_coordinates=np.array([[100.,200.],[300.,400.]]))
    with pytest.raises(RuntimeError,match='no update committed'):
        constrain_analysis_increment(proposed,prior,topology=topology,icesee_kwargs=options)
    line=next(line for line in capsys.readouterr().out.splitlines() if 'analysis_increment_rejection' in line)
    report=json.loads(line.split('analysis_increment_rejection ',1)[1])
    assert report['total_member_nodes']==4 and report['affected_member_nodes']==3
    assert report['affected_fraction']==.75
    assert report['minimum']['member']==0 and report['minimum']['proposed']==-100
    assert report['minimum']['global_row']==1 and report['minimum']['reference_row']==0
    assert report['minimum']['coordinates']==[100.,200.]
    assert report['limiting']['member']==1 and report['limiting']['global_row']==0
    for key,value in snapshot.items():np.testing.assert_array_equal(proposed.members[key],value)


def test_success_and_default_do_not_emit_rejection_details(capsys):
    layout=DistributedBlockStateLayout((DistributedStateBlockLayout('h',0,1,0,1),))
    before=LocalMemberEnsemble(layout,{0:np.array([30.])})
    after=LocalMemberEnsemble(layout,{0:np.array([29.])})
    topology=SimpleNamespace(world=SimpleNamespace(allgather=lambda x:[x]),world_rank=0)
    options=dict(pig_analysis_state_policy='diagnostic_balance',pig_analysis_increment_policy='bounded_uniform',
        hThresh=30.,pig_max_thickness_projection=3.,pig_analysis_rejection_diagnostics=True)
    np.testing.assert_array_equal(constrain_analysis_increment(after,before,topology=topology,icesee_kwargs=options).members[0],[29.])
    assert 'analysis_increment_rejection' not in capsys.readouterr().out


def test_malformed_optional_coordinates_do_not_change_acceptance():
    layout=DistributedBlockStateLayout((DistributedStateBlockLayout('h',0,1,0,1),))
    before=LocalMemberEnsemble(layout,{0:np.array([30.])})
    after=LocalMemberEnsemble(layout,{0:np.array([29.])})
    topology=SimpleNamespace(world=SimpleNamespace(allgather=lambda x:[x]),world_rank=0)
    options=dict(pig_analysis_state_policy='diagnostic_balance',pig_analysis_increment_policy='bounded_uniform',
        hThresh=30.,pig_max_thickness_projection=3.,pig_analysis_rejection_diagnostics=True,
        pig_diagnostic_owned_reference_rows=['not-an-index'])
    result=constrain_analysis_increment(after,before,topology=topology,icesee_kwargs=options)
    np.testing.assert_array_equal(result.members[0],[29.])
