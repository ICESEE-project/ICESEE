"""Adaptive PIG increment controls preserve feasible increments and refuse excess intervention."""
import json
from types import SimpleNamespace as NS

import numpy as np
import pytest

from ICESEE.src.parallelization.distributed_adapter import DistributedBlockStateLayout, DistributedStateBlockLayout
from ICESEE.src.parallelization.distributed_runtime import LocalMemberEnsemble
from ICESEE.applications.icepack_model.examples.idealized_pig._analysis_safeguards import (
    analysis_increment_settings, constrain_analysis_increment,
)


def case():
    layout = DistributedBlockStateLayout((DistributedStateBlockLayout('h', 0, 3, 0, 3),
        DistributedStateBlockLayout('basal_melt_field', 3, 3, 0, 3)), layout_id='icepack-idealized-pig-v1')
    prior = LocalMemberEnsemble(layout, {0: np.array([30., 40., 45., 10., 20., 30.]),
                                          1: np.array([31., 41., 46., 11., 21., 31.])})
    proposal = LocalMemberEnsemble(layout, {0: np.array([-30., 50., 50., 20., 30., 40.]),
                                             1: np.array([20., 51., 51., 21., 31., 41.])})
    opts = dict(execution_mode=3, pig_analysis_state_policy='diagnostic_balance',
                pig_analysis_increment_policy='bounded_adaptive', pig_local_collocation_verified=True, hThresh=30.,
                pig_max_thickness_projection=3., pig_min_analysis_step=.05,
                pig_local_fallback_threshold=.2, pig_local_min_analysis_step=0.,
                pig_max_local_limited_fraction=.5)
    comm = NS(allgather=lambda x: [x])
    topology = NS(world=comm, ensemble_comm=comm, ensemble_slot=0, world_rank=0)
    return prior, proposal, opts, topology


def test_fallback_limits_only_offending_node_with_common_factor(capsys):
    prior, proposal, opts, topology = case()
    result = constrain_analysis_increment(proposal, prior, topology=topology, icesee_kwargs=opts)
    alpha = 3 * (1 - 1e-6) / 60
    for member in prior.member_ids:
        expected = prior.members[member] + np.array([alpha, 1, 1, alpha, 1, 1]) * (
            proposal.members[member] - prior.members[member])
        np.testing.assert_allclose(result.members[member], expected)
        assert result.members[member][:3].min() >= 27.
    np.testing.assert_array_equal(prior.members[0], [30, 40, 45, 10, 20, 30])
    np.testing.assert_array_equal(proposal.members[0], [-30, 50, 50, 20, 30, 40])
    data = json.loads(capsys.readouterr().out.split('analysis_increment_control ', 1)[1])
    assert data['policy'] == 'bounded_adaptive' and data['limited_nodes'] == 1
    assert data['total_nodes'] == 3 and data['local_min_factor'] == pytest.approx(alpha)


def test_adaptive_preserves_uniform_path_if_not_triggered():
    prior, proposal, opts, topology = case()
    opts['pig_local_fallback_threshold'] = .05
    # Use a feasible global factor (0.1), above the trigger.
    proposal.members[0][0] = 0.
    result = constrain_analysis_increment(proposal, prior, topology=topology, icesee_kwargs=opts)
    alpha = 3 * (1 - 1e-6) / 30
    for member in prior.member_ids:
        np.testing.assert_allclose(result.members[member], prior.members[member] + alpha * (proposal.members[member] - prior.members[member]))


def test_fallback_refuses_excess_affected_fraction_and_tiny_local_factor():
    prior, proposal, opts, topology = case()
    with pytest.raises(RuntimeError, match='limited fraction'):
        constrain_analysis_increment(proposal, prior, topology=topology,
            icesee_kwargs=dict(opts, pig_max_local_limited_fraction=.1))
    with pytest.raises(RuntimeError, match='minimum factor'):
        constrain_analysis_increment(proposal, prior, topology=topology,
            icesee_kwargs=dict(opts, pig_local_min_analysis_step=.1))


def test_fallback_rejects_unaligned_state_blocks():
    prior, proposal, opts, topology = case()
    layout = DistributedBlockStateLayout((DistributedStateBlockLayout('h', 0, 3, 0, 3),
        DistributedStateBlockLayout('basal_melt_field', 3, 4, 0, 3)), layout_id='icepack-idealized-pig-v1')
    prior = LocalMemberEnsemble(layout, prior.members)
    proposal = LocalMemberEnsemble(layout, proposal.members)
    with pytest.raises(RuntimeError, match='collocated'):
        constrain_analysis_increment(proposal, prior, topology=topology, icesee_kwargs=opts)


def test_adaptive_requires_explicit_limits():
    _, _, opts, _ = case()
    del opts['pig_max_local_limited_fraction']
    with pytest.raises(ValueError, match='explicit'):
        analysis_increment_settings(opts)


def test_adaptive_refuses_unattested_or_wrong_layout():
    prior, proposal, opts, topology = case()
    with pytest.raises(RuntimeError, match='attestation'):
        constrain_analysis_increment(proposal, prior, topology=topology,
            icesee_kwargs=dict(opts, pig_local_collocation_verified=False))
    layout = DistributedBlockStateLayout(prior.layout.blocks, layout_id='different-model')
    with pytest.raises(RuntimeError, match='attested idealized PIG layout'):
        constrain_analysis_increment(LocalMemberEnsemble(layout, proposal.members),
            LocalMemberEnsemble(layout, prior.members), topology=topology, icesee_kwargs=opts)


def test_adaptive_rejects_nonfinite_interpolated_fields():
    prior, proposal, opts, topology = case()
    prior.members[0][3] = -1e308
    proposal.members[0][3] = 1e308
    with pytest.raises(RuntimeError, match='nonfinite state'):
        constrain_analysis_increment(proposal, prior, topology=topology, icesee_kwargs=opts)
