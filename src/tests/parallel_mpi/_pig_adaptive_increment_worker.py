"""Four-rank check of collocated adaptive increment across ensemble/spatial ranks."""
import numpy as np
from mpi4py import MPI
from ICESEE.src.parallelization.distributed_topology import create_distributed_topology
from ICESEE.src.parallelization.distributed_adapter import DistributedBlockStateLayout, DistributedStateBlockLayout
from ICESEE.src.parallelization.distributed_runtime import LocalMemberEnsemble, members_for_ensemble_slot
from ICESEE.applications.icepack_model.examples.idealized_pig._analysis_safeguards import constrain_analysis_increment

world = MPI.COMM_WORLD
assert world.size == 4
topology = create_distributed_topology(world, spatial_ranks=2)
a, b = ((0, 2) if topology.spatial_rank == 0 else (2, 3))
layout = DistributedBlockStateLayout((DistributedStateBlockLayout('h', 0, 3, a, b),
                                      DistributedStateBlockLayout('s', 3, 3, a, b)), layout_id='icepack-idealized-pig-v1')
ids = members_for_ensemble_slot(3, topology.ensemble_groups, topology.ensemble_slot)
prior, proposal = {}, {}
for member in ids:
    n = b-a
    prior[member] = np.r_[np.full(n, 30. + member), np.full(n, 10. + member)]
    proposal[member] = prior[member] + 10.
    if member == 1 and a == 0:
        proposal[member][0] = -29.
before, after = LocalMemberEnsemble(layout, prior), LocalMemberEnsemble(layout, proposal)
opts = dict(pig_analysis_state_policy='diagnostic_balance', pig_analysis_increment_policy='bounded_adaptive',
    pig_local_collocation_verified=True, hThresh=30., pig_max_thickness_projection=3., pig_local_fallback_threshold=.2,
    pig_local_min_analysis_step=0., pig_max_local_limited_fraction=.5)
result = constrain_analysis_increment(after, before, topology=topology, icesee_kwargs=opts)
alpha = (31. - (30. - 3*(1-1e-6))) / 60.
for m in ids:
    factors = np.ones(b-a)
    if a == 0: factors[0] = alpha
    np.testing.assert_allclose(result.members[m], prior[m] + np.r_[factors, factors]*(proposal[m]-prior[m]))
world.Barrier()
if world.rank == 0: print('PASS distributed local factors shared across all members and fields', flush=True)
# Verify a spatial owner with no local rows participates in the fallback.
a2, b2 = ((0, 1) if topology.spatial_rank == 0 else (1, 1))
empty_layout = DistributedBlockStateLayout((DistributedStateBlockLayout('h', 0, 1, a2, b2),
                                            DistributedStateBlockLayout('s', 1, 1, a2, b2)), layout_id='icepack-idealized-pig-v1')
prior2, proposal2 = {}, {}
for m in ids:
    prior2[m] = np.array([30., 10.]) if a2 == 0 else np.empty(0)
    proposal2[m] = np.array([-30., 20.]) if a2 == 0 else np.empty(0)
result2 = constrain_analysis_increment(LocalMemberEnsemble(empty_layout, proposal2),
    LocalMemberEnsemble(empty_layout, prior2), topology=topology,
    icesee_kwargs=dict(opts, pig_max_local_limited_fraction=1.))
for m in ids:
    if a2 == 0:
        expected = np.array([30., 10.]) + (3*(1-1e-6)/60)*np.array([-60., 10.])
        np.testing.assert_allclose(result2.members[m], expected)
    else:
        assert result2.members[m].size == 0
world.Barrier()
if world.rank == 0: print('PASS zero-owned node partition', flush=True)
# Every rank must collectively refuse differing settings before diverging.
for bad_options in (
    dict(opts, pig_local_fallback_threshold=(.3 if world.rank == 1 else .2)),
    dict(opts, pig_analysis_increment_policy=('unchanged' if world.rank == 1 else 'bounded_adaptive')),
    dict(opts, pig_analysis_rejection_diagnostics=(world.rank == 1)),
):
    try:
        constrain_analysis_increment(after, before, topology=topology, icesee_kwargs=bad_options)
    except RuntimeError as exc:
        assert 'disagree' in str(exc)
    else:
        raise AssertionError('rank mismatch was accepted')
world.Barrier()
if world.rank == 0: print('PASS divergent options refused on all ranks', flush=True)
from ICESEE.applications.icepack_model.examples.idealized_pig._analysis_safeguards import validate_increment_routing
for differing in (
    dict(opts, pig_analysis_increment_policy=('unchanged' if world.rank == 1 else 'bounded_adaptive')),
    dict(opts, analysis_stage_diagnostics=(world.rank == 1)),
    dict(opts, pig_local_fallback_threshold=(.3 if world.rank == 1 else .2)),
    dict(opts, pig_local_min_analysis_step=(-1 if world.rank == 1 else 0.)),
):
    try:
        validate_increment_routing(world, differing)
    except ValueError as exc:
        assert 'routing' in str(exc)
    else:
        raise AssertionError('divergent routing was accepted')
world.Barrier()
if world.rank == 0: print('PASS early callback-routing validation', flush=True)
