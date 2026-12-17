"""Check bounded rejection diagnostics across ensemble/spatial communicators."""
import json
import sys
import numpy as np
from mpi4py import MPI
from ICESEE.src.parallelization.distributed_topology import create_distributed_topology
from ICESEE.src.parallelization.distributed_adapter import DistributedBlockStateLayout, DistributedStateBlockLayout
from ICESEE.src.parallelization.distributed_runtime import LocalMemberEnsemble, members_for_ensemble_slot
from ICESEE.applications.icepack_model.examples.idealized_pig._analysis_safeguards import constrain_analysis_increment

world=MPI.COMM_WORLD
topology=create_distributed_topology(world,spatial_ranks=2)
rank=topology.spatial_rank
layout=DistributedBlockStateLayout((DistributedStateBlockLayout('h',0,1,min(rank,1),1),))
ids=members_for_ensemble_slot(3,topology.ensemble_groups,topology.ensemble_slot)
prior={member:np.array([30.] if rank==0 else []) for member in ids}
proposed={member:np.array([-100. if member==2 else 29.] if rank==0 else []) for member in ids}
options=dict(pig_analysis_state_policy='diagnostic_balance',pig_analysis_increment_policy='bounded_uniform',
    hThresh=30.,pig_max_thickness_projection=3.,pig_min_analysis_step=.05,
    pig_analysis_rejection_diagnostics=True,pig_diagnostic_owned_reference_rows=np.array([0] if rank==0 else []),
    pig_diagnostic_reference_coordinates=np.array([[10.,20.]]),k=578)
try:
    constrain_analysis_increment(LocalMemberEnsemble(layout,proposed),LocalMemberEnsemble(layout,prior),
                                 topology=topology,icesee_kwargs=options)
except RuntimeError as exc:
    assert 'no update committed' in str(exc)
else:raise AssertionError('rejection was not raised')
assert world.allreduce(1)==4
if world.rank==0:print('PASS: four ranks rejected with consistent diagnostic',flush=True)
