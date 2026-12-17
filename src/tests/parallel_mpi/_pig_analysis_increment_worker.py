"""A global limiter factor across ensemble groups, including zero-owned rows."""
import numpy as np
from mpi4py import MPI
from ICESEE.src.parallelization.distributed_topology import create_distributed_topology
from ICESEE.src.parallelization.distributed_adapter import DistributedBlockStateLayout, DistributedStateBlockLayout
from ICESEE.src.parallelization.distributed_runtime import LocalMemberEnsemble, members_for_ensemble_slot
from ICESEE.applications.icepack_model.examples.idealized_pig._analysis_safeguards import constrain_analysis_increment

world=MPI.COMM_WORLD
topology=create_distributed_topology(world,spatial_ranks=2)
rank=topology.spatial_rank
layout=DistributedBlockStateLayout((DistributedStateBlockLayout('h',0,1,min(rank,1),1),
    DistributedStateBlockLayout('basal_melt_field',1,2,rank,rank+1)))
ids=members_for_ensemble_slot(3,topology.ensemble_groups,topology.ensemble_slot)
prior={};proposed={}
for member in ids:
    x=np.array(([30.] if rank==0 else [])+[20.+member])
    y=x+10
    if member==0 and rank==0:y[0]=0
    prior[member]=x;proposed[member]=y
before=LocalMemberEnsemble(layout,prior);after=LocalMemberEnsemble(layout,proposed)
options=dict(execution_mode=3,pig_analysis_state_policy='diagnostic_balance',
    pig_analysis_increment_policy='bounded_uniform',hThresh=30,pig_max_thickness_projection=3)
actual=constrain_analysis_increment(after,before,topology=topology,icesee_kwargs=options)
factor=3*(1-1e-6)/30
for member in ids:
    np.testing.assert_allclose(actual.members[member],prior[member]+factor*(proposed[member]-prior[member]))
world.Barrier()
if world.rank==0:print('PASS: common analysis factor with zero-owned thickness rows and uneven scheduling',flush=True)
