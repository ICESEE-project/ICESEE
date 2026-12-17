"""Four-rank resident LETKF diagnostic/control equivalence regression.

With the repository importable as ICESEE, run on a four-rank allocation::

    mpiexec -n 4 python src/tests/parallel_mpi/_letkf_callbacks_worker.py

Exercises uneven spatial ownership, an empty target owner and three members
distributed across two ensemble groups. No external model data are needed.
"""
import numpy as np
from mpi4py import MPI
from ICESEE.src.parallelization.distributed_topology import create_distributed_topology
from ICESEE.src.parallelization.distributed_fields import DistributedFieldRegistry
from ICESEE.src.parallelization.distributed_native_runtime import NativeDistributedMember, NativeDistributedMemberPool
from ICESEE.src.parallelization.distributed_adapter import DistributedAnalysisTargets, DistributedObservationCoordinates
from ICESEE.src.parallelization.letkf_cycle import LETKFRequest
from ICESEE.src.parallelization.distributed_native_cycle import run_native_global_analysis_cycle
from ICESEE.src.parallelization.analysis_diagnostics import NativeAnalysisDiagnostics

class Field:
    def __init__(self,start,stop,member):
        self.name='state'; self.global_size=5; self.owned_start=start; self.owned_stop=stop
        self.values=np.arange(start,stop,dtype=float)+member*10
    def read_owned(self): return self.values
    def write_owned(self,values): self.values[:]=values
    def synchronize_ghosts(self): pass
class Adapter:
    def forecast_native_member(self,member,timestep,**kw): member.unpack_owned(member.pack_owned()+1)
    def observe_native_member(self,member,rows,**kw): return member.pack_owned()[rows]
    def finalize_native_analysis(self,member,forecast_owned,timestep,**kw): pass
world=MPI.COMM_WORLD
assert world.size==4
t=create_distributed_topology(world,spatial_ranks=2)
a,b=(0,3) if t.spatial_rank==0 else (3,5)
def make_pool():
    members={}
    for m in range(3):
        if m%t.ensemble_groups==t.ensemble_slot:
            f=Field(a,b,m); members[m]=NativeDistributedMember(m,DistributedFieldRegistry([f],layout_id='mpi'))
    return NativeDistributedMemberPool(members)
rows=np.array([0,2],dtype=int) if t.spatial_rank==0 else np.array([],dtype=int)
global_rows=a+rows
target=DistributedAnalysisTargets('state',rows,global_rows,global_rows[:,None].astype(float),('h',))
ids=np.array([0],dtype=int) if t.spatial_rank==0 else np.array([],dtype=int)
obs=DistributedObservationCoordinates('h',ids,ids[:,None].astype(float))
request=LETKFRequest(target,obs,np.full(len(ids),2.),np.ones(len(ids)),6.)
def row_control(*,analysis_vec,**kwargs): return analysis_vec+2
def ensemble(analysis,forecast,*,topology,icesee_kwargs):
    from ICESEE.src.parallelization.distributed_runtime import LocalMemberEnsemble
    assert icesee_kwargs['k']==1
    return LocalMemberEnsemble(analysis.layout,{m:x+3 for m,x in analysis.members.items()})
def run(diag):
    pool=make_pool()
    return run_native_global_analysis_cycle(pool,Adapter(),1,[],number_of_batches=0,topology=t,
       icesee_kwargs=dict(Nens=3,filter_type='LETKF',observation_error_model='diagonal',letkf_target_chunk_size=2),
       error_mode='unused',letkf_requests=[request],analysis_row_controls=row_control,analysis_diagnostics=diag,
       analysis_ensemble_controls=ensemble,state_row_chunk_size=1)
base=run(None)
pool=make_pool(); diag=NativeAnalysisDiagnostics(pool.layout,3,t)
result=run(diag)
for m in base.local_analysis.members: np.testing.assert_allclose(result.local_analysis.members[m],base.local_analysis.members[m])
for stage in ('forecast','raw_analysis','controlled_analysis','balanced_analysis'):
    assert result.diagnostics['stages'][stage]['state']['rows']==5
if world.rank==0: print('PASS uneven spatial owners, 3 members / 2 groups, target subsets, callbacks and diagnostics')
