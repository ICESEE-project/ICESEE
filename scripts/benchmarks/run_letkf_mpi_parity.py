"""Actual MPI LETKF dispatch, uneven/empty spatial owners, stable member IDs."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import numpy as np
from mpi4py import MPI
from src.parallelization.distributed_topology import create_distributed_topology
from src.parallelization.distributed_adapter import DistributedStateLayout, DistributedAnalysisTargets, DistributedObservationCoordinates
from src.parallelization.distributed_runtime import LocalMemberEnsemble
from src.parallelization.letkf_runtime import apply_letkf_local
from src.EnKF.letkf import analyze, taper_weights

t = create_distributed_topology(MPI.COMM_WORLD, spatial_ranks=2)
n = int(sys.argv[1]) if len(sys.argv)>1 else 5
target_chunk_size = int(sys.argv[2]) if len(sys.argv)>2 else 1
split_observations = bool(int(sys.argv[3])) if len(sys.argv)>3 else False
rng = np.random.default_rng(79)
x=rng.normal(size=(5,n)); y=rng.normal(size=(3,n)); d=rng.normal(size=3); v=np.array([.2,1,3])
# Rank 1 owns no observations and no target rows, but owns two state rows.
a,b=(0,3) if t.spatial_rank==0 else (3,5)
members={m:x[a:b,m] for m in range(n) if m%t.ensemble_groups==t.ensemble_slot}
local=LocalMemberEnsemble(DistributedStateLayout(5,a,b),members)
rows=np.arange(3) if t.spatial_rank==0 else np.empty(0,dtype=int)
obsrows=(np.array([0,2]) if t.spatial_rank==0 else np.array([1])) if split_observations else (
    np.arange(3) if t.spatial_rank==0 else np.empty(0,dtype=int))
target=DistributedAnalysisTargets('state',rows,rows,rows[:,None].astype(float),('h',))
obs=DistributedObservationCoordinates('h',obsrows,obsrows[:,None].astype(float))
params=dict(Nens=n,observation_error_model='diagonal',letkf_taper='gaspari_cohn',
            letkf_target_chunk_size=target_chunk_size)
def read(r): return {m:y[obsrows[r],m] for m in members}
updated=apply_letkf_local(local,target,obs,d[obsrows],v[obsrows],read,radius=3.,topology=t,icesee_kwargs=params,observation_chunk_size=2)
expected=x[a:b].copy()
for j in rows:
    expected[j]=analyze(x[j:j+1],y,d,v,taper_weights(np.abs(np.arange(3)-j),3))[0]
err=max([np.max(np.abs(updated.members[m]-expected[:,m])) for m in members] or [0])
err=MPI.COMM_WORLD.allreduce(err,op=MPI.MAX)
assert err<1e-11,err
# Reuse real sharded checkpoint infrastructure and restore after discarding data.
import tempfile, shutil
from src.parallelization.distributed_checkpoint import save_distributed_checkpoint, load_distributed_checkpoint
root=t.world.bcast(tempfile.mkdtemp(prefix='letkf-mpi-') if t.world_rank==0 else None,root=0)
checkpoint=save_distributed_checkpoint(root,0,updated,t,run_id='LETKF-parity-v1',metadata={'filter_type':'LETKF'})
restored,_=load_distributed_checkpoint(checkpoint.path,local.layout,t,expected_run_id='LETKF-parity-v1',number_of_members=n)
for m in members: np.testing.assert_array_equal(restored.members[m],updated.members[m])
t.world.Barrier()
if t.world_rank==0: shutil.rmtree(root)
if t.world_rank==0: print(f'PASS LETKF MPI members={n}, ranks={t.world_size}, max_abs_error={err:.3g}')
