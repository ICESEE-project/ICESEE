"""Collectively verify rank agreement on real-observation input arrays."""
import numpy as np
from mpi4py import MPI

from ICESEE.applications.icepack_model.examples.idealized_pig._reference_generation import (
    require_consistent_observation_arrays,
)

world = MPI.COMM_WORLD
assert world.size >= 2
values = np.array([[1., np.nan], [2., 3.]], dtype=np.float64)
errors = np.array([[.1, .2], [np.nan, .3]], dtype=np.float64)
require_consistent_observation_arrays(world, values, errors)

different = values.copy()
if world.rank == 1:
    different[1, 1] += 1.
try:
    require_consistent_observation_arrays(world, different, errors)
except ValueError as exc:
    assert 'differ across ranks' in str(exc)
else:
    raise AssertionError('rank-divergent observation values were accepted')

wrong_dtype = values.astype(object) if world.rank == 1 else values
try:
    require_consistent_observation_arrays(world, wrong_dtype, errors)
except ValueError as exc:
    assert 'hashing failed' in str(exc)
else:
    raise AssertionError('rank-local malformed observations were accepted')

world.Barrier()
if world.rank == 0:
    print('PASS external observation rank agreement and collective refusal', flush=True)
