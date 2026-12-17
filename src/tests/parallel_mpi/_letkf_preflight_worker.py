"""Exercise collective LETKF preflight failures on a real four-rank topology.

Run with the checkout importable as ``ICESEE`` and a working MPI environment::

    mpiexec -n 4 python src/tests/parallel_mpi/_letkf_preflight_worker.py

Exactly one rank receives invalid metadata in each case. Every rank must
refuse the cycle before its observation callback runs, without hanging peers.
"""

import numpy as np
from mpi4py import MPI

from ICESEE.src.parallelization.distributed_adapter import (
    DistributedAnalysisTargets,
    DistributedObservationCoordinates,
    DistributedStateLayout,
)
from ICESEE.src.parallelization.distributed_runtime import LocalMemberEnsemble
from ICESEE.src.parallelization.distributed_topology import create_distributed_topology
from ICESEE.src.parallelization.letkf_runtime import apply_letkf_local


world = MPI.COMM_WORLD
if world.size != 4:
    raise SystemExit("LETKF preflight regression requires exactly four MPI ranks")
topology = create_distributed_topology(world, spatial_ranks=2)
start = 2 * topology.spatial_rank
layout = DistributedStateLayout(4, start, start + 2)
local = LocalMemberEnsemble(
    layout,
    {topology.ensemble_slot: np.array([1.0, 2.0]) + topology.ensemble_slot},
)
local_rows = np.arange(2, dtype=np.int64)
global_rows = layout.local_to_global_rows(local_rows)
observations = DistributedObservationCoordinates(
    "height", np.array([start], dtype=np.int64), np.array([[float(start)]])
)


def run_refusal(case, expected):
    target_rows = global_rows.copy()
    target_name = "height-target"
    budget = 1.0
    if case == "bad_global_row" and world.rank == 1:
        target_rows[0] += 10
    if case == "bad_budget" and world.rank == 2:
        budget = float("nan")
    if case == "different_target_metadata" and world.rank == 0:
        target_name = "different-target"
    target = DistributedAnalysisTargets(
        target_name, local_rows, target_rows,
        global_rows[:, None].astype(np.float64), ("height",),
    )
    calls = []

    def observe(rows):
        calls.append(len(rows))
        return {topology.ensemble_slot: np.ones(len(rows))}

    refusal = None
    try:
        apply_letkf_local(
            local, target, observations, np.array([1.0]), np.array([1.0]),
            observe, radius=10.0, topology=topology,
            icesee_kwargs={"Nens": 2, "observation_error_model": "diagonal",
                           "analysis_memory_budget_mb": budget,
                           "letkf_target_chunk_size": 2},
            observation_chunk_size=1,
        )
    except Exception as error:
        refusal = f"{type(error).__name__}: {error}"

    outcomes = world.allgather((refusal, len(calls)))
    if not all(error is not None and "LETKF collective refusal" in error and
               expected in error and count == 0 for error, count in outcomes):
        raise AssertionError(f"{case}: expected all-rank refusal before observations: {outcomes}")


run_refusal("bad_global_row", "inconsistent global rows")
run_refusal("bad_budget", "analysis_memory_budget_mb must be finite and positive")
run_refusal("different_target_metadata", "ensemble metadata differs")
if world.rank == 0:
    print("PASS: four-rank LETKF preflight failures propagate before observation evaluation", flush=True)
