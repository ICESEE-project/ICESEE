"""Real-MPI parity for changing observation ownership and empty events."""

from pathlib import Path
import sys
import numpy as np
from mpi4py import MPI

from ICESEE.src.parallelization.distributed_fields import DistributedFieldRegistry
from ICESEE.src.parallelization.distributed_native_runtime import (
    NativeDistributedMember,
    NativeDistributedMemberPool,
)
from ICESEE.src.parallelization.distributed_native_cycle import (
    NativeObservationBatch,
    run_native_global_analysis_cycle,
)
from ICESEE.src.parallelization.distributed_topology import create_distributed_topology
from ICESEE.src.parallelization.distributed_runtime import members_for_ensemble_slot
from ICESEE.src.parallelization.distributed_analysis import prescribed_r_transform
from ICESEE.src.utils.localization import stochastic_observation_terms
from ICESEE.src.utils.observation_coverage import active_plan
from ICESEE.src.parallelization.mode3_checkpointing import (
    Mode3CheckpointManager,
    CheckpointPolicy,
    fresh_start_plan,
)
from ICESEE.src.utils.timestep_contract import completed_observations

world = MPI.COMM_WORLD
topology = create_distributed_topology(world, spatial_ranks=2)
start = 2 * topology.spatial_rank
members = members_for_ensemble_slot(3, topology.ensemble_groups, topology.ensemble_slot)
dense = np.array([[1.0, 2.0, 4.0], [2.0, 4.0, 5.0], [3.0, 4.0, 7.0], [5.0, 7.0, 8.0]])


class Field:
    name = "h"
    global_size = 4
    owned_start = start
    owned_stop = start + 2

    def __init__(self, values):
        self.values = values.copy()

    def read_owned(self):
        return self.values

    def write_owned(self, values):
        self.values[:] = values

    def synchronize_ghosts(self):
        pass


class Adapter:
    def forecast_native_member(self, member, timestep, **kw):
        member.unpack_owned(member.pack_owned() + 0.1)

    def observe_native_member(self, member, rows, **kw):
        return member.pack_owned()[np.asarray(rows) - start]

    def finalize_native_analysis(self, member, forecast_owned, timestep, **kw):
        pass


pool = NativeDistributedMemberPool(
    {
        m: NativeDistributedMember(
            m,
            DistributedFieldRegistry(
                [Field(dense[start : start + 2, m])], layout_id="coverage-mpi-v1"
            ),
        )
        for m in members
    }
)
adapter = Adapter()
data = np.array(
    [
        [0.0, np.nan, 1.0],
        [np.nan, np.nan, np.nan],
        [4.0, np.nan, np.nan],
        [np.nan, np.nan, np.nan],
    ]
)
options = dict(
    nd=4,
    Nens=3,
    vec_inputs=["h"],
    num_state_vars=1,
    number_obs_instants=3,
    obs_t=[1.0, 2.0, 3.0],
    obs_index=[1, 2, 3],
    enkf_observation_error_mode="stochastic_R",
    enkf_gain_formulation="prescribed_r",
    error_R=np.ones((3, 4)),
)
plan = active_plan(np.arange(4), data, options)
positions, local_rows = pool.route_observation_ids(
    plan.candidates, adapter, topology=topology, icesee_kwargs=options
)
controls = []
manager = Mode3CheckpointManager(
    Path(sys.argv[1]),
    run_id="coverage-mpi-v1",
    topology=topology,
    number_of_members=3,
    nt=3,
    analysis_steps=[0, 2],
    policy=CheckpointPolicy(every=1, keep_last=0),
    time_grid=np.arange(4.0),
)
analyses = 0
for column in range(3):
    rows = plan.columns[column]
    analyze = bool(len(rows))
    dense += 0.1
    batches = []
    if analyze:
        _, keep, offsets = plan.local_selection(column, positions)
        ha, eta, innovation = stochastic_observation_terms(
            dense[rows],
            data[rows, column],
            np.ones(len(rows)),
            42 + 1000003 * (column + 1),
        )
        batches = [
            NativeObservationBatch(
                local_rows[keep],
                data[rows, column][offsets],
                member_errors={m: eta[offsets, m] for m in members},
                observation_variances=np.ones(len(offsets)),
            )
        ]
        dense = dense @ prescribed_r_transform(ha, innovation, np.ones(len(rows)))
        analyses += 1

    def control(**kw):
        controls.append(column)
        return kw["analysis_vec"]

    result = run_native_global_analysis_cycle(
        pool,
        adapter,
        column,
        batches,
        number_of_batches=int(analyze),
        topology=topology,
        icesee_kwargs=options,
        error_mode="stochastic_r",
        state_row_chunk_size=1,
        analysis_row_controls=control,
    )
    for member in members:
        np.testing.assert_allclose(
            result.local_analysis.members[member],
            dense[start : start + 2, member],
            rtol=3e-14,
            atol=3e-14,
        )
    manager.commit_step(
        column, result.local_analysis, did_analysis=analyze, analyses_completed=analyses
    )
    resumed = manager.prepare_resume()
    assert resumed.analyses_completed == analyses
    assert (
        completed_observations(options["obs_index"], resumed.start_step) == column + 1
    )
assert 1 not in controls and set(controls) == {0, 2}
world.Barrier()
if world.rank == 0:
    print(
        "PASS: MPI sparse-row parity, valid zero, empty event, zero-observation spatial rank, uneven members and checkpoint cursors",
        flush=True,
    )

# A bad writer-only selector must fail on peers before their next collective.
import h5py
from ICESEE.src.parallelization._mpi_generate_synthetic_observations import (
    generate_synthetic_observations,
)
from ICESEE.src.parallelization.EnKF_parallel_io import EnKF_fully_parallel_IO

root = Path(sys.argv[1]).parent / "generation-failure"
if world.rank == 0:
    root.mkdir(exist_ok=False)
    with h5py.File(root / "true_nurged_states.h5", "w") as handle:
        handle["true_state"] = np.ones((4, 4))
world.Barrier()
bad = dict(
    options,
    t=np.arange(4.0),
    observation_times=[1.0, 2.0, 3.0],
    observation_selection={"h": {"indices": [99]}},
    default_run=True,
    even_distribution=False,
    subcomm=None,
    comm_world=world,
    Nens=4,
    total_state_param_vars=1,
    sig_obs=[1.0],
    observed_vars=["h"],
    observed_params=[],
    params_vec=[],
    all_observed=["h"],
    true_nurged_file=str(root / "true_nurged_states.h5"),
    synthetic_obs_file=str(root / "synthetic_obs.h5"),
)
for kind in ("dense", "compact"):
    refused = False
    try:
        if kind == "dense":
            generate_synthetic_observations(**bad)
        else:
            io = EnKF_fully_parallel_IO.__new__(EnKF_fully_parallel_IO)
            io.nd = 4
            io.nt = 4
            io.nens = 4
            io.mpi_comm = world
            io.base_path = str(root)
            io.icesee_kwargs = dict(bad)
            EnKF_fully_parallel_IO._create_synthetic_observations.__wrapped__(
                io, **dict(bad)
            )
    except ValueError as exc:
        assert "Synthetic observation generation failed" in str(exc)
        refused = True
    assert world.allreduce(int(refused)) == world.size
if world.rank == 0:
    print(
        "PASS: dense and compact writer failures propagated to all four ranks",
        flush=True,
    )
