"""PIG thickness updates under a reference permutation and partial surface coverage."""
import numpy as np
import pytest

from ICESEE.applications.icepack_model.examples.idealized_pig._thickness_analysis import (
    CollocatedThicknessAnalysis, thickness_analysis_policy,
)
from ICESEE.applications.icepack_model.examples.idealized_pig._melt_forcing import melt_experiment_identity
from ICESEE.applications.icepack_model.icepack_utils._reference_numbering import translate_observation_ids
from ICESEE.src.parallelization.distributed_adapter import DistributedBlockStateLayout, DistributedStateBlockLayout
from ICESEE.src.parallelization.distributed_fields import DistributedFieldRegistry
from ICESEE.src.parallelization.distributed_native_cycle import NativeObservationBatch, run_native_global_analysis_cycle
from ICESEE.src.parallelization.distributed_native_runtime import NativeDistributedMember, NativeDistributedMemberPool
from ICESEE.src.parallelization.distributed_runtime import members_for_ensemble_slot
from ICESEE.src.parallelization.distributed_streaming_runtime import (
    StreamingNativeDistributedMemberPool, run_native_store_streaming_analysis_cycle,
)
from ICESEE.src.parallelization.distributed_topology import create_distributed_topology


def test_policy_and_restart_identity():
    opts = dict(execution_mode=3, filter_type="EnKF", Nens=3, enkf_gain_formulation="prescribed_r",
                enkf_observation_error_mode="stochastic_R", vec_inputs=["s", "h", "basal_melt_field"], observed_params=["s"])
    assert thickness_analysis_policy(opts) == "collocated_surface"
    assert thickness_analysis_policy(dict(opts, execution_mode=2)) == "global"
    assert thickness_analysis_policy(dict(opts, enkf_gain_formulation="sampled_factor")) == "global"
    assert thickness_analysis_policy(dict(opts, filter_type="DEnKF")) == "global"
    with pytest.raises(ValueError, match="prescribed_r"):
        thickness_analysis_policy(dict(opts, execution_mode=2, pig_thickness_analysis="collocated_surface"))
    with pytest.raises(ValueError, match="pig_thickness_analysis"):
        thickness_analysis_policy(dict(opts, pig_thickness_analysis="bad"))
    for survey in ({"observed_vars": ["s", "u", "v"]}, {"all_observed": ["s"]}):
        assert thickness_analysis_policy(dict(opts, observed_params=[], **survey)) == "collocated_surface"
    for fields in (["h"], ["s", "h"], ["u", "v"], []):
        survey = dict(opts, observed_params=[], observed_vars=fields)
        assert thickness_analysis_policy(survey) == "global"
        with pytest.raises(ValueError, match="observed surface elevation"):
            thickness_analysis_policy(dict(survey, pig_thickness_analysis="collocated_surface"))
    assert thickness_analysis_policy(dict(opts, observed_vars=["h"])) == "global"
    # Recorded before the introduction of collocated thickness analysis.
    old = "pig-forcing-v1-5fd883f7e84821b8baed"
    assert melt_experiment_identity(dict(opts, pig_thickness_analysis="global")) == old
    assert melt_experiment_identity(opts) != old


def test_duplicate_surface_rows_across_batches_are_rejected():
    layout = DistributedBlockStateLayout(tuple(
        DistributedStateBlockLayout(name, i, 1, 0, 1) for i, name in enumerate(("s", "h"))))
    kernel = CollocatedThicknessAnalysis(layout)
    batch = NativeObservationBatch(np.array([0]), np.array([1.]), observation_variances=np.array([.5]))
    direct = NativeObservationBatch(np.array([1]), batch.values, observation_variances=batch.observation_variances)
    with pytest.raises(ValueError, match="direct thickness"):
        kernel.add_batch(direct, np.array([[1., 2.]]), np.array([[.5, -.5]]))
    for _ in range(2):
        kernel.add_batch(batch, np.array([[1., 2.]]), np.array([[.5, -.5]]))
    with pytest.raises(ValueError, match="one surface observation"):
        kernel.finish()


class Field:
    def __init__(self, name, start, values):
        self.name = name
        self.global_size = 6
        self.owned_start, self.owned_stop = start, start + len(values)
        self.values = values.copy()

    def read_owned(self):
        return self.values

    def write_owned(self, values):
        self.values[:] = values

    def synchronize_ghosts(self):
        pass


@pytest.mark.parametrize("streaming", [False, True])
@pytest.mark.parametrize("surface_available", [True, False])
def test_native_cycle_collocated_and_global_fields_against_dense_covariance(streaming, surface_available):
    # Also exercised with mpiexec -n 4: two spatial ranks, two ensemble slots, three members.
    world = pytest.importorskip("mpi4py.MPI").COMM_WORLD
    if world.size not in (1, 4):
        pytest.skip("fixture supports one or four MPI ranks")
    topology = create_distributed_topology(world, spatial_ranks=2 if world.size == 4 else 1)
    size = 6 // topology.spatial_ranks
    start = topology.spatial_rank * size
    members = members_for_ensemble_slot(3, topology.ensemble_groups, topology.ensemble_slot)
    names = ["s", "h", "u", "basal_melt_field"]
    opts = dict(nd=24, Nens=3, num_state_vars=4, vec_inputs=names, enkf_gain_formulation="prescribed_r",
                enkf_observation_error_mode="stochastic_R", inflation_factor=1.2)
    forecast = np.random.default_rng(71).uniform(1., 10., (24, 3))
    local_rows = np.concatenate([i * 6 + np.arange(start, start + size) for i in range(4)])

    class Adapter:
        def initialize_native_member(self, member_id, **kw):
            return self.reactivate_native_member(member_id, forecast[local_rows, member_id])

        def reactivate_native_member(self, member_id, packed_state, **kw):
            fields = [Field(name, start, values)
                      for name, values in zip(names, np.split(packed_state, 4))]
            return NativeDistributedMember(member_id, DistributedFieldRegistry(fields, layout_id="pig-test"))

        def forecast_native_member(self, member, timestep, **kw):
            pass

        def observe_native_member(self, member, rows, **kw):
            return member.fields.observe_owned_rows(rows)

        def finalize_native_analysis(self, member, forecast_owned, timestep, **kw):
            pass

    adapter = Adapter()
    if streaming:
        pool = StreamingNativeDistributedMemberPool(adapter, topology, opts, members)
        cycle = run_native_store_streaming_analysis_cycle
    else:
        pool = NativeDistributedMemberPool({m: adapter.initialize_native_member(m) for m in members})
        cycle = run_native_global_analysis_cycle

    # Two surface measurements and one velocity measurement. Spatial rank 1 owns no observations.
    observed = translate_observation_ids(np.array([1, 14, 3]), np.array([4, 2, 1, 0, 5, 3]))
    values = np.array([0., 9.25, 2.75])
    noise = np.array([[.2, -.1, -.1], [-.2, .3, -.1], [.3, -.4, .1]])
    variances = np.array([.01, .25, 3.])
    if not surface_available:
        observed, values, noise, variances = (array[[1]] for array in (observed, values, noise, variances))
    surface_positions = np.flatnonzero(observed < 6)
    batches = []
    for group in np.array_split(np.arange(observed.size), 2):
        positions, local = pool.route_observation_ids(observed[group], adapter, topology=topology, icesee_kwargs=opts)
        if not positions.size:
            continue
        ix = group[positions]
        batches.append(NativeObservationBatch(local, values[ix], {m: noise[ix, m] for m in members}, variances[ix]))
    kernel = CollocatedThicknessAnalysis(pool.layout)
    result = cycle(pool, adapter, 0, batches, number_of_batches=len(batches), topology=topology, icesee_kwargs=opts,
                   error_mode="stochastic_R", state_row_chunk_size=2, observation_row_analysis=kernel,
                   analysis_row_controls=kernel.apply_controls)

    prior_anomaly = forecast - forecast.mean(axis=1, keepdims=True)
    obs_anomaly = prior_anomaly[observed]
    innovation = values[:, None] + noise - forecast[observed]
    obs_cov = obs_anomaly @ obs_anomaly.T / 2 + np.diag(variances)
    posterior = forecast + (prior_anomaly @ obs_anomaly.T / 2) @ np.linalg.solve(obs_cov, innovation)
    posterior[6:12] = forecast[6:12]
    for idx in surface_positions:
        node = observed[idx]
        covariance = np.cov(forecast[6 + node], forecast[node])
        gain = covariance[0, 1] / (covariance[1, 1] + variances[idx])
        posterior[6 + node] += gain * innovation[idx]
    mean = posterior.mean(axis=1, keepdims=True)
    expected = mean + 1.2 * (posterior - mean)
    missing_h = 6 + np.setdiff1d(np.arange(6), observed[surface_positions])
    expected[missing_h] = forecast[missing_h]
    for member in members:
        np.testing.assert_allclose(result.local_analysis.members[member], expected[local_rows, member],
                                   rtol=1e-12, atol=1e-12)
