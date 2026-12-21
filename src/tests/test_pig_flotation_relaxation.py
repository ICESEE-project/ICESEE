from types import SimpleNamespace

import numpy as np
import pytest

from ICESEE.applications.icepack_model.examples.idealized_pig import _flotation_relaxation as policy
from ICESEE.applications.icepack_model.examples.idealized_pig.pace.prepare_pig_melt_experiment import configure
from ICESEE.src.parallelization.distributed_adapter import DistributedBlockStateLayout, DistributedStateBlockLayout
from ICESEE.src.parallelization.distributed_runtime import LocalMemberEnsemble


class Serial:
    def Get_rank(self):
        return 0

    def Get_size(self):
        return 1

    def allgather(self, x):
        return [x]

    def Allreduce(self, x, out):
        out[:] = x


def test_contraction_preserves_mean_and_other_fields(monkeypatch):
    layout = DistributedBlockStateLayout(tuple(
        DistributedStateBlockLayout(name, i*5, 5, 0, 5)
        for i, name in enumerate(("h", "s", "basal_melt_field"))))
    topology = SimpleNamespace(world=Serial(), spatial_comm=Serial(), ensemble_comm=Serial())
    values = np.arange(60., dtype=float).reshape(4, 15) + 40.
    analysis = LocalMemberEnsemble(layout, dict(enumerate(values.copy())))
    forecast = LocalMemberEnsemble(layout, dict(enumerate(values-2)))

    def masks(prior, *_):
        assert prior is forecast
        for m in prior.member_ids:
            yield m, np.array([0, 1, m < 2, m < 1, m < 2])

    monkeypatch.setattr(policy, "_forecast_masks", masks)
    args = (analysis, forecast, topology, dict(k=10, Nens=4), .5)
    assert policy.contract_thickness(*args, [5, 6]) is analysis
    result = policy.contract_thickness(*args, [5, 6, 7, 8])
    adjusted = np.stack(list(result.members.values()))
    np.testing.assert_allclose(adjusted.mean(0), values.mean(0))
    np.testing.assert_allclose(adjusted.std(0) / values.std(0), [1, 1, .5, .625] + [1]*11)
    np.testing.assert_array_equal(adjusted[:, 4:], values[:, 4:])
    np.testing.assert_array_equal(np.stack(list(analysis.members.values())), values)
    with pytest.raises(RuntimeError, match="collocated"):
        policy.contract_thickness(*args, [12])


@pytest.mark.parametrize("algorithm", ["enkf", "letkf"])
def test_only_planned_changes(tmp_path, algorithm):
    config = {"enkf-parameters": dict(enkf_gain_formulation="prescribed_r",
                                     enkf_observation_error_mode="stochastic_R",
                                     pig_analysis_state_policy="diagnostic_balance",
                                     observed_params=["s"], vec_inputs=["h", "s", "basal_melt_field"])}
    def variant(name):
        return configure(config, tmp_path, algorithm, False, 137, name)["enkf-parameters"]

    reference = variant("moderate-rtpp")
    assert policy.flotation_strength(reference) == 0
    assert reference["analysis_spread_relaxation_factors"] == {"h": .6, "basal_melt_field": .6}
    reference["analysis_spread_relaxation_factors"]["h"] = .35
    assert reference == variant("thickness-rtpp")
    reference["pig_flotation_contraction"] = .5
    assert reference == variant("flotation-rtpp")
    assert policy.flotation_strength(reference) == .5
    for change in (dict(model_nprocs=2), dict(pig_flotation_contraction=1.),
                   dict(observed_params=["h"]), dict(pig_flotation_contraction=np.nan)):
        with pytest.raises(ValueError):
            policy.flotation_strength(dict(reference, **change))
