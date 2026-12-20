"""Forecast consistency without a reference trajectory or member perturbations."""
import json
from types import SimpleNamespace

import numpy as np
import pytest

from src.parallelization.analysis_diagnostics import prepare_analysis_diagnostics
from src.parallelization.distributed_adapter import DistributedBlockStateLayout, DistributedStateBlockLayout


def observer(rows, values, sigma):
    comm = SimpleNamespace(allgather=lambda x: [x], bcast=lambda x, root: x)
    topology = SimpleNamespace(is_ensemble_root=True, world=comm, spatial_comm=comm, ensemble_comm=comm)
    layout = DistributedBlockStateLayout((DistributedStateBlockLayout("h", 0, 6, 1, 3),
                                          DistributedStateBlockLayout("s", 6, 6, 2, 5)))
    return prepare_analysis_diagnostics(layout, 3, topology, identity_observations=(rows, values, sigma))


def test_forecast_is_compared_to_active_rows_at_correct_global_offsets():
    diagnostic = observer([10, 8, 2], [11., 0., 8.], [2., 1., 1.])
    members = np.array([[0, 1, 2], [2, 3, 4], [1, 2, 3], [99, 99, 99], [3, 5, 7]], float)
    original = members.copy()
    for stage in ("forecast", "raw_analysis"):
        for block in (slice(0, 3), slice(3, 5)):
            diagnostic.observe(stage, block, members[block])
    report = diagnostic.finish()
    assert report["truth_available"] is False
    assert "innovations" not in report["stages"]["raw_analysis"]["s"]
    fields = report["stages"]["forecast"]
    assert fields["s"]["innovations"] == pytest.approx(dict(
        rows=2, nonfinite_rows=0, mean_observation_minus_forecast=2.,
        rms_innovation=np.sqrt(20.), rms_expected=np.sqrt(5.),
        mean_squared_standardized_innovation=3.25))
    assert fields["h"]["innovations"]["mean_observation_minus_forecast"] == 5.
    np.testing.assert_array_equal(members, original)


def test_spatial_parts_are_combined_by_observation_count():
    left, right = observer([8], [0.], [1.]), observer([9, 10], [3., 6.], [1., 2.])
    for diagnostic in (left, right):
        diagnostic.observe("forecast", slice(2, 5), np.zeros((3, 3)))
    left.topology.spatial_comm.allgather = lambda part: [part, (right.stats, False, [])]
    item = left.finish()["stages"]["forecast"]["s"]["innovations"]
    assert item["rows"] == 3
    assert item["mean_observation_minus_forecast"] == 3.
    assert item["mean_squared_standardized_innovation"] == 6.


def test_rejected_forecast_rows_and_empty_rank_are_safe():
    diagnostic = observer([8], [0.], [1.])
    diagnostic.observe("forecast", slice(2, 3), np.array([[np.nan, 1., 2.]]))
    report = diagnostic.finish()
    item = report["stages"]["forecast"]["s"]["innovations"]
    assert item["rows"] == 0 and item["nonfinite_rows"] == 1
    assert item["rms_expected"] is None
    json.dumps(report, allow_nan=False)
    empty = observer(np.array([], int), [], [])
    empty.observe("forecast", slice(0, 5), np.ones((5, 3)))
    assert "innovations" not in empty.finish()["stages"]["forecast"]["s"]


@pytest.mark.parametrize("rows,sigma", [([0], [1.]), ([8], [0.]), ([8], [np.nan]), ([8], [])])
def test_malformed_observation_data_fail_collectively(rows, sigma):
    with pytest.raises(RuntimeError, match="diagnostic setup failed"):
        observer(rows, [1.], sigma)
