"""A forecast mean is an offline diagnostic paired to a committed snapshot."""
import hashlib

import numpy as np
import pytest

from src.parallelization.analysis_diagnostics import prepare_analysis_diagnostics
from src.parallelization.distributed_adapter import DistributedBlockStateLayout, DistributedStateBlockLayout
from src.tests.test_distributed_native_cycle import _topology

FIELDS = ("h", "s", "basal_melt_field")
LAYOUT = DistributedBlockStateLayout(tuple(
    DistributedStateBlockLayout(name, 2*i, 2, 0, 2)
    for i, name in enumerate(("h", "u", "v", "s", "basal_melt_field"))))
META = dict(timestep=299, model_time=15., run_id="test")


def test_forecast_means_native_order_across_chunks(tmp_path):
    diag = prepare_analysis_diagnostics(LAYOUT, 3, _topology(), forecast_mean_fields=FIELDS)
    block = np.arange(30.).reshape(10, 3)
    for stage in diag.stats:
        values = block if stage == "forecast" else block + 123.
        for start in range(0, 10, 3):
            rows = slice(start, min(start+3, 10))
            diag.observe(stage, rows, values[rows])
    assert not diag.finish()["truth_available"]
    digest = diag.write_forecast_means(tmp_path, **META)
    file = tmp_path / "forecast_00000299.npz"
    assert digest == hashlib.sha256(file.read_bytes()).hexdigest()
    with np.load(file, allow_pickle=False) as z:
        assert set(z.files) == set(FIELDS) | set(META)
        for key, value in META.items():
            assert z[key].item() == value
        for key, row in zip(FIELDS, (0, 6, 8)):
            np.testing.assert_array_equal(z[key], block[row:row+2].mean(axis=1))
    assert diag.write_forecast_means(tmp_path, **META) == digest
    with pytest.raises(ValueError, match="different run"):
        diag.write_forecast_means(tmp_path, **dict(META, run_id="other"))
    assert hashlib.sha256(file.read_bytes()).hexdigest() == digest


def test_optional_root_only_forecast_means(tmp_path):
    topology = _topology()
    assert not prepare_analysis_diagnostics(LAYOUT, 3, topology).forecast_means
    topology.is_ensemble_root = False
    assert not prepare_analysis_diagnostics(LAYOUT, 3, topology, forecast_mean_fields=FIELDS).forecast_means
    topology.spatial_ranks = 2
    with pytest.raises(RuntimeError, match="one spatial rank"):
        prepare_analysis_diagnostics(LAYOUT, 3, topology, forecast_mean_fields=FIELDS)


@pytest.mark.parametrize("stop", [9, 10, 11])
def test_never_publish_partial_forecast(tmp_path, monkeypatch, stop):
    diag = prepare_analysis_diagnostics(LAYOUT, 3, _topology(), forecast_mean_fields=FIELDS)
    diag.observe("forecast", slice(0, min(10, stop)), np.zeros((min(10, stop), 3)))
    if stop == 11:
        diag.observe("forecast", slice(9, 10), np.zeros((1, 3)))
    def fail(*args, **kwargs):
        raise OSError("No space left")
    monkeypatch.setattr(np, "savez", fail)
    with pytest.raises(OSError if stop == 10 else ValueError):
        diag.write_forecast_means(tmp_path, **META)
    assert not list(tmp_path.iterdir())
