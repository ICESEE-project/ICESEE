"""Native scalar AR(1) perturbations use deterministic ensemble centering."""
from types import SimpleNamespace

import numpy as np
import pytest
from mpi4py import MPI

from ICESEE.src.parallelization.native_process_noise import (
    NativeProcessNoiseAdapter, canonical_noise_identity,
)


def settings(**kwargs):
    opts = dict(nd=10, nt=10, dt=.05, num_state_vars=5, total_state_param_vars=5,
                Nens=4, execution_mode=3, joint_estimation=False, localization_flag=False,
                vec_inputs=["h", "u", "v", "s", "basal_melt_field"],
                process_noise_spatial_policy={"basal_melt_field": "global_scalar"},
                process_noise_normalization="physical_ar1", process_noise_schedule="every_step",
                process_noise_vars=["basal_melt_field"], process_noise_start="stationary",
                process_noise_correlation_time=2., basal_melt_noise_basis="depth_amplitude",
                pig_center_melt_noise=True, sig_Q=[0., 0., 0., 0., .05], base_seed=137)
    return dict(opts, **kwargs)


def adapter(**kwargs):
    return NativeProcessNoiseAdapter(object(), topology=SimpleNamespace(spatial_comm=MPI.COMM_SELF),
                                     canonical_rows=np.arange(10), reference_coords=np.zeros((2, 2)),
                                     icesee_kwargs=settings(**kwargs))


@pytest.mark.parametrize("start", ["stationary", "zero"])
def test_centering_and_replay(start):
    kwargs = dict(process_noise_start=start, process_noise_start_step=2)
    baseline = adapter(pig_center_melt_noise=False, **kwargs)
    centered = adapter(**kwargs)
    try:
        for k in range(2, 7):
            raw = np.stack([baseline._increment(i, k, {}) for i in range(4)])
            values = np.stack([centered._increment(i, k, {}) for i in reversed(range(4))])[::-1]
            np.testing.assert_allclose(values, (raw - raw.mean(axis=0))*np.sqrt(4/3), atol=1e-15)
            np.testing.assert_allclose(values.mean(axis=0), 0., atol=1e-15)
            assert not values[:, :8].any() and values[:, 8].std() > 0
            np.testing.assert_array_equal(values[:, 8], values[:, 9])
        np.testing.assert_array_equal(adapter(**kwargs)._increment(2, 6, {}), values[2])
        with pytest.raises(ValueError):
            centered._increment(2, 6, {})
    finally:
        baseline.close()
        centered.close()


def test_opt_in_checkpoint_policy():
    legacy = settings()
    del legacy["pig_center_melt_noise"]
    assert canonical_noise_identity(legacy) == canonical_noise_identity(settings(pig_center_melt_noise=False))
    assert len({canonical_noise_identity(options) for options in
                (legacy, settings(), settings(Nens=8), settings(base_seed=211))}) == 4


@pytest.mark.parametrize("changed", [dict(Nens=1), dict(process_noise_schedule="observations"),
    dict(process_noise_vars=["h"]), dict(process_noise_spatial_policy={}), dict(execution_mode=2),
    dict(basal_melt_noise_basis="field"), dict(pig_center_melt_noise="false")])
def test_invalid_options(changed):
    with pytest.raises(ValueError, match="pig_center_melt_noise"):
        canonical_noise_identity(settings(**changed))
