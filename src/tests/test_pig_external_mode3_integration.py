"""PIG mode-3 external observations never require a synthetic truth file.

Uses the existing mocked driver harness; run in the installed Icepack environment.
"""
import hashlib
import json

import h5py
import numpy as np
import pytest

pytest.importorskip('firedrake')
from ICESEE.src.tests.test_icepack_mode3_runner import (
    runner, _install_runner_fakes, _runner_kwargs, mode3_checkpointing, _REFERENCE_COORDS,
)
from ICESEE.applications.icepack_model.examples.idealized_pig import _icepack_model


def make_observations(path):
    with h5py.File(path, 'w') as f:
        f.create_dataset('hu_obs', data=np.array([[1.], [2.], [3.], [4.]]))
        f.create_dataset('R', data=np.full((1, 4), .5))
        f.create_dataset('obs_index', data=[1])
        f.create_dataset('obs_t', data=[1.])
        f.attrs['R_quantity'] = 'standard_deviation'
        f.attrs['R_layout'] = 'observations_by_state'
        f.attrs['observation_operator'] = 'identity_state_rows'
        f.attrs['observation_time_units'] = 'model_years_since_start'
        f.attrs['observation_time_origin'] = '2000-01-01T00:00:00Z'
        f.attrs['observation_calendar'] = 'proleptic_gregorian'
        f.attrs['observation_coordinate_system'] = 'test-projected-metres'
        f.attrs['observation_coordinate_units'] = 'm'
        coords = np.ascontiguousarray(_REFERENCE_COORDS, dtype='<f8')
        shape = np.asarray(coords.shape, dtype='<i8').tobytes()
        f.attrs['observation_node_coordinates_sha256'] = hashlib.sha256(shape + coords.tobytes()).hexdigest()
        f.attrs['observation_units'] = json.dumps({'h': 'm'})
        f.attrs['observed_fields'] = json.dumps(['h'])
        f.attrs['observed_field_layout'] = json.dumps(['h'])


def test_external_driver_runs_without_any_truth_and_pins_contents(tmp_path, monkeypatch):
    path = tmp_path / 'external.h5'
    make_observations(path)
    recorded_ids, truths = [], []
    records = _install_runner_fakes(monkeypatch, observation_steps=[1])
    original_save = mode3_checkpointing.save_distributed_checkpoint
    def save(*args, run_id, **kwargs):
        recorded_ids.append(run_id)
        return original_save(*args, run_id=run_id, **kwargs)
    monkeypatch.setattr(mode3_checkpointing, 'save_distributed_checkpoint', save)

    original_cycle = runner.run_native_global_analysis_cycle
    def cycle(*args, **kwargs):
        kwargs.pop('analysis_diagnostics', None)
        return original_cycle(*args, **kwargs)
    monkeypatch.setattr(runner, 'run_native_global_analysis_cycle', cycle)
    def diagnostics(*args, truth_file, **kwargs):
        truths.append(truth_file)
        return object()
    monkeypatch.setattr(runner, 'prepare_analysis_diagnostics', diagnostics)
    monkeypatch.setattr(runner, 'publish_analysis_diagnostics', lambda *args, **kwargs: None)

    def run(out):
        opts = _runner_kwargs(out, nt=2, observation_data_file=str(path),
            filter_type='EnKF', enkf_observation_error_mode='stochastic_R',
            observed_params=['h'], vec_inputs=['h'], num_state_vars=1,
            num_param_vars=0, observation_expected_units={'h': 'm'},
            observation_time_origin='2000-01-01T00:00:00Z',
            observation_calendar='proleptic_gregorian',
            observation_coordinate_system='test-projected-metres',
            observation_coordinate_units='m',
            pig_allow_shared_geometry_prior=True, analysis_stage_diagnostics=True, hThresh=30.)
        opts['t'] = np.array([0., 1., 2.])
        return runner.run_icepack_execution_mode_3(**opts)

    first = run(tmp_path / 'first')
    first_id = recorded_ids[0]
    assert records.calls['true_wrong'] == records.calls['synth_obs'] == 0
    assert truths == [None]
    assert first['true_nurged_file'] is None
    assert first['synthetic_obs_file'] == str(path.resolve())
    assert not list(tmp_path.rglob('true_nurged_states.h5'))
    assert ':external-observations-sha256:' in first_id

    # A changed observation artifact must create a different checkpoint run ID.
    with h5py.File(path, 'r+') as f:
        f['hu_obs'][0, 0] = 5.
    recorded_ids.clear()
    run(tmp_path / 'second')
    assert recorded_ids[0] != first_id


@pytest.mark.parametrize('external,expected', [(False, 'true'), (True, 'wrong')])
def test_initial_context_uses_forecast_prior_for_external_observations(monkeypatch, external, expected):
    """Only the external path switches away from the synthetic truth scenario."""
    from mpi4py import MPI
    seen = []
    monkeypatch.setattr(_icepack_model, 'initializeMesh', lambda **kw: ('mesh', {}, 'Q', 'V'))
    monkeypatch.setattr(_icepack_model, 'initializeRun', lambda *a, **kw: tuple(range(12)))
    monkeypatch.setattr(_icepack_model.icepack.models, 'IceStream', lambda **kw: 'model')
    monkeypatch.setattr(_icepack_model.icepack.solvers, 'FlowSolver', lambda *a, **kw: 'solver')
    def melt(*args, experiment, **kwargs):
        seen.append(experiment)
        return 'melt', 1.
    monkeypatch.setattr(_icepack_model, 'BasalMeltRate', melt)
    options = {'comm': MPI.COMM_SELF}
    if external:
        options['observation_data_file'] = '/data/measured.h5'
    _icepack_model.initialize_model(**options)
    assert seen == [expected]
