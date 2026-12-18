"""Truth-free packed observation input contracts for PIG mode 3."""
import hashlib
import json

import h5py
import numpy as np
import pytest

from ICESEE.applications.icepack_model.examples.idealized_pig._reference_generation import (
    external_observation_path, validate_external_observation_artifact,
    require_consistent_observation_arrays, validate_external_active_plan,
)
from ICESEE.src.utils.localization import active_observation_std
from ICESEE.src.utils.observation_coverage import active_plan


def options(tmp_path, observation):
    return dict(observation_data_file=str(observation), data_path=str(tmp_path / 'output'),
        filter_type='LETKF', observation_error_model='diagonal', observed_params=['s'],
        vec_inputs=['s'], num_state_vars=1, num_param_vars=0,
        observation_expected_units={'s': 'm'},
        observation_time_origin='2000-01-01T00:00:00Z',
        observation_calendar='proleptic_gregorian',
        observation_coordinate_system='test-projected-metres',
        observation_coordinate_units='m',
        _observation_coordinates=np.array([[0., 0.], [1., 0.]]),
        pig_allow_shared_geometry_prior=True,
        number_obs_instants=2, obs_t=np.array([.05, .1]), t=np.array([0., .05, .1]))


def artifact(path):
    with h5py.File(path, 'w') as f:
        f.create_dataset('hu_obs', data=[[4., np.nan], [5., 6.]])
        f.create_dataset('R', data=[[.1, .2], [np.nan, .2]])
        f.create_dataset('obs_index', data=[1, 2])
        f.create_dataset('obs_t', data=[.05, .1])
        f.attrs['R_quantity'] = 'standard_deviation'
        f.attrs['R_layout'] = 'observations_by_state'
        f.attrs['observation_operator'] = 'identity_state_rows'
        f.attrs['observation_time_units'] = 'model_years_since_start'
        f.attrs['observation_time_origin'] = '2000-01-01T00:00:00Z'
        f.attrs['observation_calendar'] = 'proleptic_gregorian'
        f.attrs['observation_coordinate_system'] = 'test-projected-metres'
        f.attrs['observation_coordinate_units'] = 'm'
        coords = np.array([[0., 0.], [1., 0.]], dtype='<f8')
        shape = np.asarray(coords.shape, dtype='<i8').tobytes()
        f.attrs['observation_node_coordinates_sha256'] = hashlib.sha256(shape + coords.tobytes(order='C')).hexdigest()
        f.attrs['observation_units'] = json.dumps({'s': 'm'})
        f.attrs['observed_fields'] = json.dumps(['s'])
        f.attrs['observed_field_layout'] = json.dumps(['s'])
        # Real observations do not inherit a synthetic generation seed or
        # require their R to match the synthetic sig_obs configuration.
        f.attrs['synthetic_observation_seed'] = 99999
        f.attrs['observation_std_by_field'] = [999.]


def test_external_source_does_not_require_truth_and_missing_rows_are_allowed(tmp_path):
    path = tmp_path / 'observations.h5'
    artifact(path)
    opts = options(tmp_path, path)
    assert external_observation_path(opts) == path.resolve()
    with h5py.File(path, 'r') as f:
        validate_external_observation_artifact(f, opts, 2, np.array([1, 2]))
        data, errors = f['hu_obs'][:], f['R'][:]
    opts['error_R'] = errors
    plan = active_plan(np.array([0, 1]), data, opts)
    np.testing.assert_array_equal(plan.columns[0], [0, 1])
    np.testing.assert_array_equal(plan.columns[1], [1])
    for column, rows in enumerate(plan.columns):
        active_observation_std(opts, column, rows)
    assert validate_external_active_plan(plan, opts) == {'active_events': 2, 'active_rows_total': 3}
    assert not (tmp_path / 'true_nurged_states.h5').exists()


@pytest.mark.parametrize('changes', [
    {'generate_true_state': True}, {'generate_synthetic_obs': True},
    {'generate_nurged_state': True}, {'reference_data_path': '/tmp/reference'},
    {'diagnostic_fork_checkpoint': '/tmp/checkpoint'},
    {'initial_perturbation_vars': ['h']},
    {'pig_allow_shared_geometry_prior': False},
    {'filter_type': 'EnKF', 'enkf_observation_error_mode': 'legacy_prior_anomalies'},
    {'filter_type': 'LETKF', 'observation_error_model': 'correlated'},
])
def test_conflicting_or_unsupported_modes_are_refused(tmp_path, changes):
    path = tmp_path / 'observations.h5'
    artifact(path)
    with pytest.raises(ValueError):
        external_observation_path(dict(options(tmp_path, path), **changes))


def test_external_source_inside_output_is_refused_even_through_symlink(tmp_path):
    output = tmp_path / 'output'
    output.mkdir()
    path = output / 'observations.h5'
    artifact(path)
    alias = tmp_path / 'alias.h5'
    alias.symlink_to(path)
    with pytest.raises(ValueError, match='outside'):
        external_observation_path(options(tmp_path, alias))


def test_resume_does_not_reapply_initial_perturbations(tmp_path):
    path = tmp_path / 'observations.h5'
    artifact(path)
    opts = dict(options(tmp_path, path), resume_from_checkpoint=True,
                initial_perturbation_vars=['h'])
    opts.pop('pig_allow_shared_geometry_prior')
    assert external_observation_path(opts) == path.resolve()


@pytest.mark.parametrize('attribute,value', [
    ('R_quantity', 'variance'), ('R_layout', 'state_by_observations'),
    ('observation_operator', 'interpolated'), ('observation_units', '{}'),
    ('observation_time_units', 'days_since_start'),
    ('observation_time_origin', '2001-01-01T00:00:00Z'),
    ('observation_calendar', '360_day'),
    ('observation_coordinate_system', 'different-projection'),
    ('observation_coordinate_units', 'km'),
    ('observation_node_coordinates_sha256', '0' * 64),
    ('observation_units', '{"s":"feet"}'),
    ('observed_fields', '["h"]'), ('observed_field_layout', '["h"]'),
])
def test_ambiguous_observation_metadata_is_refused(tmp_path, attribute, value):
    path = tmp_path / 'observations.h5'
    artifact(path)
    with h5py.File(path, 'r+') as f:
        f.attrs[attribute] = value
        with pytest.raises(ValueError):
            validate_external_observation_artifact(f, options(tmp_path, path), 2, [1, 2])


def test_wrong_schedule_and_invalid_active_error_are_refused(tmp_path):
    path = tmp_path / 'observations.h5'
    artifact(path)
    opts = options(tmp_path, path)
    with h5py.File(path, 'r+') as f:
        f['obs_index'][1] = 1
        with pytest.raises(ValueError, match='incompatible'):
            validate_external_observation_artifact(f, opts, 2, [1, 2])
        f['obs_index'][1] = 2
        f['R'][1, 1] = 0.
        validate_external_observation_artifact(f, opts, 2, [1, 2])
        data, opts['error_R'] = f['hu_obs'][:], f['R'][:]
    plan = active_plan(np.array([0, 1]), data, opts)
    with pytest.raises(ValueError, match='positive'):
        active_observation_std(opts, 1, plan.columns[1])


def test_external_times_must_be_on_the_model_grid(tmp_path):
    path = tmp_path / 'observations.h5'
    artifact(path)
    opts = options(tmp_path, path)
    opts['obs_t'] = np.array([.05, .11])
    with h5py.File(path, 'r+') as f:
        f['obs_t'][1] = .11
        with pytest.raises(ValueError, match='model-grid'):
            validate_external_observation_artifact(f, opts, 2, [1, 2])


@pytest.mark.parametrize('missing', ['observation_time_units', 'observation_time_origin', 'observation_calendar'])
def test_external_time_metadata_is_required(tmp_path, missing):
    path = tmp_path / 'observations.h5'
    artifact(path)
    with h5py.File(path, 'r+') as f:
        del f.attrs[missing]
        with pytest.raises(ValueError, match='observation_time|observation_calendar'):
            validate_external_observation_artifact(f, options(tmp_path, path), 2, [1, 2])


@pytest.mark.parametrize('missing', ['observation_coordinate_system', 'observation_coordinate_units', 'observation_node_coordinates_sha256'])
def test_external_coordinate_metadata_is_required(tmp_path, missing):
    path = tmp_path / 'observations.h5'
    artifact(path)
    with h5py.File(path, 'r+') as f:
        del f.attrs[missing]
        with pytest.raises(ValueError, match='coordinate|mesh'):
            validate_external_observation_artifact(f, options(tmp_path, path), 2, [1, 2])


def test_external_time_origin_must_be_explicit_in_configuration(tmp_path):
    path = tmp_path / 'observations.h5'
    artifact(path)
    opts = options(tmp_path, path)
    opts.pop('observation_time_origin')
    with h5py.File(path, 'r') as f:
        with pytest.raises(ValueError, match='observation_time_origin'):
            validate_external_observation_artifact(f, opts, 2, [1, 2])


def test_external_coordinates_must_match_shape_finiteness_and_order(tmp_path):
    path = tmp_path / 'observations.h5'
    artifact(path)
    with h5py.File(path, 'r') as f:
        for coordinates in (np.array([[1., 0.], [0., 0.]]),
                            np.array([[0., 0.], [np.nan, 0.]]),
                            np.array([[0., 0.], [0., 0.]]),
                            np.zeros((2, 3))):
            opts = dict(options(tmp_path, path), _observation_coordinates=coordinates)
            with pytest.raises(ValueError, match='coordinate|mesh'):
                validate_external_observation_artifact(f, opts, 2, [1, 2])


def test_rank_disagreement_on_loaded_observation_values_is_refused():
    class Mismatched:
        def allgather(self, value):
            return [value, (None, 'f' * 64)]
    with pytest.raises(ValueError, match='differ across ranks'):
        require_consistent_observation_arrays(Mismatched(), np.array([[1., np.nan]]), np.array([[.1], [.2]]))


def test_empty_forecast_only_observation_arrays_can_be_hashed():
    class Local:
        def allgather(self, value):
            return [value]
    value = require_consistent_observation_arrays(Local(), np.empty((2, 0)), np.empty((0, 2)))
    assert len(value) == 64


def test_all_missing_observations_require_explicit_forecast_only_mode(tmp_path):
    opts = options(tmp_path, tmp_path / 'obs.h5')
    opts['error_R'] = np.full((2, 2), np.nan)
    plan = active_plan(np.array([0, 1]), np.full((2, 2), np.nan), opts)
    with pytest.raises(ValueError, match='no finite active observations'):
        validate_external_active_plan(plan, opts)
    assert validate_external_active_plan(plan, dict(opts, analysis_enabled=False)) == {
        'active_events': 0, 'active_rows_total': 0}


@pytest.mark.parametrize('algorithm', ['EnKF', 'LETKF'])
def test_truth_diagnostics_cannot_change_the_analysis(algorithm):
    """Both analysis cycles use identical inputs with and without truth metrics."""
    from src.tests.test_distributed_native_cycle import _Adapter, _member, _topology
    from src.tests.test_letkf_analysis_callbacks import _request
    from src.parallelization.analysis_diagnostics import NativeAnalysisDiagnostics
    from src.parallelization.distributed_native_cycle import NativeObservationBatch, run_native_global_analysis_cycle
    from src.parallelization.distributed_native_runtime import NativeDistributedMemberPool

    def run(truth):
        pool = NativeDistributedMemberPool({m: _member(m) for m in range(3)})
        topology = _topology()
        diagnostic = NativeAnalysisDiagnostics(pool.layout, 3, topology, truth)
        if algorithm == 'LETKF':
            kwargs = dict(letkf_requests=[_request(pool.layout)],
                icesee_kwargs=dict(Nens=3, filter_type='LETKF', observation_error_model='diagonal',
                                   letkf_target_chunk_size=2), error_mode='unused')
            batches, count = [], 0
        else:
            kwargs = dict(icesee_kwargs=dict(Nens=3, filter_type='EnKF'),
                          error_mode='legacy_prior_anomalies')
            batches, count = [NativeObservationBatch(np.array([0, 4]), np.array([2., 7.]))], 1
        return run_native_global_analysis_cycle(pool, _Adapter(), 1, batches,
            number_of_batches=count, topology=topology, analysis_diagnostics=diagnostic, **kwargs)

    truth_free = run(None)
    with_truth = run(np.arange(5.))
    for member in range(3):
        np.testing.assert_array_equal(truth_free.local_analysis.members[member],
                                      with_truth.local_analysis.members[member])
    assert truth_free.diagnostics['truth_available'] is False
    assert with_truth.diagnostics['truth_available'] is True
    assert truth_free.diagnostics['stages']['balanced_analysis']['state']['mean_rmse'] is None
