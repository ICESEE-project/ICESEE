import h5py
import numpy as np
import pytest
from ICESEE.src.utils.observation_coverage import (
    active_plan,
    explicit_schedule,
    field_mask,
    validate_artifact,
    write_artifact_metadata,
)
from ICESEE.src.utils.utils import UtilsFunctions


def options(**extra):
    result = dict(
        nd=6,
        vec_inputs=["h", "s"],
        total_state_param_vars=2,
        default_run=True,
        even_distribution=True,
        subcomm=None,
        observed_vars=["s"],
        observed_params=[],
        all_observed=["s"],
        t=np.arange(7.0) / 2,
        obs_t=[1.0, 2.0, 3.0],
        obs_index=[2, 4, 6],
        number_obs_instants=3,
        freq_obs=1.0,
        obs_start_time=1.0,
        obs_max_time=3.0,
        sig_obs=[1.0, 2.0],
        base_seed=42,
    )
    result.update(extra)
    return result


def test_irregular_windows_and_dt():
    grid = np.arange(1641) * 0.05
    config = {
        "observation_time_windows": [
            {"start": 5, "stop": 30, "step": 5},
            {"start": 51, "stop": 82, "step": 1},
        ]
    }
    times, columns, count = UtilsFunctions(config).generate_observation_schedule(t=grid)
    expected = np.r_[np.arange(5, 31, 5), np.arange(51, 83)]
    np.testing.assert_allclose(times, expected)
    np.testing.assert_array_equal(columns, expected * 20)
    assert count == 38


@pytest.mark.parametrize("times", [[0], [0.11], [1, 1], [2, 1], [np.nan], [[1]]])
def test_invalid_explicit_schedule_fails_instead_of_silently_removing_observations(
    times,
):
    with pytest.raises(ValueError):
        UtilsFunctions({"observation_times": times}).generate_observation_schedule(
            t=np.arange(21) * 0.1
        )


def test_empty_schedule_and_conflicting_modes():
    assert explicit_schedule({"observation_times": []}, [0, 1])[2] == 0
    with pytest.raises(ValueError):
        explicit_schedule(
            {"observation_times": [], "observation_time_windows": []}, [0, 1]
        )


def test_dense_and_index_operator_agree_with_time_masks_and_nans():
    config = options(
        observation_selection={"s": {"indices": [0, 2]}},
        observation_selection_by_time=[
            {"time": 2.0, "fields": {"s": {"indices": [1]}}}
        ],
    )
    data = np.zeros((6, 3))
    data[5, 0] = np.nan
    config.update(hu_obs_loaded=data, km=0, k=1)
    utils = UtilsFunctions(config)
    np.testing.assert_array_equal(utils.JObs_indices(6), [3])
    np.testing.assert_array_equal(np.flatnonzero(utils.JObs_fun(6).sum(axis=0)), [3])
    config["km"] = 1
    np.testing.assert_array_equal(utils.JObs_indices(6), [4])
    config.pop("km")
    config["obs_model_to_col"] = {2: 0, 4: 1, 6: 2}
    config["k"] = 3
    np.testing.assert_array_equal(utils.JObs_indices(6), [4])


def test_coordinate_mapping_requires_tolerance_and_rejects_ambiguous_nodes():
    config = options(
        observation_selection={"s": {"coordinates": [[2.02, 0]], "tolerance": 0.05}}
    )
    points = np.array([[0, 0], [1, 0], [2, 0]])
    np.testing.assert_array_equal(
        field_mask("s", 3, config, column=0, coordinates=points), [False, False, True]
    )
    config["observation_selection"]["s"]["coordinates"] = [[1.5, 0]]
    with pytest.raises(ValueError, match="ambiguous"):
        field_mask("s", 3, config, column=0, coordinates=points)
    config["observation_selection"]["s"]["coordinates"] = [[3, 0]]
    with pytest.raises(ValueError, match="tolerance"):
        field_mask("s", 3, config, column=0, coordinates=points)


def test_active_plan_keeps_real_zero_and_empty_events_and_local_order():
    config = options(
        enkf_observation_error_mode="stochastic_R", error_R=np.ones((3, 6))
    )
    data = np.full((6, 3), np.nan)
    data[[3, 5], 0] = [0, 4]
    data[[4, 5], 2] = [6, 7]
    plan = active_plan([3, 4, 5], data, config)
    np.testing.assert_array_equal(plan.active_columns, [0, 2])
    positions, keep, offsets = plan.local_selection(0, [1, 2])
    np.testing.assert_array_equal(positions, [0, 2])
    np.testing.assert_array_equal(keep, [False, True])
    np.testing.assert_array_equal(offsets, [1])
    config["error_R"][0, 5] = np.nan
    with pytest.raises(ValueError, match="standard deviations"):
        active_plan([3, 4, 5], data, config)


def test_generated_masks_preserve_default_rng_and_missing_error_rows():
    original = options(statevec_true=np.arange(42.0).reshape(6, 7))
    dense = UtilsFunctions(original)._create_synthetic_observations()[0]
    masked = options(
        statevec_true=original["statevec_true"],
        observation_selection={"s": {"indices": [0, 2]}},
        observation_selection_by_time=[{"time": 2.0, "fields": {"s": {"indices": []}}}],
    )
    data, error, _, config = UtilsFunctions(masked)._create_synthetic_observations()
    np.testing.assert_array_equal(data[[3, 5], 0], dense[[3, 5], 0])
    assert np.isnan(data[3:, 1]).all()
    assert np.isnan(error[1, 3:]).all()
    assert np.isnan(data[4, :]).all()
    with h5py.File(
        "coverage-test.h5", "w", driver="core", backing_store=False
    ) as handle:
        write_artifact_metadata(handle, config)
        validate_artifact(handle, config, [2, 4, 6])
        with pytest.raises(ValueError, match="coverage"):
            validate_artifact(handle, original, [2, 4, 6])
        with pytest.raises(ValueError, match="times"):
            validate_artifact(handle, config, [1, 4, 6])


def test_compact_generation_and_dense_analysis_use_identical_available_rows(tmp_path):
    from mpi4py import MPI
    from ICESEE.src.parallelization.EnKF_parallel_io import EnKF_fully_parallel_IO
    from ICESEE.src.utils.observation_coverage import (
        prepare_availability,
        artifact_active_mask,
    )
    from ICESEE.src.parallelization._mpi_analysis_functions import EnKF_X5

    config = options(
        observation_times=[1.0, 2.0, 3.0],
        observation_selection={"s": {"indices": [0, 2]}},
        observation_selection_by_time=[{"time": 2.0, "fields": {"s": {"indices": []}}}],
        enkf_observation_error_mode="stochastic_R",
        enkf_gain_formulation="prescribed_r",
        Nens=4,
        num_state_vars=2,
        comm_world=MPI.COMM_SELF,
        k=1,
        km=0,
    )
    truth = np.arange(42.0).reshape(6, 7)
    with h5py.File(tmp_path / "true_nurged_states.h5", "w") as handle:
        handle["true_state"] = truth
    dense, error, _, dense_options = UtilsFunctions(
        dict(config, statevec_true=truth)
    )._create_synthetic_observations()
    io = EnKF_fully_parallel_IO.__new__(EnKF_fully_parallel_IO)
    io.nd = 6
    io.nt = 7
    io.nens = 4
    io.mpi_comm = MPI.COMM_SELF
    io.base_path = str(tmp_path)
    io.icesee_kwargs = dict(config)
    io._create_synthetic_observations(**dict(config))
    path = tmp_path / "synthetic_obs.h5"
    np.testing.assert_array_equal(
        prepare_availability(config, path), [True, False, True]
    )
    with h5py.File(path, "r+") as handle:
        rows = handle["obs_indices"][:]
        for column in range(3):
            active = artifact_active_mask(handle, rows, column, config)
            np.testing.assert_array_equal(
                rows[active], np.flatnonzero(np.isfinite(dense[:, column]))
            )
            np.testing.assert_array_equal(
                handle["hu_obs_compact"][:, column][active], dense[rows[active], column]
            )
        handle["hu_obs"] = dense
        handle["R"] = error
    np.testing.assert_array_equal(
        prepare_availability(config, path), [True, False, True]
    )
    ensemble = np.arange(24.0).reshape(6, 4) + np.random.default_rng(32).normal(
        size=(6, 4)
    )
    settings = dict(config, error_R=error)
    transform, _ = EnKF_X5(0, ensemble, 4, dense, settings, UtilsFunctions)
    explicit = dense.copy()
    explicit[4, 0] = 1e20
    transform2, _ = EnKF_X5(
        0, ensemble, 4, explicit, dict(config, error_R=error), UtilsFunctions
    )
    np.testing.assert_array_equal(transform, transform2)


def test_readonly_regeneration_and_inventory_preserve_inputs(tmp_path):
    import yaml
    from scripts.data_management.regenerate_observations import regenerate
    from scripts.data_management.run_inventory import inventory

    config = {
        "modeling-parameters": {"num_years": 3.0, "timesteps_per_year": 0.5, "nt": 6},
        "enkf-parameters": {
            key: value
            for key, value in options().items()
            if key not in {"t", "obs_t", "obs_index", "nd", "subcomm"}
        },
    }
    params = tmp_path / "old.yaml"
    params.write_text(yaml.safe_dump(config))
    truth = tmp_path / "truth.h5"
    with h5py.File(truth, "w") as handle:
        handle["true_state"] = np.arange(42.0).reshape(6, 7)
    before = truth.read_bytes()
    config["enkf-parameters"]["observation_times"] = [1.0, 3.0]
    new = tmp_path / "new.yaml"
    new.write_text(yaml.safe_dump(config))
    output = tmp_path / "runs" / "new-reference"
    regenerate(new, params, truth, output)
    assert truth.read_bytes() == before
    with h5py.File(output / "synthetic_obs.h5", "r") as handle:
        np.testing.assert_array_equal(handle["obs_index"][:], [2, 6])
        assert handle["hu_obs"].shape == (6, 2)
    with pytest.raises(FileExistsError):
        regenerate(new, params, truth, output)
    run = tmp_path / "runs" / "assimilation"
    run.mkdir()
    (run / "truth.h5").symlink_to(output / "true_nurged_states.h5")
    (run / "params.yaml").write_text("reference_data_path: " + str(output))
    (run / "exit-status").write_text("1\n")
    contents = sorted(str(p) for p in tmp_path.rglob("*"))
    report = inventory(tmp_path / "runs")
    assert contents == sorted(str(p) for p in tmp_path.rglob("*"))
    reference = next(item for item in report["runs"] if item["path"] == str(output))
    assert reference["referenced_by"] == ["assimilation"]
    assert "retain" in reference["classification"]


def test_heterogeneous_fields_preserve_global_order_and_validate_empty_schedule():
    from ICESEE.src.utils.observation_coverage import filter_state_rows

    config = dict(
        nd=5,
        vec_inputs=["h", "s"],
        var_nd={"h": 2, "s": 3},
        observation_selection={"s": {"indices": [1, 2]}},
    )
    np.testing.assert_array_equal(
        filter_state_rows([4, 0, 3, 1, 2], config), [4, 0, 3, 1]
    )
    with pytest.raises(ValueError, match="schedule"):
        field_mask(
            "s",
            3,
            options(
                obs_t=[],
                observation_selection_by_time=[
                    {"time": 2.0, "fields": {"s": {"indices": []}}}
                ],
            ),
        )


def test_missing_artifact_error_is_broadcast_to_peers(tmp_path):
    from ICESEE.src.parallelization._mpi_generate_synthetic_observations import (
        synchronize_observation_schedule,
    )
    from ICESEE.src.utils.observation_coverage import prepare_availability

    class Comm:
        def __init__(self, rank=0, payload=None):
            self.rank = rank
            self.payload = payload

        def Get_rank(self):
            return self.rank

        def bcast(self, payload, root=0):
            if self.rank == 0:
                self.payload = payload
            return self.payload

    comm = Comm()
    with pytest.raises(ValueError, match="synchronization failed"):
        synchronize_observation_schedule(
            {"comm_world": comm}, str(tmp_path / "missing.h5")
        )
    with pytest.raises(ValueError, match="synchronization failed"):
        synchronize_observation_schedule(
            {"comm_world": Comm(1, comm.payload)}, str(tmp_path / "missing.h5")
        )
    with pytest.raises(ValueError, match="coverage validation failed"):
        prepare_availability(dict(options(), comm_world=comm), tmp_path / "missing.h5")
    with pytest.raises(ValueError, match="coverage validation failed"):
        prepare_availability(
            dict(options(), comm_world=Comm(1, comm.payload)), tmp_path / "missing.h5"
        )


def test_coverage_identity_is_restart_science_and_idempotent():
    from ICESEE.src.utils.observation_coverage import bind_experiment_identity

    legacy = dict(scientific_experiment_id="same-physics")
    bind_experiment_identity(legacy)
    assert legacy["scientific_experiment_id"] == "same-physics"
    first = dict(legacy, observation_times=[1, 2])
    bind_experiment_identity(first)
    original = first["scientific_experiment_id"]
    bind_experiment_identity(first)
    assert first["scientific_experiment_id"] == original
    changed = dict(legacy, observation_times=[1, 3])
    bind_experiment_identity(changed)
    assert changed["scientific_experiment_id"] != original


def test_serial_artifact_preserves_grounded_bed_snapshot_metadata(tmp_path):
    from ICESEE.src.EnKF._generate_synthetic_observations import (
        generate_synthetic_observations,
    )
    from ICESEE.src.utils.observation_coverage import prepare_availability

    truth = tmp_path / "true.h5"
    output = tmp_path / "synthetic_obs.h5"
    values = np.zeros((6, 3))
    values[:3] = 10
    with h5py.File(truth, "w") as handle:
        handle["true_state"] = values
    config = options(
        vec_inputs=["h", "bed"],
        observed_vars=["bed"],
        all_observed=["bed"],
        t=np.arange(3.0),
        obs_index=[1, 2],
        obs_t=[1, 2],
        number_obs_instants=2,
        Nens=2,
        observation_times=[1, 2],
        bed_obs_snapshot=[1],
        true_nurged_file=str(truth),
        synthetic_obs_file=str(output),
    )
    generated = generate_synthetic_observations(**config)
    np.testing.assert_array_equal(
        prepare_availability(generated, output), [True, False]
    )


def test_disjoint_sensor_footprints_follow_field_coordinates_and_observation_times():
    from ICESEE.src.utils.observation_coverage import filter_state_rows

    config = options(
        nd=5, vec_inputs=["s", "u"], observed_vars=["s", "u"],
        var_nd={"s": 3, "u": 2}, obs_t=[5.0, 51.0],
        observation_selection={
            "u": {"indices": []},
            "s": {"coordinates": [[11.0, 0.0]], "tolerance": 1.0},
        },
        observation_selection_by_time=[{
            "time": 51.0, "fields": {
                "s": {"indices": []},
                "u": {"coordinates": [[0.0, 1.0]], "tolerance": 0.0},
            },
        }],
    )
    coordinates = {"s": [[0, 0], [10, 0], [20, 0]], "u": [[0, 0], [0, 1]]}
    for column, expected in ((0, [1]), (1, [4]), (None, [4, 1])):
        actual = filter_state_rows([4, 3, 2, 1, 0], config, column=column, coordinates=coordinates)
        np.testing.assert_array_equal(actual, expected)


def test_disjoint_overrides_can_define_the_entire_surface_footprint():
    config = options(
        obs_t=[1.0, 2.0],
        observation_selection_by_time=[
            {"time": 1.0, "fields": {"s": {"indices": [1]}}},
            {"time": 2.0, "fields": {"s": {"indices": []}}},
        ],
    )
    np.testing.assert_array_equal(field_mask("s", 3, config), [False, True, False])


def test_two_coverage_overrides_cannot_target_the_same_grid_event():
    config = options(observation_selection_by_time=[
        {"time": 2.0, "fields": {"s": {"indices": [0]}}},
        {"time": 2.0 + 1e-12, "fields": {"s": {"indices": [2]}}},
    ])
    with pytest.raises(ValueError, match="one event"):
        field_mask("s", 3, config, column=1)


def test_selector_rejects_a_field_that_will_never_be_observed():
    with pytest.raises(ValueError, match="observed field"):
        field_mask("s", 3, options(observation_selection={"h": {"indices": [0]}}))


def test_cached_coverage_checks_physical_times_and_selected_variables():
    config = options(ind_m=[2, 4, 6], observation_times=[1, 2, 3])
    with h5py.File("coverage-test.h5", "w", driver="core", backing_store=False) as f:
        write_artifact_metadata(f, config)
        with pytest.raises(ValueError, match="physical observation times"):
            validate_artifact(f, dict(config, obs_t=[2, 4, 6]), config["ind_m"])
        with pytest.raises(ValueError, match="another coverage configuration"):
            validate_artifact(f, dict(config, observed_vars=["s", "h"]), config["ind_m"])


def test_new_artifacts_bind_effective_sigma_seed_and_resolved_coordinate_rows():
    config = options(ind_m=[2, 4, 6], mesh_coords=[[0, 0], [10, 0], [20, 0]],
                     observation_selection={"s": {"coordinates": [[10, 0]], "tolerance": 2}})
    with h5py.File("coverage-test.h5", "w", driver="core", backing_store=False) as f:
        write_artifact_metadata(f, config)
        # Coordinate metadata follows node identity even when decimal coordinates vary.
        validate_artifact(f, dict(config, mesh_coords=[[0, 0], [11, 0], [20, 0]],
                                  synthetic_observation_seed=42 + 2000003), config["ind_m"])
        for change, message in [
            ({"mesh_coords": [[10, 0], [0, 0], [20, 0]]}, "different nodes"),
            ({"sig_obs": [1.0, 0.8]}, "standard deviations"),
            ({"synthetic_observation_seed": 99}, "seed differs"),
        ]:
            with pytest.raises(ValueError, match=message):
                validate_artifact(f, dict(config, **change), config["ind_m"])


def test_unmarked_legacy_observations_still_work_for_legacy_schedule():
    config = options()
    with h5py.File("coverage-test.h5", "w", driver="core", backing_store=False) as f:
        f["ind_m"] = config["obs_index"]
        validate_artifact(f, config, config["obs_index"])


def test_mpi_schedule_validates_against_finalized_model_grid(tmp_path):
    from mpi4py import MPI
    from ICESEE.src.parallelization._mpi_generate_synthetic_observations import synchronize_observation_schedule

    path = tmp_path / "observations.h5"
    with h5py.File(path, "w") as f:
        f["obs_index"] = [2, 4]
        f["obs_t"] = [1., 2.]
    options = dict(t=np.arange(5) * .5, obs_start_time=1., obs_max_time=2., freq_obs=1.,
                   obs_index=[1, 2], comm_world=MPI.COMM_SELF)
    actual = synchronize_observation_schedule(dict(options), path)
    np.testing.assert_array_equal(actual["obs_index"], [2, 4])
    with pytest.raises(ValueError, match="Cached observation times differ"):
        synchronize_observation_schedule(dict(options, freq_obs=2.), path)
