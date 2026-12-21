"""Paired external-observation PIG sensitivities."""
import json

import pytest
import yaml

from ICESEE.applications.icepack_model.examples.idealized_pig.pace import (
    prepare_pig_melt_experiment as prepare,
    score_pig_melt_experiment as score,
)

BASE = {"enkf-parameters": dict(
    filter_type="EnKF", enkf_gain_formulation="direct", enkf_observation_error_mode="stochastic_R",
    analysis_spread_relaxation_method="rtpp", analysis_spread_relaxation=0.,
    analysis_spread_relaxation_factors={"h": .9, "basal_melt_field": .9}, seed=1, base_seed=42,
)}


@pytest.mark.parametrize("algorithm", ["enkf", "letkf"])
def test_one_change_per_arm(tmp_path, algorithm):
    def settings(*args):
        return prepare.configure(BASE, tmp_path, algorithm, False, *args)["enkf-parameters"]

    control = settings(17)
    assert settings() == dict(control, seed=1, base_seed=42)
    assert control["seed"] == control["base_seed"] == 17
    assert settings(17, "no-noise") == dict(control, sig_Q=[0.] * 5)
    assert settings(17, "no-rtpp") == dict(control, analysis_spread_relaxation_factors={})
    assert settings(17, "lower-inflation") == dict(control, inflation_factor=1.05)
    del control["basal_melt_trend_window"], control["basal_melt_trend_limit"]
    assert settings(17, "no-trend") == control
    with pytest.raises(ValueError):
        settings(None, "no-noise")


def test_study_rejects_mismatched_settings_even_with_matching_pins(tmp_path, monkeypatch):
    case, frozen = tmp_path / "pair", tmp_path / "frozen"
    (frozen / "enkf/full").mkdir(parents=True)
    parent = frozen / "enkf/full/params.yaml"
    parent.write_text(yaml.safe_dump(BASE))
    obs = frozen / "observation-values-only.h5"
    obs.write_bytes(b"observations")
    manifest = frozen / "provenance.json"
    manifest.write_text(json.dumps(dict(configuration_sha256={"enkf": prepare.digest(parent)},
                                        physical_inputs={}, observation_sha256=prepare.digest(obs))))
    monkeypatch.setitem(prepare.FROZEN, "full", prepare.digest(manifest))
    monkeypatch.setattr(prepare, "revision", lambda source: "commit")
    prepare.prepare(tmp_path / "src", case, frozen, False, study_seed=19)
    a, b = case / "letkf/full", case / "enkf/full"
    study = dict(seed=19, variant="control")

    def pin(root):
        (root / "run-pin.json").write_text(json.dumps(dict(
            source_commit="commit", ranks=16, inputs_sha256=prepare.digest(case / "provenance.json"),
            params_sha256=prepare.digest(root / "params.yaml"))))

    pin(a)
    pin(b)
    score.verify_study(a, b, study)
    with pytest.raises(ValueError, match="paired case"):
        score.verify_study(a, None, study)
    params = a / "params.yaml"
    cfg = yaml.safe_load(params.read_text())
    cfg["enkf-parameters"]["base_seed"] = 20
    params.write_text(yaml.safe_dump(cfg))
    pin(a)
    with pytest.raises(ValueError, match="parameters differ"):
        score.verify_study(a, b, study)


def test_spatial_prior_is_partition_independent_and_does_not_move_the_floor():
    import numpy as np
    from ICESEE.applications.icepack_model.examples.idealized_pig._geometry_prior import (
        geometry_prior, sample_thickness,
    )

    opts = dict(pig_initial_thickness_sd_m=5., pig_initial_correlation_length_m=20000.,
                observation_data_file="obs.h5", execution_mode=3, base_seed=12, hThresh=30.,
                pig_analysis_state_policy="diagnostic_balance", basal_melt_forecast="estimated_depth_law")
    h = np.array([30., 31., 500., 600., 700.])
    xy = np.array([[0., 0.], [1., 0.], [3., 5.], [4., 5.], [100000., 0.]])
    a = sample_thickness(h, xy, 5, opts)
    order = [3, 2, 0]
    np.testing.assert_array_equal(a[order], sample_thickness(h[order], xy[order], 5, opts))
    assert a[0] == 30 and a.min() >= 30 and abs((a[3]-a[2])-100.) < .01
    assert not np.allclose(a, sample_thickness(h, xy, 6, opts))
    assert not np.allclose(a, sample_thickness(h, xy, 5, dict(opts, base_seed=13)))
    for change in (dict(pig_allow_shared_geometry_prior=True), dict(pig_initial_thickness_sd_m=-1),
                   dict(pig_initial_correlation_length_m=np.inf), dict(execution_mode=2),
                   dict(observation_data_file=None), dict(use_member_streaming=True)):
        with pytest.raises(ValueError):
            geometry_prior(dict(opts, **change))
    assert geometry_prior({}) is None
