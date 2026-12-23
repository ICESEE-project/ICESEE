"""No-DA, EnKF and LETKF must start from a common displaced prior."""
import json

import numpy as np
import pytest
import yaml

from ICESEE.applications.icepack_model.examples.idealized_pig._geometry_prior import sample_thickness
from ICESEE.applications.icepack_model.examples.idealized_pig._melt_forcing import (
    initial_melt_scale, trend_settings,
)
from ICESEE.applications.icepack_model.examples.idealized_pig.pace import prepare_pig_background as study


@pytest.mark.parametrize("sd", [10, 100])
@pytest.mark.parametrize("smoke, ranks", [(True, 16), (False, 16), (False, 24)])
def test_triplet(tmp_path, monkeypatch, smoke, ranks, sd):
    frozen = tmp_path / "frozen"
    source = tmp_path / "src"
    case = tmp_path / "triplet"
    params = frozen / "enkf/full/params.yaml"
    params.parent.mkdir(parents=True)
    opts = dict(enkf_gain_formulation="prescribed_r", enkf_observation_error_mode="stochastic_R",
                filter_type="EnKF", execution_mode=3, pig_analysis_state_policy="diagnostic_balance",
                vec_inputs=["h", "u", "v", "s", "basal_melt_field"], initial_perturbation_vars=[],
                basal_melt_bounds=[0, 120], hThresh=30.)
    base = {"enkf-parameters": opts, "modeling-parameters": {}}
    params.write_text(yaml.safe_dump(base))
    obs = frozen / "observation-values-only.h5"
    obs.write_bytes(b"surface surveys")
    pair = study.paired
    provenance = frozen / "provenance.json"
    provenance.write_text(json.dumps(dict(configuration_sha256={"enkf": pair.digest(params)},
                                          physical_inputs={}, observation_sha256=pair.digest(obs))))
    monkeypatch.setitem(pair.FROZEN, "smoke" if smoke else "full", pair.digest(provenance))
    monkeypatch.setattr(pair, "revision", lambda src: "rev")
    study.prepare(source, case, frozen, 137, smoke, ranks, sd)
    initial = []
    for arm in study.ARMS:
        root = case / arm / "full"
        pair.preflight(source, case, arm, 4 if smoke else ranks, False, root)
        o = yaml.safe_load((root / "params.run.yaml").read_text())["enkf-parameters"]
        assert bool(trend_settings(o)) == o.get("analysis_enabled", True) == (arm != "open")
        assert o["basal_melt_amplitude_trend"] == 0
        assert o["Nens"] == (4 if smoke else 48)
        assert o["pig_sample_background"] and o["pig_initial_thickness_sd_m"] == 10.
        assert o.get("pig_background_thickness_sd_m", 10.) == sd
        assert o["analysis_spread_relaxation_factors"] == {"h": .6, "basal_melt_field": .6}
        assert o["sig_Q"][-1] == .05
        assert o["basal_melt_prior_scale_bounds"] == [.5, 2.5]
        initial.append([(initial_melt_scale(o, i),
                         *sample_thickness(np.array([30., 500.]), np.array([[0, 0], [500, 50]]), i, o))
                        for i in range(o["Nens"])])
    assert initial[0] == initial[1] == initial[2]
    with pytest.raises(FileExistsError):
        study.prepare(source, case, frozen, 137, smoke, ranks, sd)


def test_first_prior_must_match_unassimilated_mean(tmp_path):
    from ICESEE.applications.icepack_model.examples.idealized_pig.pace import score_pig_background as score
    work = tmp_path / "output/_forecast_means"
    work.mkdir(parents=True)
    path = work/"forecast_00000299.npz"
    fields = {k: np.array([2., 4.]) for k in ("h", "s", score.MELT)}
    np.savez(path, run_id="id", model_time=15, **fields)
    meta = {"forecast_means_sha256": score.sha256(path)}
    maps = {k: np.array([1, 0]) for k in fields}
    no_da = {k: v[::-1] for k, v in fields.items()}
    result = score.forecast_metrics(tmp_path, 15, meta, "id", fields, maps, no_da)
    assert result == {"prior_h_rmse": 2., "prior_s_rmse": 2., "prior_melt_rmse": 2.}
    with pytest.raises(ValueError, match="prior differs"):
        score.forecast_metrics(tmp_path, 15, meta, "id", fields, maps, fields)
    with pytest.raises(ValueError, match="Changed prior"):
        score.forecast_metrics(tmp_path, 15, dict(forecast_means_sha256="other"), "id", fields, maps)


def test_member_identity_detects_permutations():
    from ICESEE.applications.icepack_model.examples.idealized_pig.pace.score_pig_background import background_hash
    h = np.arange(12).reshape(3, 4)
    assert background_hash({"h": h}) != background_hash({"h": h[:, ::-1]})


def test_resume_requires_the_same_history_and_rejected_survey(tmp_path):
    from ICESEE.applications.icepack_model.examples.idealized_pig.pace import score_pig_background as score
    parent, child = [tmp_path / tag / "enkf/full" for tag in ("original", "resume")]
    for root in (parent, child):
        for year in (0, 1):
            path = score.at(root, year)
            path.mkdir(parents=True)
            (path/"manifest.json").write_text(str(year))
        (root/"run-pin.json").write_text("{}")
    rejection = parent / "output/_analysis_rejections/analysis_00000039.json"
    rejection.parent.mkdir()
    rejection.write_text(json.dumps(dict(status="rejected_uncommitted", run_id="matched", model_time=2)))
    (child.parent/"parent.json").write_text(json.dumps(dict(
        year=1, parent=str(parent.parent.parent), parent_pin={}, continuation_pin={},
        manifest=score.sha256(score.at(parent, 1)/"manifest.json"), rejection=score.sha256(rejection))))
    score.verify_continuation(parent, child, "matched", "matched")
    with pytest.raises(ValueError, match="identity"):
        score.verify_continuation(parent, child, "matched", "foreign")
    (score.at(child, 0)/"manifest.json").write_text("changed")
    with pytest.raises(ValueError, match="Different checkpoint"):
        score.verify_continuation(parent, child, "matched", "matched")
