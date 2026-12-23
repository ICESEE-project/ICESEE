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


@pytest.mark.parametrize("smoke", [True, False])
def test_triplet(tmp_path, monkeypatch, smoke):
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
    study.prepare(source, case, frozen, 137, smoke)
    initial = []
    for arm in study.ARMS:
        root = case / arm / "full"
        pair.preflight(source, case, arm, 4 if smoke else 24, False, root)
        o = yaml.safe_load((root / "params.run.yaml").read_text())["enkf-parameters"]
        assert bool(trend_settings(o)) == o.get("analysis_enabled", True) == (arm != "open")
        assert o["basal_melt_amplitude_trend"] == 0
        assert o["Nens"] == (4 if smoke else 48)
        assert o["pig_sample_background"] and o["pig_initial_thickness_sd_m"] == 10.
        assert o["analysis_spread_relaxation_factors"] == {"h": .6, "basal_melt_field": .6}
        assert o["sig_Q"][-1] == .05
        assert o["basal_melt_prior_scale_bounds"] == [.5, 2.5]
        initial.append([(initial_melt_scale(o, i),
                         *sample_thickness(np.array([30., 500.]), np.array([[0, 0], [500, 50]]), i, o))
                        for i in range(o["Nens"])])
    assert initial[0] == initial[1] == initial[2]
    with pytest.raises(FileExistsError):
        study.prepare(source, case, frozen, 137, smoke)
