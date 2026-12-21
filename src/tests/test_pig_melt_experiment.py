"""Exercise the paired launcher's file boundaries and live model configuration checks."""
import json

import pytest
import yaml

from ICESEE.applications.icepack_model.examples.idealized_pig._melt_forcing import configure_melt_experiment
from ICESEE.applications.icepack_model.examples.idealized_pig._reference_generation import external_observation_path
from ICESEE.applications.icepack_model.examples.idealized_pig.pace import prepare_pig_melt_experiment as prep
from ICESEE.src.parallelization.letkf_runtime import validate_letkf_config


@pytest.mark.parametrize("smoke, ranks, members", [(True, 4, 4), (False, 16, 48)])
@pytest.mark.parametrize("variant", [None, *prep.VARIANTS])
def test_pair_shares_forcing_and_rejects_modified_inputs(tmp_path, monkeypatch, smoke, ranks, members, variant):
    source, case, frozen = [tmp_path / p for p in ("src", "pair", "frozen")]
    (frozen / "inputs").mkdir(parents=True)
    (frozen / "enkf/full").mkdir(parents=True)
    observation = frozen / "observation-values-only.h5"
    observation.write_bytes(b"surface only")
    physical = frozen / "inputs/mesh"
    physical.write_bytes(b"mesh")
    prior = dict(Nens=48, filter_type="EnKF", enkf_gain_formulation="prescribed_r",
                 enkf_observation_error_mode="stochastic_R", pig_thickness_analysis="collocated_surface",
                 vec_inputs=["h", "u", "v", "s", "basal_melt_field"], observed_params=["s"],
                 pig_analysis_state_policy="diagnostic_balance", pig_allow_shared_geometry_prior=True,
                 pig_max_thickness_projection=3., basal_melt_prior_scale_bounds=[0, 2],
                 basal_melt_bounds=[0, 120], execution_mode=3)
    params = frozen / "enkf/full/params.yaml"
    params.write_text(yaml.safe_dump({"enkf-parameters": prior, "modeling-parameters": {"hThresh": 30}}))
    manifest = frozen / "provenance.json"
    manifest.write_text(json.dumps(dict(configuration_sha256={"enkf": prep.digest(params)},
                                        physical_inputs={"mesh": prep.digest(physical)},
                                        observation_sha256=prep.digest(observation))))
    monkeypatch.setitem(prep.FROZEN, "smoke" if smoke else "full", prep.digest(manifest))
    monkeypatch.setattr(prep, "revision", lambda path: "frozen-commit")
    kwargs = {} if variant is None else dict(study_seed=37, variant=variant)
    prep.prepare(source, case, frozen, smoke, **kwargs)
    prepared = {}
    for algorithm in ("enkf", "letkf"):
        root = case / algorithm / "full"
        log = root / "logs-1"
        log.mkdir()
        prep.preflight(source, case, algorithm, ranks, False, log)
        cfg = yaml.safe_load((log / "params.run.yaml").read_text())
        opts = prepared[algorithm] = {**cfg["enkf-parameters"], **cfg["modeling-parameters"]}
        assert opts["Nens"] == members
        assert external_observation_path(opts) == case / observation.name
        configure_melt_experiment(opts)
        with pytest.raises(FileExistsError):
            prep.preflight(source, case, algorithm, ranks, False, log)
    validate_letkf_config(prepared["letkf"])
    for key in prepared["enkf"]:
        if key.startswith(("basal_melt_", "process_noise_", "pig_local_")) or key == "sig_Q":
            assert prepared["enkf"][key] == prepared["letkf"][key]
    (case / "inputs/mesh").write_bytes(b"modified")
    with pytest.raises(ValueError, match="hash mismatch"):
        prep.preflight(source, case, "enkf", ranks, True, log)
    assert physical.read_bytes() == b"mesh"
