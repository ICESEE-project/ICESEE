import json
import pytest
import yaml

from ICESEE.applications.icepack_model.examples.idealized_pig.pace import (
    prepare_pig_reforecast as study,
)


def test_reforecast_preflight(tmp_path, monkeypatch):
    prep = study.paired
    frozen = tmp_path / "pig82-enkf-spread125-truthfree-20261218"
    params = frozen / "enkf/full/params.yaml"
    params.parent.mkdir(parents=True)
    params.write_text(
        yaml.safe_dump(
            {
                "enkf-parameters": dict(
                    enkf_gain_formulation="prescribed_r",
                    enkf_observation_error_mode="stochastic_R",
                ),
                "modeling-parameters": {},
            }
        )
    )
    obs = frozen / "observation-values-only.h5"
    obs.write_bytes(b"surveys")
    origin = frozen / "provenance.json"
    origin.write_text(
        json.dumps(
            dict(
                physical_inputs={},
                observation_sha256=prep.digest(obs),
                configuration_sha256={"enkf": prep.digest(params)},
            )
        )
    )
    monkeypatch.setitem(prep.FROZEN, "full", prep.digest(origin))
    source = tmp_path / "src"
    for alg, (tag, variant, key) in study.PARENTS.items():
        parent = tmp_path / f"pig82-{tag}-137-{variant}"
        monkeypatch.setattr(prep, "revision", lambda _: tag.split("-")[1])
        prep.prepare(source, parent, frozen, False, study_seed=137, variant=variant)
        root = parent / alg / "full"
        prep.preflight(source, parent, alg, 16, False, root)
        path = (
            root / "output/_mode3_state_history/steps/checkpoint_00001299/manifest.json"
        )
        path.parent.mkdir(parents=True)
        path.write_text(
            json.dumps(
                dict(
                    run_id=alg,
                    metadata=dict(
                        model_time=65,
                        next_step=1300,
                        did_analysis=True,
                        analysis_events_completed=26,
                    ),
                )
            )
        )
        scores = parent / "scores-letkf.json"
        scores.write_text(
            json.dumps(
                dict(
                    runs={
                        key: dict(
                            run_id=alg,
                            observation_sha256=prep.digest(obs),
                            params_sha256=prep.digest(root / "params.yaml"),
                        )
                    },
                    results=[
                        dict(year=65, **{key: dict(manifest_sha256=prep.digest(path))})
                    ],
                )
            )
        )
        monkeypatch.setitem(study.SCORES, (alg, 137), prep.digest(scores))
    monkeypatch.setattr(prep, "revision", lambda _: "new")
    case = tmp_path / "reforecast"
    study.prepare(source, case, tmp_path, 137, "stationary")
    for alg in study.PARENTS:
        root = case / alg / "full"
        prep.preflight(source, case, alg, 16, False, root)
        opts = yaml.safe_load((root / "params.run.yaml").read_text())["enkf-parameters"]
        assert opts["pig_forecast_noise"] == "stationary"
        assert opts["analysis_spread_relaxation_factors"]["h"] == (
            0.35 if alg == "letkf" else 0.6
        )
    path.write_text("{}")
    with pytest.raises(ValueError, match="hash mismatch"):
        prep.preflight(source, case, "letkf", 16, False, root)
