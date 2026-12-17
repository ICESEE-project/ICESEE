"""Smoke checks for the isolated existing-reference PIG pilot preparer."""
import hashlib
import importlib.util
import json
from pathlib import Path

import pytest
import yaml


SCRIPT = (Path(__file__).resolve().parents[2] / "applications/icepack_model/examples/"
          "idealized_pig/pace/prepare_pig48_reference_pilot.py")
SPEC = importlib.util.spec_from_file_location("pilot_preparer", SCRIPT)
pilot_preparer = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(pilot_preparer)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def fixtures(tmp_path):
    paired, reference, physical = (tmp_path / s for s in ("paired", "reference", "physical"))
    physical.mkdir()
    (reference / "data").mkdir(parents=True)
    for name in pilot_preparer.PHYSICAL:
        (physical / name).write_text(name)
    for name in ("true_nurged_states.h5", "synthetic_obs.h5"):
        (reference / "data" / name).write_text(name)
    model = dict(num_years=.15, nt=3, timesteps_per_year=.05, save_steps=[],
                 initFile="data/init", paramsFile="data/params", meshFile="data/mesh",
                 SMBFile="data/smb")
    options = dict(freq_obs=.05, obs_start_time=.05, obs_max_time=.1,
                   sig_obs=[5], seed=1)
    (reference / "params.yaml").write_text(yaml.safe_dump({"modeling-parameters": model,
                                                          "enkf-parameters": options}))
    paths = [reference / "params.yaml", *(physical / name for name in pilot_preparer.PHYSICAL)]
    (reference / "input-hashes.txt").write_text("".join(f"{sha(p)}  {p}\n" for p in paths))
    record = {"configurations": {}}
    for algorithm in ("enkf", "letkf"):
        root = paired / algorithm / "full"
        root.mkdir(parents=True)
        full_model = dict(model, num_years=82, nt=1640, save_steps=[34])
        full_options = dict(options, Nens=48, model_nprocs=1, filter_type=algorithm,
                            basal_melt_spatial_policy="fixed_initial_depth",
                            pig_analysis_increment_policy="bounded_uniform",
                            analysis_stage_diagnostics=True, data_path="full-output")
        params = root / "params.yaml"
        params.write_text(yaml.safe_dump({"modeling-parameters": full_model,
                                          "enkf-parameters": full_options}))
        record["configurations"][algorithm] = {"sha256": sha(params)}
    (paired / "input-provenance.json").write_text(json.dumps(record))
    return paired, reference, physical


def test_prepare_preserves_full_and_controls_with_no_reference_generation(tmp_path):
    paired, reference, physical = fixtures(tmp_path)
    before = sha(paired / "letkf/full/params.yaml")
    target = tmp_path / "pilot"
    pilot_preparer.prepare(paired, reference, physical, target)
    for algorithm in ("enkf", "letkf"):
        root = target / algorithm / "full"
        cfg = yaml.safe_load((root / "params.yaml").read_text())
        opts = cfg["enkf-parameters"]
        assert cfg["modeling-parameters"]["num_years"] == .15
        assert opts["Nens"] == 48 and opts["model_nprocs"] == 1
        assert opts["basal_melt_spatial_policy"] == "evolving_depth"
        assert opts["pig_analysis_increment_policy"] == "bounded_uniform"
        assert opts["analysis_stage_diagnostics"] is True
        assert opts["generate_true_state"] is False and opts["generate_synthetic_obs"] is False
        assert opts["reference_data_path"] == str(reference / "data")
        assert (root / "idealized_pig/data").resolve() == target / "inputs"
    assert sha(paired / "letkf/full/params.yaml") == before
    assert json.loads((target / "input-provenance.json").read_text())["reference"]
    with pytest.raises(ValueError, match="overwrite"):
        pilot_preparer.prepare(paired, reference, physical, target)


def test_rejects_modified_source_input_before_creating_case(tmp_path):
    paired, reference, physical = fixtures(tmp_path)
    (physical / pilot_preparer.PHYSICAL[0]).write_text("changed")
    target = tmp_path / "pilot"
    with pytest.raises(ValueError, match="hash mismatch"):
        pilot_preparer.prepare(paired, reference, physical, target)
    assert not target.exists()


def test_pilot_validator_requires_valid_states_and_diagnostics(tmp_path, monkeypatch):
    monkeypatch.syspath_prepend(str(SCRIPT.parent))
    spec = importlib.util.spec_from_file_location("pilot_validator", SCRIPT.parent / "validate_pig48_reference_pilot.py")
    validator = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(validator)
    paired, reference, physical = fixtures(tmp_path)
    target = tmp_path / "pilot"
    pilot_preparer.prepare(paired, reference, physical, target)
    root = target / "letkf/full"
    log = root / "logs"
    log.mkdir()
    (log / "params.run.yaml").write_text((root / "params.yaml").read_text())
    (log / "stdout.log").write_text("[ICESEE_ANALYSIS] \n" * 2 + "[ICESEE] analysis_increment_control \n" * 2)
    diagdir = root / "output/_analysis_diagnostics"
    diagdir.mkdir(parents=True)
    names = ("h", "u", "v", "s", "basal_melt_field")
    stages = {stage: {name: {"nonfinite_rows": 0, "rows": 1} for name in names}
              for stage in ("forecast", "raw_analysis", "controlled_analysis", "balanced_analysis")}
    for i in range(2):
        (diagdir / f"analysis_{i:08d}.json").write_text(json.dumps(
            {"timestep": i, "number_of_members": 48, "truth_available": True, "stages": stages}))
    def fake_summary(path, members):
        step = int(path.name[-8:])
        return {"manifest": {"metadata": {"did_analysis": step < 2,
                "analysis_events_completed": min(step + 1, 2), "model_time": (step + 1)*.05}},
                "fields": {name: {"min": 30. if name == "h" else 0.} for name in names}}
    monkeypatch.setattr(validator, "summarize_checkpoint", fake_summary)
    assert validator.validate(target, "letkf", log)["status"] == "passed"
    stages["balanced_analysis"]["h"]["nonfinite_rows"] = 1
    (diagdir / "analysis_00000001.json").write_text(json.dumps(
        {"timestep": 1, "number_of_members": 48, "truth_available": True, "stages": stages}))
    with pytest.raises(ValueError, match="nonfinite"):
        validator.validate(target, "letkf", log)
