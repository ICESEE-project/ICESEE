"""Protect external observations from the configuration loader's output cleanup."""
import json
import os
from pathlib import Path
import subprocess
import sys
import pytest
import yaml

from ICESEE.src.utils.reference_data import validate_immutable_input_file


def test_external_observation_must_not_live_under_cleaned_output(tmp_path):
    output = tmp_path / "run"
    with pytest.raises(ValueError, match="outside"):
        validate_immutable_input_file(output, output / "obs.h5")
    outside = tmp_path / "obs.h5"
    outside.write_bytes(b"observations")
    validate_immutable_input_file(output, outside)
    validate_immutable_input_file(output, None)


def test_missing_external_observation_file_fails_preflight(tmp_path):
    with pytest.raises(FileNotFoundError, match="not found"):
        validate_immutable_input_file(tmp_path / "run", tmp_path / "missing.h5")


def test_external_observation_symlinks_do_not_bypass_cleanup_protection(tmp_path):
    output = tmp_path / "run"
    output.mkdir()
    outside = tmp_path / "obs.h5"
    outside.write_text("observations")
    (output / "link.h5").symlink_to(outside)
    with pytest.raises(ValueError, match="outside"):
        validate_immutable_input_file(output, output / "link.h5")
    nested = output / "real.h5"
    nested.write_text("observations")
    alias = tmp_path / "outside-link.h5"
    alias.symlink_to(nested)
    with pytest.raises(ValueError, match="outside"):
        validate_immutable_input_file(output, alias)


def test_external_observation_home_expansion_cannot_bypass_cleanup(tmp_path, monkeypatch):
    monkeypatch.setenv("HOME", str(tmp_path))
    with pytest.raises(ValueError, match="outside"):
        validate_immutable_input_file(tmp_path / "run", "~/run/observations.h5")


@pytest.mark.parametrize("value", ["", "  ", 12])
def test_invalid_observation_input_paths_fail(value, tmp_path):
    with pytest.raises(ValueError, match="nonempty path"):
        validate_immutable_input_file(tmp_path / "run", value)


@pytest.mark.parametrize("source", ["yaml", "cli", "quoted_cli", "home_cli"])
def test_loader_refuses_cleanup_before_touching_observations(tmp_path, source):
    example = tmp_path / "example"
    example.mkdir()
    output = example / "run"
    output.mkdir()
    observations = output / "observations.h5"
    observations.write_bytes(b"preserve observations")
    repository = Path(__file__).resolve().parents[2]
    base = yaml.safe_load((repository / "applications/lorenz_model/examples/lorenz96/params.yaml").read_text())
    if source == "yaml":
        base["enkf-parameters"]["observation_data_file"] = str(observations)
    (example / "params.yaml").write_text(yaml.safe_dump(base))
    command = [sys.executable, "-c", "import ICESEE.config._utility_imports", f"--data_path={output}"]
    if source != "yaml":
        value = (json.dumps(str(observations)) if source == "quoted_cli" else
                 "~/run/observations.h5" if source == "home_cli" else str(observations))
        command.append(f"--observation_data_file={value}")
    environment = dict(os.environ)
    if source == "home_cli":
        environment["HOME"] = str(example)
    result = subprocess.run(command, cwd=example, env=environment,
                            capture_output=True, text=True, timeout=30)
    assert result.returncode != 0
    assert "observation_data_file must be outside" in result.stderr, result.stdout + result.stderr
    assert observations.read_bytes() == b"preserve observations"


def test_external_file_does_not_trigger_legacy_observation_path_check(tmp_path):
    example = tmp_path / "example"
    example.mkdir()
    observations = tmp_path / "observations.h5"
    observations.write_bytes(b"the application validates this later")
    repository = Path(__file__).resolve().parents[2]
    base = yaml.safe_load((repository / "applications/lorenz_model/examples/lorenz96/params.yaml").read_text())
    base["enkf-parameters"]["observations_available"] = True
    (example / "params.yaml").write_text(yaml.safe_dump(base))
    command = [sys.executable, "-c", "import ICESEE.config._utility_imports",
               f"--data_path={example / 'run'}", f"--observation_data_file={observations}"]
    result = subprocess.run(command, cwd=example, env=dict(os.environ),
                            capture_output=True, text=True, timeout=30)
    assert result.returncode == 0, result.stdout + result.stderr
