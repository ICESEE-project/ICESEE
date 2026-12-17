"""The PIG restart report distinguishes tolerance and zero-difference parity."""
import importlib.util
from pathlib import Path
import sys

import pytest


PACE = (Path(__file__).resolve().parents[2] /
        "applications/icepack_model/examples/idealized_pig/pace")
sys.path.insert(0, str(PACE))
spec = importlib.util.spec_from_file_location(
    "pig_store_resume_validator", PACE / "validate_letkf_store_resume.py")
validator = importlib.util.module_from_spec(spec)
spec.loader.exec_module(validator)


@pytest.mark.parametrize("difference", [0.0, 9.094947017729282e-13])
def test_restart_report_preserves_exact_and_tolerance_status(tmp_path, monkeypatch, difference):
    original, restarted = tmp_path / "original", tmp_path / "restarted"
    original.mkdir()
    restarted.mkdir()
    (original / "params.yaml").write_text(
        "enkf-parameters:\n  filter_type: LETKF\n"
        "  use_store_streaming_analysis: true\n"
        "  member_store_backend: hdf5_member_major\n")
    monkeypatch.setattr(validator, "validate_restart", lambda *_: {
        "max_abs": difference, "max_rel": difference,
        "compared_member_field_rows": 1_082_460})
    report = validator.validate(original, restarted)
    assert report["exact"] is (difference == 0)
    assert report["within_tolerance"] is True
    assert report["tolerance"] == {"rtol": 1e-10, "atol": 1e-8}
    if difference:
        with pytest.raises(ValueError, match="not exactly equal"):
            validator.validate(original, restarted, require_exact=True)
    else:
        assert validator.validate(original, restarted, require_exact=True)["exact"]


def test_restart_rejects_reader_failure_even_when_exact_not_requested(tmp_path, monkeypatch):
    (tmp_path / "params.yaml").write_text(
        "enkf-parameters:\n  filter_type: LETKF\n"
        "  use_store_streaming_analysis: true\n"
        "  member_store_backend: hdf5_member_major\n")
    def fail(*_):
        raise ValueError("restart trajectory differs")
    monkeypatch.setattr(validator, "validate_restart", fail)
    with pytest.raises(ValueError, match="trajectory differs"):
        validator.validate(tmp_path, tmp_path)
