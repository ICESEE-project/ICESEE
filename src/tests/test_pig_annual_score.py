"""Check cadence-specific metadata and the reference used by relative errors."""
import numpy as np
import pytest

from ICESEE.applications.icepack_model.examples.idealized_pig.pace import score_pig_annual as score


def test_rms_targets_and_last_melt():
    target = dict(h=np.array([3., 4.]), s=np.zeros(2), u=np.full(2, 3.), v=np.full(2, 4.))
    assert score.scales(target) == dict(h_ref_rms=np.sqrt(12.5), s_ref_rms=0., speed_ref_rms=5.)
    target[score.MELT] = np.array([0., 8.])
    assert score.scales(target)["melt_ref_rms"] == pytest.approx(np.sqrt(32))


def test_annual_manifest_refuses_biennial_digest(tmp_path, monkeypatch):
    bg = score.bg
    meta = dict(nt=1640, model_time=16, next_step=320, completed_step=319, did_analysis=True,
                analysis_events_completed=2, observation_rows=bg.NODES,
                schedule_digest=bg.schedule_digest(1640, [y*20-1 for y in bg.EVENTS]))
    manifest = dict(metadata=meta, layout_id="unknown")
    monkeypatch.setattr(bg, "validate_distributed_checkpoint", lambda *a, **kw: manifest)
    args = (tmp_path, 16, "id", "enkf", {})
    with pytest.raises(ValueError, match="Unexpected analysis or time"):
        bg.load(*args, events=score.annual.YEARS)
    meta["schedule_digest"] = bg.schedule_digest(1640, [y*20-1 for y in score.annual.YEARS])
    with pytest.raises(ValueError, match="Unexpected PIG layout"):
        bg.load(*args, events=score.annual.YEARS)
    with pytest.raises(ValueError, match="Unexpected analysis or time"):
        bg.load(*args)
