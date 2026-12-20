"""Offline scoring must preserve node order, uncertainties and experiment identity."""
import hashlib
import json

import h5py
import numpy as np
import pytest

from ICESEE.applications.icepack_model.examples.idealized_pig.pace import score_pig_melt_experiment as score


def test_external_surface_matches_legacy_without_exposing_other_rows(tmp_path, monkeypatch):
    monkeypatch.setattr(score, "NODES", 2)
    legacy, case = tmp_path / "legacy.h5", tmp_path / "external.h5"
    values = np.arange(260.).reshape(10, 26)
    sigma = np.full((26, 10), .1)
    with h5py.File(legacy, "w") as f:
        f["hu_obs"], f["R"] = values, sigma
    values[:6] = values[8:] = np.nan
    sigma[:, :6] = sigma[:, 8:] = np.nan
    with h5py.File(case, "w") as f:
        f["hu_obs"], f["R"] = values, sigma
        f["obs_t"], f["obs_index"] = score.EVENTS, np.array(score.EVENTS) * 20
        f.attrs.update(R_quantity="standard_deviation", observation_operator="identity_state_rows",
                       observed_fields='["s"]', observed_field_layout=json.dumps(score.FIELDS))
    score.check_observations(case, legacy)
    for key, index, bad, match in [("obs_index", 1, 341, "schedule"),
                                    ("R", (3, 6), .01, "surface R"),
                                    ("hu_obs", (4, 3), 3., "unobserved")]:
        with h5py.File(case, "r+") as f:
            previous = f[key][index]
            f[key][index] = bad
        with pytest.raises(ValueError, match=match):
            score.check_observations(case, legacy)
        with h5py.File(case, "r+") as f:
            f[key][index] = previous


def test_checkpoint_uses_reference_permutation_and_detects_changed_members(tmp_path, monkeypatch):
    monkeypatch.setattr(score, "MEMBERS", 2)
    monkeypatch.setattr(score, "NODES", 2)
    checkpoint = tmp_path / "output/_mode3_state_history/steps/checkpoint_00000299"
    checkpoint.mkdir(parents=True)
    values = np.array([[31., 33.], [40., 44.]], dtype="<f8")
    path = checkpoint / "shard_00000000.h5"
    fmt = "icesee-distributed-block-checkpoint-v2"
    with h5py.File(path, "w") as f:
        f.attrs.update(format=fmt, timestep=299, run_id="test")
        for member in (0, 1):
            for field in score.FIELDS:
                f[f"member_{member}/{field}"] = values[:, member]
    blocks = [dict(name=name, global_offset=2*i, global_size=2) for i, name in enumerate(score.FIELDS)]
    shard = dict(file=path.name, member_ids=[0, 1], layout_fingerprint="mesh",
                 blocks=[dict(b, owned_start=0, owned_stop=2) for b in blocks])
    meta = dict(model_time=15, nt=1640, completed_step=299, next_step=300, did_analysis=True,
                schedule_digest=score.SCHEDULE, observation_rows=2, analysis_events_completed=1)
    manifest = dict(complete=True, timestep=299, run_id="test", format=fmt, number_of_members=2,
                    blocks=blocks, global_size=10, shards=[shard], metadata=meta, layout_id=score.LAYOUT)
    (checkpoint / "manifest.json").write_text(json.dumps(manifest))
    diag = tmp_path / "output/_analysis_diagnostics/analysis_00000299.json"
    diag.parent.mkdir()
    item = dict(rows=2, member_min=31., member_max=44., nonfinite_rows=0, rms_member_sd=np.sqrt(5),
                mean_rmse=None, owned_digests=[hashlib.sha256(values).hexdigest()])
    record = dict(run_id="test", number_of_members=2, truth_available=False, timestep=299,
                  model_time=15, stages={s: dict.fromkeys(score.FIELDS, item) for s in score.STAGES})
    diag.write_text(json.dumps(record))
    maps = dict.fromkeys(score.SCORED, np.array([1, 0]))
    truth = dict.fromkeys(score.SCORED, np.array([39., 32.]))
    args = (tmp_path, 15, "test", False, "mesh", maps, truth)
    result = score.score_checkpoint(*args)["fields"]["h"]
    assert result["ensemble_mean_rmse"] == pytest.approx(np.sqrt(4.5))
    assert result["ensemble_mean_bias"] == pytest.approx(1.5)
    assert result["rms_member_sd"] == pytest.approx(np.sqrt(5.))
    with pytest.raises(ValueError, match="identity"):
        score.check_diagnostic(dict(record, truth_available=True), 15, "test", False)
    with h5py.File(path, "r+") as f:
        f["member_0/h"][0] += 1.
    with pytest.raises(ValueError, match="checkpoint disagrees"):
        score.score_checkpoint(*args)
