"""First-survey ablation must preserve the forecast state and parent identity."""
from types import SimpleNamespace

import numpy as np
import pytest

from ICESEE.applications.icepack_model.examples.idealized_pig import _first_survey as fs
from ICESEE.applications.icepack_model.examples.idealized_pig._melt_forcing import resolve_stop_step
from ICESEE.src.tests.test_pig_estimated_melt_routing import Field, field, load_functions


def test_delay_only_replaces_the_melt_source():
    def project(melt, mask, *args):
        np.testing.assert_array_equal(mask, [1, 1, 0])
        return None, melt.values[mask == 1].mean()
    ns = dict(np=np, Function=Field, _recompute_floating=lambda ctx, s: s.values,
              project_depth_law_melt=project,
              depth_law_melt=lambda a, mask, *args: a * mask)
    load_functions("_icepack_native.py", {"_remap_depth_law"}, ns)
    layout = SimpleNamespace(owned_size=9, local_slice={"h": slice(3), "s": slice(3, 6),
                                                         "basal_melt_field": slice(6, 9)}.get)
    state = SimpleNamespace(registry=SimpleNamespace(layout=layout), basal_melt=field([110, 110, 0]))
    prior = np.r_[[100] * 3, [1, 1, 0], [32, 32, 0]]
    args = (state, prior, SimpleNamespace(Q=(3,)), np.array([0, 1, 1]), None, None, 300, {})
    for delay, expected in [(True, 32.), (False, 110.)]:
        values, amplitude = ns["_remap_depth_law"](*args, defer=delay)
        assert amplitude == expected
        np.testing.assert_array_equal(values, [0, expected, expected])
    np.testing.assert_array_equal(prior[-3:], [32, 32, 0])


def test_identified_parent_before_first_observation(tmp_path, monkeypatch):
    path = tmp_path/"source"
    path.mkdir()
    (path/"manifest.json").write_text("test")
    opts = dict(execution_mode=3, observation_data_file="obs", pig_preanalysis_checkpoint=path,
                pig_first_melt_update="defer", pig_analysis_state_policy="diagnostic_balance",
                basal_melt_forecast="estimated_depth_law", nt=10, Nens=3, t=range(11),
                data_path=tmp_path/"new")
    meta = dict(next_step=2, completed_step=1, model_time=2, nt=10, did_analysis=False,
                analysis_events_completed=0, schedule_digest=fs.schedule_digest(10, [3, 7]))
    def validate(directory, **kw):
        assert directory == path
        assert kw == dict(number_of_members=3, expected_run_id="run", deep=True)
        return {"metadata": meta}
    monkeypatch.setattr(fs, "validate_distributed_checkpoint", validate)
    assert fs.preanalysis_parent(opts, "run", [3, 7])["start"] == 2
    for overrides in (dict(data_path=path), dict(pig_reforecast_checkpoint="other"),
                      dict(pig_first_melt_update="skip"), dict(analysis_enabled=False)):
        with pytest.raises(ValueError):
            fs.preanalysis_parent(dict(opts, **overrides), "run", [3, 7])
    for steps in ([], [1, 7], [3, 8]):
        with pytest.raises(ValueError):
            fs.preanalysis_parent(opts, "run", steps)
    meta["analysis_events_completed"] = 1
    with pytest.raises(ValueError):
        fs.preanalysis_parent(opts, "run", [3, 7])
    assert fs.survey_policy({}) is None


def test_preserve_annual_stop():
    opts = dict(nt=1640, dt=.05, checkpoint_every=20, run_stop_time=25.)
    assert resolve_stop_step(opts) == 500
    with pytest.raises(ValueError, match="scheduled"):
        resolve_stop_step(dict(opts, run_stop_time=24.95))


def test_normalized_surface_innovations_use_measurement_variance():
    from ICESEE.applications.icepack_model.examples.idealized_pig.pace.score_pig_first_survey import innovations
    x = np.array([[1., 3.], [5., 5.]])
    result = innovations(x, np.array([2., 13.]), np.array([2., 2.]))
    assert result["first_innovation_gt3"] == .5
    assert result["first_innovation_rms"] == pytest.approx(np.sqrt(8.))
    assert result["first_innovation_median_abs"] == 2.
    y = innovations(x, np.array([2.+np.sqrt(6.), 5.]), np.array([2., 2.]))
    assert y["first_innovation_rms"] == pytest.approx(np.sqrt(.5))
    with pytest.raises(ValueError):
        innovations(x, np.ones(2), np.array([1., 0.]))


def test_next_survey_measures_an_error_before_the_update():
    from ICESEE.applications.icepack_model.examples.idealized_pig.pace.verify_pig_next_survey import scores
    result = scores(np.array([10., 14.]), np.array([11., 12.]), np.array([1., 2.]))
    assert result == dict(rmse=np.sqrt(2.5), bias=.5, rms_in_sigma=1.)
    with pytest.raises(ValueError):
        scores(np.ones(2), np.array([np.nan, 2.]), np.ones(2))


@pytest.mark.parametrize("seed", [307, 401])
def test_replication_changes_only_first_survey_policy(seed):
    from pathlib import Path
    from ICESEE.applications.icepack_model.examples.idealized_pig.pace import prepare_pig_replication as rep
    base = {"enkf-parameters": {}}
    parent = rep.configuration(base, Path("case"), seed, "parent")["enkf-parameters"]
    assert parent.pop("run_stop_time") == 14.
    assert parent["base_seed"] == seed and parent["pig_background_thickness_sd_m"] == 100
    for policy in ("replay", "defer"):
        child = rep.configuration(base, Path("case"), seed, policy, Path("anchor"))["enkf-parameters"]
        assert child.pop("run_stop_time") == 19.
        assert child.pop("pig_first_melt_update") == policy
        assert child.pop("pig_preanalysis_checkpoint") == "anchor"
        assert child == parent
    with pytest.raises(ValueError):
        rep.configuration(base, Path("case"), 137, "parent")
