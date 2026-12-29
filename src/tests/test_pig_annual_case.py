"""The only changes from the archived stress runs are surveys and trend length."""
import json

import pytest
import yaml

from ICESEE.applications.icepack_model.examples.idealized_pig.pace import prepare_pig_annual as annual
from ICESEE.applications.icepack_model.examples.idealized_pig._reference_generation import (
    observation_perturbation_streams,
)


@pytest.mark.parametrize("seed,window", [(137, 11), (211, 6)])
def test_prepare(tmp_path, monkeypatch, seed, window):
    frozen, case, source = [tmp_path / x for x in ("frozen", "annual", "source")]
    pair = annual.paired
    base = {"enkf-parameters": dict(enkf_gain_formulation="prescribed_r",
            enkf_observation_error_mode="stochastic_R", obs_start_time=15,
            obs_max_time=65, freq_obs=2, filter_type="EnKF"), "modeling-parameters": {}}
    params = frozen / "enkf/full/params.yaml"
    params.parent.mkdir(parents=True)
    params.write_text(yaml.safe_dump(base))
    obs, added = frozen / annual.OBS, tmp_path / "annual.h5"
    obs.write_bytes(b"26 surveys")
    added.write_bytes(b"51 surveys")
    provenance = frozen / "provenance.json"
    provenance.write_text(json.dumps(dict(configuration_sha256={"enkf": pair.digest(params)},
                                          physical_inputs={}, observation_sha256=pair.digest(obs))))
    monkeypatch.setitem(pair.FROZEN, "full", pair.digest(provenance))
    monkeypatch.setattr(pair, "revision", lambda src: "rev")
    monkeypatch.setattr(annual, "ANNUAL_SHA256", pair.digest(added))
    with pytest.raises(ValueError, match="hash mismatch"):
        annual.prepare(source, case, frozen, obs, seed, window)
    annual.prepare(source, case, frozen, added, seed, window)
    for arm in annual.FILTERS:
        root = case / arm / "full"
        pair.preflight(source, case, arm, 48, False, root)
        cfg = yaml.safe_load((root / "params.run.yaml").read_text())
        opts = cfg["enkf-parameters"]
        assert opts["freq_obs"] == 1 and opts["basal_melt_trend_window"] == window
        if arm == "enkf":
            ids, tag = observation_perturbation_streams(opts, 51)
            assert tag and ids[::2] == tuple(range(1, 27)) and ids[1::2] == tuple(range(27, 52))
            del opts["observation_perturbation_stream_ids"]
        opts.update(freq_obs=2, basal_melt_trend_window=6)
        assert cfg == annual.bg.configuration(base, case, arm, seed, background_sd=100)
    assert obs.read_bytes() == b"26 surveys" and (case / annual.OBS).read_bytes() == b"51 surveys"
    with pytest.raises(FileExistsError):
        annual.prepare(source, case, frozen, added, seed, window)
