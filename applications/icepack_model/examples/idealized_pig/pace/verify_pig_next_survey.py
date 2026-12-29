"""Score pre-update elevation against the arriving survey without reading a truth file."""
import argparse
import csv
from pathlib import Path

import h5py
import numpy as np

from ICESEE.applications.icepack_model.examples.idealized_pig.pace import (
    prepare_pig_first_survey as prep, score_pig_background as bg,
)
from ICESEE.applications.icepack_model.examples.idealized_pig.pace.score_pig_background import (
    NODES, STEPS, require, read_json, sha256,
)


def scores(mean, obs, sigma):
    require(mean.shape == obs.shape == sigma.shape and (sigma > 0).all()
            and all(np.isfinite(x).all() for x in (mean, obs, sigma)), "Invalid survey")
    residual = mean - obs
    return dict(rmse=float(np.sqrt(np.mean(residual**2))), bias=float(residual.mean()),
                rms_in_sigma=float(np.sqrt(np.mean((residual/sigma)**2))))


def evaluate(project, sd, seed, revision):
    case = project/f"pig82-fs-{revision}-{sd}-{seed}-defer"
    provenance = read_json(case/"provenance.json")
    info = provenance["first_survey"]
    require((sd, seed, "defer") == (info["sd"], info["seed"], info["policy"])
            and provenance["source_commit"].startswith(revision), "Unexpected treatment")
    path = case/"observation-values-only.h5"
    digest = sha256(path)
    require(digest == provenance["files"][path.name], "Changed survey file")
    baseline = project/"pig82-paired48-20261217/enkf/full/output/_mode3_state_history"
    with h5py.File(baseline/"reference_layout.h5") as layout:
        indices = layout["fields/s"][:]
    require(np.array_equal(np.sort(indices), np.arange(NODES)), "Invalid surface permutation")
    fingerprint = read_json(baseline/"initial_condition/checkpoint_00000000/manifest.json")["shards"][0]["layout_fingerprint"]
    with h5py.File(path, "r") as obs:
        require(obs.attrs["R_quantity"] == "standard_deviation" and np.array_equal(obs["obs_t"][:], bg.EVENTS)
                and np.array_equal(obs["obs_index"][:], np.array(bg.EVENTS)*STEPS), "Survey mismatch")
        for column, year in enumerate(range(15, 26, 2)):
            s = slice(3*NODES, 4*NODES)
            y, sig = obs["hu_obs"][s, column], obs["R"][column, s]
            for arm in prep.study.FILTERS:
                anchor = info["parents"][arm]
                row = dict(sd=sd, seed=seed, year=year, arm=arm, observations=digest)
                for name, root in (("original", prep.study.parent_case(project, sd, seed, arm)),
                                   ("defer", case)):
                    full = root/arm/"full"
                    folder = bg.at(full, year)
                    manifest = read_json(folder/"manifest.json")
                    meta = manifest["metadata"]
                    expected = anchor["run_id"]
                    if name == "defer":
                        expected += ":first-survey-v1:defer:" + anchor["manifest_sha256"]
                    require(manifest["run_id"] == expected and ":external-observations-sha256:"+digest in expected
                            and all(p["layout_fingerprint"] == fingerprint for p in manifest["shards"])
                            and meta["did_analysis"] and meta["analysis_events_completed"] == column+1
                            and meta["model_time"] == year and meta["observation_rows"] == NODES,
                            "Forecast and survey disagree")
                    means = full/f"output/_forecast_means/forecast_{year*STEPS-1:08d}.npz"
                    require(sha256(means) == meta["forecast_means_sha256"], "Changed forecast")
                    with np.load(means, allow_pickle=False) as data:
                        require(data["run_id"].item() == expected and data["model_time"].item() == year,
                                "Unexpected pre-update file")
                        result = scores(data["s"][indices], y, sig)
                    row[name+"_manifest"] = sha256(folder/"manifest.json")
                    row.update({name+"_"+key: value for key, value in result.items()})
                yield row


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("project", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--revision", default="bad4e44")
    a = p.parse_args()
    rows = [row for sd in prep.study.STARTS for seed in prep.study.bg.SEEDS
            for row in evaluate(a.project.resolve(), sd, seed, a.revision)]
    with a.output.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
