"""Check recent pre-update surface departures without reading a truth trajectory."""
import argparse
import csv
from pathlib import Path

import h5py
import numpy as np

from ICESEE.applications.icepack_model.examples.idealized_pig.pace import (
    prepare_pig_paired_forecast as study, score_pig_background as bg,
)
from ICESEE.applications.icepack_model.examples.idealized_pig.pace.score_pig_background import (
    NODES, STEPS, require, read_json, sha256,
)
from ICESEE.applications.icepack_model.examples.idealized_pig.pace.verify_pig_next_survey import scores
from ICESEE.src.postprocessing.pig import surface_departure_persistence


def run(project):
    baseline = project/"pig82-paired48-20261217/enkf/full/output/_mode3_state_history"
    first = read_json(baseline/"steps/checkpoint_00000299/manifest.json")
    fingerprint = first["shards"][0]["layout_fingerprint"]
    with h5py.File(baseline/"reference_layout.h5") as layout:
        indices = layout["fields/s"][:]
        require(np.array_equal(np.sort(indices), np.arange(NODES)) and layout.attrs["run_id"] == first["run_id"]
                and layout.attrs["layout_id"] == bg.LAYOUT, "Invalid surface ordering")
    pins = read_json(Path(__file__).with_name("paired_forecast_anchors.json"))
    for sd in study.STARTS:
        for seed in study.bg.SEEDS:
            for arm in study.FILTERS:
                root = study.parent_case(project, sd, seed, arm)
                full = root/arm/"full"
                last = bg.at(full, 65)/"manifest.json"
                digest = pins[f"{sd}-{seed}-{arm}"]
                last_info = read_json(study.paired.checked(last, digest))
                rid = last_info["run_id"]
                artifact = root/"observation-values-only.h5"
                obs_hash = sha256(artifact)
                require(":external-observations-sha256:"+obs_hash in rid, "Unexpected surveys")
                dates, forecasts, surveys = [], [], []
                with h5py.File(artifact, "r") as obs:
                    require(obs.attrs["R_quantity"] == "standard_deviation"
                            and np.array_equal(obs["obs_t"][:], bg.EVENTS)
                            and np.array_equal(obs["obs_index"][:], np.array(bg.EVENTS)*STEPS), "Survey mismatch")
                    for year in bg.EVENTS[-6:]:
                        col = bg.EVENTS.index(year)
                        path = bg.at(full, year)/"manifest.json"
                        manifest = read_json(path)
                        meta = manifest["metadata"]
                        require(manifest["run_id"] == rid and meta["model_time"] == year and meta["did_analysis"]
                                and meta["analysis_events_completed"] == col+1 and meta["observation_rows"] == NODES
                                and all(s["layout_fingerprint"] == fingerprint for s in manifest["shards"]),
                                "Unmatched prior or surface ordering")
                        means = full/f"output/_forecast_means/forecast_{year*STEPS-1:08d}.npz"
                        require(sha256(means) == meta["forecast_means_sha256"], "Changed prior")
                        with np.load(means, allow_pickle=False) as data:
                            require(data["run_id"].item() == rid and data["model_time"].item() == year,
                                    "Wrong forecast")
                            x = data["s"][indices]
                        y, sigma = obs["hu_obs"][3*NODES:4*NODES, col], obs["R"][col, 3*NODES:4*NODES]
                        result = scores(x, y, sigma)
                        forecasts.append(x)
                        surveys.append(y)
                        dates.append(dict(sd=sd, seed=seed, arm=arm, year=year, manifest=sha256(path), anchor=digest,
                                          observations=obs_hash, **result))
                diagnostic = surface_departure_persistence(forecasts, surveys)
                for row in dates:
                    yield dict(**row, **diagnostic)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("project", type=Path)
    p.add_argument("output", type=Path)
    a = p.parse_args()
    rows = list(run(a.project.resolve()))
    with a.output.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
