"""Check recent pre-update surface departures without reading a truth trajectory."""
import argparse
import csv
import hashlib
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


def floor_response(prior, forecast, observed, sigma, analysis, floor):
    """A mean at a verified lower bound implies negligible prior spread.

    Use a one-sided elevation excess above five measurement SDs as a
    descriptive screen, without assigning tail probabilities to observations.
    """
    require(prior.ndim == 1 and prior.size and forecast.shape == observed.shape == sigma.shape == prior.shape
            and analysis.ndim == 2 and analysis.shape[0] == len(prior) and analysis.shape[1] > 1
            and all(np.isfinite(a).all() for a in (prior, forecast, observed, sigma, analysis))
            and np.min(sigma) > 0 and min(np.min(prior), np.min(analysis)) >= floor,
            "Invalid floor diagnostic")
    gap = observed - forecast
    at_bound = prior == floor
    flagged = at_bound & (gap > 5*sigma)
    node = int(np.argmax(np.where(at_bound, gap, -np.inf))) if at_bound.any() else None
    total = gap @ gap
    return dict(floor_m=floor, at_bound=int(at_bound.sum()), flagged=int(flagged.sum()),
                all_still_at_bound=int(np.all(analysis[flagged] == floor, axis=1).sum()),
                share=float(gap[flagged] @ gap[flagged]/total) if total else 0.,
                max_node=node, max_gap=gap[node] if node is not None else None,
                max_analysis_h=analysis[node].mean() if node is not None else None)


def check_floor(full, year, rid, indices, h, x, y, sigma):
    path = bg.at(full, year)
    step = year*STEPS-1
    manifest = bg.validate_distributed_checkpoint(path, expected_run_id=rid, number_of_members=bg.MEMBERS)
    report = read_json(full/f"output/_analysis_diagnostics/analysis_{step:08d}.json")
    balanced = bg.check_diagnostic(report, year, rid, False)
    source = report["stages"]["forecast"]["h"]
    require(source["lower_bound"] == source["member_min"] == 30
            and source["below_lower_bound_entries"] == 0
            and report["forecast_means_sha256"] == manifest["metadata"]["forecast_means_sha256"],
            "Missing evidence for the lower bound")
    data = np.empty((NODES, bg.MEMBERS), dtype="<f8")
    for shard in manifest["shards"]:
        with h5py.File(path/shard["file"]) as f:
            require(f.attrs["run_id"] == rid, "Wrong analyzed thickness")
            for member in shard["member_ids"]:
                data[:, member] = f[f"member_{member}/h"][:]
    require([hashlib.sha256(data).hexdigest()] == balanced["h"]["owned_digests"],
            "Checkpoint differs from final analysis")
    return floor_response(h, x, y, sigma, data[indices], source["lower_bound"])


def run(project, *, floor_check=False):
    baseline = project/"pig82-paired48-20261217/enkf/full/output/_mode3_state_history"
    first = read_json(baseline/"steps/checkpoint_00000299/manifest.json")
    fingerprint = first["shards"][0]["layout_fingerprint"]
    with h5py.File(baseline/"reference_layout.h5") as layout:
        indices = layout["fields/s"][:]
        require(np.array_equal(np.sort(indices), np.arange(NODES)) and layout.attrs["run_id"] == first["run_id"]
                and np.array_equal(layout["fields/h"][:], indices) and layout.attrs["layout_id"] == bg.LAYOUT, "Invalid surface ordering")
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
                    for year in (bg.EVENTS if floor_check else bg.EVENTS[-6:]):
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
                            if floor_check:
                                h = data["h"][indices]
                        y, sigma = obs["hu_obs"][3*NODES:4*NODES, col], obs["R"][col, 3*NODES:4*NODES]
                        result = scores(x, y, sigma)
                        if floor_check:
                            result.update(check_floor(full, year, rid, indices, h, x, y, sigma))
                        forecasts.append(x)
                        surveys.append(y)
                        dates.append(dict(sd=sd, seed=seed, arm=arm, year=year, manifest=sha256(path), anchor=digest,
                                          observations=obs_hash, **result))
                diagnostic = {} if floor_check else surface_departure_persistence(forecasts, surveys)
                for row in dates:
                    yield dict(**row, **diagnostic)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("project", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--floor-check", action="store_true")
    a = p.parse_args()
    rows = list(run(a.project.resolve(), floor_check=a.floor_check))
    with a.output.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
