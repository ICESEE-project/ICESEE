"""Verify paired forecast restarts and score their parent and child states offline."""
import argparse
import csv
from pathlib import Path

import h5py
import numpy as np
import yaml

from ICESEE.applications.icepack_model.examples.idealized_pig.pace import (
    prepare_pig_paired_forecast as study, score_pig_background as bg,
)
from ICESEE.applications.icepack_model.examples.idealized_pig.pace.audit_pig_reforecast import (
    distribution, replay_check,
)
from ICESEE.applications.icepack_model.examples.idealized_pig.pace.pig_transition_node import (
    mesh_weights, spatial_error,
)
from ICESEE.applications.icepack_model.examples.idealized_pig.pace.score_pig_background import (
    FIELDS, MELT, NODES, STEPS, read_json, require, sha256,
)


def verify_child(project, case, sd, seed, arm, policy, inputs, parent, revision):
    path = case/"provenance.json"
    record = read_json(path)
    info = record["paired_forecast"]
    child = case/arm/"full"
    require(record["ranks"] == study.ranks(policy) and record["kind"] == "full"
            and record["source_commit"].startswith(revision)
            and record["frozen_sha256"] == study.paired.FROZEN["full"]
            and (info["sd"], info["seed"], info["policy"]) == (sd, seed, policy),
            "Foreign forecast")
    for name, digest in record["files"].items():
        study.paired.checked(case/name, digest)
    pin = read_json(child/"run-pin.json")
    require(pin == dict(source_commit=record["source_commit"], ranks=study.ranks(policy),
                        params_sha256=sha256(child/"params.yaml"), inputs_sha256=sha256(path)),
            "Changed child pin")
    digest = read_json(Path(study.__file__).with_name("paired_forecast_anchors.json"))[f"{sd}-{seed}-{arm}"]
    anchor = study.anchor(project, inputs["base"], sd, seed, arm, digest)
    require(anchor == info["parents"][arm] and anchor["run_id"] == parent[1]
            and bg.at(parent[0], 65) == Path(anchor["checkpoint"]), "Mismatched year-65 analysis")
    expected = study.configuration(inputs["base"], case, arm, seed, sd, anchor["checkpoint"], policy)
    require(yaml.safe_load((child/"params.yaml").read_text()) == expected
            and sha256(case/"observation-values-only.h5") == inputs["obs"]
            and not (child/"output/true_nurged_states.h5").exists()
            and not any((child/"output/_analysis_diagnostics").glob("analysis_*.json")),
            "Unexpected configuration, truth or analysis")
    for name, item in inputs["physical"].items():
        study.paired.checked(child/"idealized_pig/data"/name, item["sha256"])
    return child, f"{parent[1]}:reforecast-v1:{study.model_policy(policy)}:{digest}", digest


def summarize(fields, target, inputs, year, area, weights):
    out = bg.metrics(fields, target, inputs, year)
    for key, name in (("h", "h"), ("s", "s"), ("speed", "speed"), (MELT, "melt")):
        if key == MELT and year == 82:
            continue
        if key == "speed":
            x, y = (np.hypot(d["u"], d["v"]) for d in (fields, target))
        else:
            x, y = fields[key], target[key]
        error = x.mean(axis=1) - y
        imax = int(np.argmax(np.abs(error)))
        result = spatial_error(error, inputs["cells"], area, weights, imax)
        out[name+"_p1_rmse"] = result["p1_rmse"]
        out[name+"_peak_node"] = imax
        out[name+"_peak_error"] = error[imax]
        out[name+"_peak_share"] = result["mse_share"]
        out[name+"_peak_area_share"] = result["area_mse_share"]
        if key == "h":
            xy = inputs["geo"]["coordinates"]
            edges = inputs["geo"]["edges"]
            ring = np.setdiff1d(np.unique(edges[(edges == imax).any(axis=1)]), [imax])
            out.update(h_peak_x=xy[imax, 0], h_peak_y=xy[imax, 1],
                       h_peak_ref=y[imax], h_peak_mean=x[imax].mean(),
                       h_peak_neighbors_ref=y[ring].mean(), h_peak_neighbors_mean=x[ring].mean(),
                       h_peak_active=int((fields[MELT][imax] > 0).sum()),
                       h_peak_ref_active=int(target[MELT][imax] > 0) if year < 82 else None)
        stats = distribution(x, y)
        if key == MELT:
            out["melt_spread"] = np.sqrt(x.var(axis=1, ddof=1).mean())
            active = y > 0
            require(active.any(), "Missing positive melt support")
            out["active_nodes"] = int(active.sum())
            active_metrics = distribution(x[active], y[active])
            active_metrics.update(rmse=np.sqrt(np.mean(error[active]**2)), bias=error[active].mean(),
                                  spread=np.sqrt(x[active].var(axis=1, ddof=1).mean()))
            out.update({"active_"+k: v for k, v in active_metrics.items()})
        out.update({name+"_"+k: v for k, v in stats.items()})
    return out


def run(project, revision, sd, seed, policy, years, *, arms=study.FILTERS):
    inputs = bg.resolve_inputs(project, include_cells=True)
    area, weights = mesh_weights(inputs["geo"]["coordinates"], inputs["cells"])
    ex = "stress" if sd == 100 else "displaced"
    resumed = "8a0bf7f" if (sd, seed) == (100, 137) else None
    parents = bg.verified_cases(project, seed, ex, study.STARTS[sd], inputs, resumed)
    case = project/f"pig82-pf-{revision}-{sd}-{seed}-{policy}"
    children = {a: verify_child(project, case, sd, seed, a, policy, inputs, parents[a], revision)
                for a in arms}
    with h5py.File(inputs["truth"]) as ref:
        for year in years:
            target = {k: ref["true_state"][i*NODES:(i+1)*NODES, year*STEPS+int(k == MELT)]
                      for i, k in enumerate(FIELDS) if k != MELT or year < 82}
            for arm in arms:
                child, rid, anchor = children[arm]
                original, _, before = bg.load(parents[arm][0], year, parents[arm][1], arm, inputs)
                changed, _, after = bg.load(child, year, rid, arm, inputs)
                for name, fields, digest in (("original", original, before), (policy, changed, after)):
                    row = dict(sd=sd, seed=seed, arm=arm, policy=name, year=year, anchor=anchor,
                               manifest=digest, truth=inputs["digest"], observations=inputs["obs"])
                    row.update(summarize(fields, target, inputs, year, area, weights))
                    if name == "replay":
                        row.update({"max_delta_"+k: v for k, v in replay_check(original, changed).items()})
                    yield row
            print(sd, seed, policy, year, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("project", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--sd", type=int, choices=study.STARTS, required=True)
    p.add_argument("--seed", type=int, choices=study.bg.SEEDS, required=True)
    p.add_argument("--policy", choices=("trend", "replay", "surface_band", "bounded_surface", "bounded_long"), required=True)
    p.add_argument("--arm", choices=study.FILTERS)
    p.add_argument("--revision", default="073133c")
    p.add_argument("--years", type=int, nargs="+", choices=range(66, 83))
    args = p.parse_args()
    if args.policy in ("surface_band", "bounded_surface") and args.years is None:
        args.years = list(range(66, 71))
    data = list(run(args.project.resolve(), args.revision, args.sd, args.seed, args.policy,
                    sorted(set(args.years)) if args.years else range(66, 83),
                    arms=(args.arm,) if args.arm else study.FILTERS))
    with args.output.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(dict.fromkeys(k for r in data for k in r)),
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(data)
