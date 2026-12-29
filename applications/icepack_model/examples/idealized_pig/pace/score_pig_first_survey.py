"""Check the first-survey experiment independently of the running models."""
import argparse
import csv
from pathlib import Path

import h5py
import numpy as np
import yaml

from ICESEE.applications.icepack_model.examples.idealized_pig.pace import (
    prepare_pig_first_survey as prep, score_pig_background as bg,
)
from ICESEE.applications.icepack_model.examples.idealized_pig.pace.audit_pig_reforecast import replay_check
from ICESEE.applications.icepack_model.examples.idealized_pig.pace.score_pig_background import (
    FIELDS, MELT, NODES, STEPS, read_json, require, sha256,
)


def innovations(fields, values, sigma):
    """Marginal diagnostics, with no assumption that the rows are independent."""
    mean = fields.mean(axis=1)
    require(values.shape == sigma.shape == mean.shape and fields.shape[1] > 1
            and (sigma > 0).all() and all(np.isfinite(x).all() for x in (fields, values, sigma)),
            "Invalid prior surface or survey")
    z = (values-mean)/np.sqrt(fields.var(axis=1, ddof=1) + sigma**2)
    return dict(first_innovation_rms=np.sqrt(np.mean(z**2)),
                first_innovation_median_abs=np.median(np.abs(z)),
                first_innovation_gt3=np.mean(np.abs(z) > 3))


def verified(project, sd, seed, policy, revision, inputs, parents):
    case = project/f"pig82-fs-{revision}-{sd}-{seed}-{policy}"
    path = case/"provenance.json"
    record = read_json(path)
    info = record["first_survey"]
    require(record["ranks"] == prep.RANKS and record["kind"] == "full"
            and record["source_commit"].startswith(revision)
            and record["frozen_sha256"] == prep.paired.FROZEN["full"]
            and (info["sd"], info["seed"], info["policy"]) == (sd, seed, policy)
            and sha256(case/"observation-values-only.h5") == inputs["obs"], "Wrong experiment")
    for name, digest in record["files"].items():
        prep.paired.checked(case/name, digest)
    source = Path(__file__).resolve().parents[5]
    for arm in prep.study.FILTERS:
        child = case/arm/"full"
        parent, rid = parents[arm]
        anchor = prep.parent(source, project, inputs["base"], sd, seed, arm)
        require(anchor == info["parents"][arm] and anchor["run_id"] == rid
                and bg.at(parent, 14) == Path(anchor["checkpoint"]), "Wrong parent")
        require(read_json(child/"run-pin.json") == dict(source_commit=record["source_commit"],
                ranks=prep.RANKS, params_sha256=sha256(child/"params.yaml"), inputs_sha256=sha256(path)),
                "Wrong child pin")
        expected = prep.configuration(inputs["base"], case, sd, seed, arm, anchor["checkpoint"], policy)
        require(yaml.safe_load((child/"params.yaml").read_text()) == expected
                and not (child/"output/true_nurged_states.h5").exists(), "Wrong settings")
        for name, item in inputs["physical"].items():
            prep.paired.checked(child/"idealized_pig/data"/name, item["sha256"])
        digest = anchor["manifest_sha256"]
        yield arm, (child, f"{rid}:first-survey-v1:{policy}:{digest}", digest)


def run(project, sd, seed, policy, revision, through):
    inputs = bg.resolve_inputs(project)
    resumed = "8a0bf7f" if (sd, seed) == (100, 137) else None
    parents = bg.verified_cases(project, seed, "stress" if sd == 100 else "displaced",
                                prep.study.STARTS[sd], inputs, resumed)
    children = dict(verified(project, sd, seed, policy, revision, inputs, parents))
    op, op_id = parents["open"]
    first, _, _ = bg.load(op, 15, op_id, "open", inputs)
    no_da = {k: v.mean(axis=1) for k, v in first.items()}
    with h5py.File(op.parent.parent/"observation-values-only.h5", "r") as obs:
        s = slice(3*NODES, 4*NODES)
        require(obs.attrs["R_quantity"] == "standard_deviation" and obs["obs_t"][0] == 15,
                "Unexpected surface survey")
        prior = innovations(first["s"], obs["hu_obs"][s, 0], obs["R"][0, s])
    del first
    with h5py.File(inputs["truth"], "r") as ref:
        for year in range(15, through+1):
            target = {k: ref["true_state"][i*NODES:(i+1)*NODES, year*STEPS+int(k == MELT)]
                      for i, k in enumerate(FIELDS)}
            for arm in prep.study.FILTERS:
                child, rid, anchor = children[arm]
                parent, pid = parents[arm]
                original, before, original_hash = bg.load(parent, year, pid, arm, inputs)
                changed, after, digest = bg.load(child, year, rid, arm, inputs)
                require(after["preanalysis_parent_sha256"] == anchor
                        and after["melt_update_deferred"] is (year == 15 and policy == "defer"),
                        "Deferral outside first survey or wrong restart")
                out = dict(sd=sd, seed=seed, arm=arm, policy=policy, year=year, anchor=anchor,
                           parent_manifest=original_hash, manifest=digest, truth=inputs["digest"],
                           observations=inputs["obs"], updates=after["analysis_events_completed"],
                           deferred=after["melt_update_deferred"])
                out.update(bg.metrics(changed, target, inputs, year))
                if after["did_analysis"]:
                    out.update(bg.forecast_metrics(child, year, after, rid, target, inputs["maps"],
                                                   no_da if year == 15 else None))
                if year == 15:
                    out.update(prior)
                if year == 15 or policy == "replay":
                    out.update({"max_delta_"+k: v for k, v in replay_check(original, changed).items()})
                print(sd, seed, arm, policy, year, out["h_rmse"], flush=True)
                yield out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("project", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--sd", type=int, choices=prep.study.STARTS, required=True)
    p.add_argument("--seed", type=int, choices=prep.study.bg.SEEDS, required=True)
    p.add_argument("--policy", choices=("defer", "replay"), required=True)
    p.add_argument("--revision", default="bad4e44")
    p.add_argument("--through", type=int)
    a = p.parse_args()
    end = 17 if a.policy == "replay" else 25
    require(a.through is None or 15 <= a.through <= end, "Outside verification period")
    rows = list(run(a.project.resolve(), a.sd, a.seed, a.policy, a.revision, a.through or end))
    with a.output.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
