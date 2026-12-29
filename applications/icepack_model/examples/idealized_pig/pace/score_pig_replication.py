"""Verify the EnKF deferral on new draws under the original survey realization."""
import argparse
import csv
from pathlib import Path

import h5py
import numpy as np
import yaml

from ICESEE.applications.icepack_model.examples.idealized_pig.pace import (
    prepare_pig_replication as rep, score_pig_background as bg,
)
from ICESEE.applications.icepack_model.examples.idealized_pig.pace.audit_pig_reforecast import replay_check
from ICESEE.applications.icepack_model.examples.idealized_pig.pace.score_pig_background import (
    FIELDS, MELT, NODES, STEPS, read_json, require, sha256,
)
from ICESEE.applications.icepack_model.examples.idealized_pig.pace.verify_pig_next_survey import scores


def verify(project, seed, revision, inputs):
    checkpoint, digest, rid = None, None, None
    roots = {}
    for policy in rep.POLICIES:
        case = rep.where(project, revision, seed, policy)
        full = case/"enkf/full"
        path = case/"provenance.json"
        record = read_json(path)
        require(record["replication"] == dict(seed=seed, policy=policy, anchor=digest)
                and record["source_commit"].startswith(revision) and record["ranks"] == rep.RANKS
                and record["frozen_sha256"] == rep.paired.FROZEN["full"]
                and sha256(case/"observation-values-only.h5") == inputs["obs"]
                and not (full/"output/true_nurged_states.h5").exists(), "Replication inputs differ")
        params = full/"params.yaml"
        for name, value in record["files"].items():
            rep.paired.checked(case/name, value)
        for name, item in inputs["physical"].items():
            rep.paired.checked(full/"idealized_pig/data"/name, item["sha256"])
        require(read_json(full/"run-pin.json") == dict(source_commit=record["source_commit"],
                ranks=rep.RANKS, params_sha256=sha256(params), inputs_sha256=sha256(path))
                and yaml.safe_load(params.read_text()) == rep.configuration(
                    inputs["base"], case, seed, policy, checkpoint), "Replication pin or settings differ")
        if policy == "parent":
            checkpoint = bg.at(full, 14)
            rid = read_json(checkpoint/"manifest.json")["run_id"]
            require(":external-observations-sha256:"+inputs["obs"] in rid and ":LETKF:" not in rid
                    and not any((full/"output/_analysis_diagnostics").glob("analysis*")), "Unexpected parent")
            _, _, digest = bg.load(full, 14, rid, "enkf", inputs)
            initial, _, initial_hash = bg.load(full, 0, rid, "enkf", inputs)
        else:
            roots[policy] = full, rid+":first-survey-v1:"+policy+":"+digest
    return roots, digest, initial, initial_hash


def run(project, revision, seed):
    inputs = bg.resolve_inputs(project)
    roots, anchor, initial, initial_hash = verify(project, seed, revision, inputs)
    path = rep.where(project, revision, seed, "parent")/"observation-values-only.h5"
    with h5py.File(inputs["truth"], "r") as ref, h5py.File(path, "r") as obs:
        require(obs.attrs["R_quantity"] == "standard_deviation"
                and np.array_equal(obs["obs_t"][:], bg.EVENTS)
                and np.array_equal(obs["obs_index"][:], np.array(bg.EVENTS)*STEPS), "Wrong surveys")
        start_h = initial["h"].mean(axis=1) - ref["true_state"][:NODES, 0]
        speed = np.hypot(initial["u"], initial["v"])
        for year in range(15, 20):
            target = {k: ref["true_state"][i*NODES:(i+1)*NODES, year*STEPS+int(k == MELT)]
                      for i, k in enumerate(FIELDS)}
            for policy, (root, rid) in roots.items():
                fields, meta, digest = bg.load(root, year, rid, "enkf", inputs)
                require(meta["preanalysis_parent_sha256"] == anchor
                        and meta["melt_update_deferred"] is (policy == "defer" and year == 15),
                        "Unexpected parent or deferral")
                row = dict(seed=seed, policy=policy, year=year, anchor=anchor, initial=initial_hash,
                           initial_h_rmse=np.sqrt(np.mean(start_h**2)), initial_speed_max=speed.max(),
                           manifest=digest, truth=inputs["digest"], observations=inputs["obs"])
                row.update(bg.metrics(fields, target, inputs, year))
                if meta["did_analysis"]:
                    row.update(bg.forecast_metrics(root, year, meta, rid, target, inputs["maps"]))
                    with np.load(root/f"output/_forecast_means/forecast_{year*STEPS-1:08d}.npz") as data:
                        means = {k: data[k][inputs["maps"][k]] for k in ("s", "h", MELT)}
                    s = slice(3*NODES, 4*NODES)
                    col = bg.EVENTS.index(year)
                    survey = scores(means["s"], obs["hu_obs"][s, col], obs["R"][col, s])
                    row.update({"survey_"+k: v for k, v in survey.items()})
                    if year == 15:
                        if policy == "replay":
                            before, original = means, fields
                        else:
                            require(all(np.array_equal(before[k], v) for k, v in means.items()),
                                    "Initial forecast differs")
                            row.update({"max_delta_"+k: v for k, v in replay_check(original, fields).items()})
                yield row


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("project", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--revision", default="47b6098")
    a = p.parse_args()
    rows = [r for seed in rep.SEEDS for r in run(a.project.resolve(), a.revision, seed)]
    with a.output.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(dict.fromkeys(k for r in rows for k in r)),
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
