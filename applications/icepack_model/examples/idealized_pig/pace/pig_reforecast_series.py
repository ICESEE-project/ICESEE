"""Trace annual error growth from the last accepted survey through year 82.

These checkpoints are for visualization. Keep the four prespecified evaluation
dates for comparisons with earlier studies. No aligned terminal melt exists.
"""
import argparse
import csv
import json
from pathlib import Path

import h5py
import numpy as np

from ICESEE.applications.icepack_model.examples.idealized_pig.pace.audit_pig_reforecast import (
    FIELDS, MELT, NODES, SCORED, STEPS, checkpoint, load, reference, replay_check, require, sha256,
)
from ICESEE.applications.icepack_model.examples.idealized_pig.pace.score_pig_melt_experiment import metrics


def annual_scores(project, audits):
    truth, digest, _, _, maps = reference(project / "pig82-paired48-20261217")
    with h5py.File(truth, "r") as ref:
        targets = {(year, field): ref["true_state"][i*NODES:(i+1)*NODES, year*STEPS + int(field == MELT)]
                   for year in range(65, 83) for i, field in enumerate(FIELDS)
                   if field in SCORED and (field != MELT or year < 82)}
    reports, comparisons = {}, {}
    for path in audits:
        revision = path.parent.name.split("-")[2]
        with path.open() as src:
            for r in csv.DictReader(src):
                key = int(r["seed"]), r["filter"], r["policy"]
                case = project / f"pig82-rf-{revision}-{key[0]}-{key[2]}"
                if key not in reports:
                    report = json.loads((case / "scores.json").read_text())
                    info = report["runs"][key[1]]
                    require(report["status"] == "passed" and report["truth_sha256"] == digest
                            and info["source_commit"].startswith(revision)
                            and (info["seed"], info["noise_policy"]) == (key[0], key[2]),
                            "Forecast comparison identity mismatch")
                    reports[key] = info
                index = key + (int(r["year"]), r["field"])
                require(index not in comparisons, "Duplicate audit record")
                comparisons[index] = r
    require(len(reports) == 4 * (len(audits)+2) and len(comparisons) == 11*len(reports), "Incomplete audit files")
    for (seed, alg, policy), info in reports.items():
        control = reports[seed, alg, "replay"]
        require(all(info[k] == control[k] for k in ("observation_sha256", "parent", "parent_manifest_sha256")),
                "Unmatched parent or observations")
        print(seed, alg, policy, flush=True)
        parent = Path(info["parent"])
        parent_id = json.loads((checkpoint(parent, 65) / "manifest.json").read_text())["run_id"]
        for year in range(65 if policy == "replay" else 66, 83):
            source = parent if year == 65 else Path(info["child"])
            run_id = parent_id if year == 65 else info["run_id"]
            manifest = sha256(checkpoint(source, year) / "manifest.json")
            if year == 65:
                require(manifest == info["parent_manifest_sha256"], "Changed last analysis")
            state = load(source, year, run_id, manifest)
            if policy == "replay" and year > 65:
                check = replay_check(state, load(parent, year, parent_id))
                require(max(check.values()) == 0, f"Replay differs at {year} by {check}")
            for field in SCORED:
                if (year, field) not in targets:
                    continue
                scores = metrics(state[field][maps[field]], targets[year, field])
                rmse = scores["ensemble_mean_rmse"]
                old = comparisons.pop((seed, alg, policy, year, field), None)
                if old is not None:
                    require(manifest == old["manifest"]
                            and np.isclose(rmse, float(old["rmse"]), rtol=1e-10, atol=1e-12),
                            "Annual scores disagree with comparison")
                yield dict(seed=seed, filter=alg, policy="analysis" if year == 65 else policy,
                           year=year, field=field, rmse=rmse, bias=scores["ensemble_mean_bias"],
                           spread=scores["rms_member_sd"], manifest=manifest)
    require(not comparisons, "Audit contains unmatched records")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("project", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("audits", type=Path, nargs="+")
    args = parser.parse_args()
    rows = list(annual_scores(args.project.resolve(), args.audits))
    require(len(rows) == 12 + 200 * (len(args.audits)+2), "Incomplete annual series")
    with args.output.open("x", newline="") as dest:
        writer = csv.DictWriter(dest, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
