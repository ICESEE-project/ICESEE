"""Score melt on common reference regions, independently of each forecast mask."""
import argparse
import csv
import json
from pathlib import Path

import h5py
import numpy as np

from ICESEE.applications.icepack_model.examples.idealized_pig.pace.audit_pig_reforecast import (
    FIELDS, MELT, STEPS, YEARS, distribution, load, reference, require,
)
from ICESEE.applications.icepack_model.examples.idealized_pig.pace.score_pig_melt_experiment import metrics


def regional_melt(values, target):
    """Conditional diagnostics only. Use the entire grid for unconditional scores."""
    active = target > 0
    probability = (values > 0).mean(axis=1)
    for label, selection in [("active", active), ("inactive", ~active)]:
        if not selection.any():
            raise ValueError("Expected both melting and nonmelting reference regions")
        x, y = values[selection], target[selection]
        p = probability[selection]
        scores = metrics(x, y)
        yield dict(region=label, nodes=len(y), rmse=scores["ensemble_mean_rmse"],
                   spread=scores["rms_member_sd"], bias=scores["ensemble_mean_bias"],
                   brier=float(np.mean((p-active[selection])**2)),
                   wrong_nodes=int(np.count_nonzero(p == (label == "inactive"))),
                   **distribution(x, y))


def evaluate(project, audits):
    baseline = project / "pig82-paired48-20261217"
    truth, digest, _, _, maps = reference(baseline)
    parents = {}
    seen = set()
    index = FIELDS.index(MELT)
    with h5py.File(truth, "r") as ref:
        targets = {year: ref["true_state"][index*len(maps[MELT]):(index+1)*len(maps[MELT]),
                                           year*STEPS+1] for year in YEARS[:-1]}
    for path in audits:
        revision = path.parent.name.split("-")[2]
        with path.open() as source:
            for row in csv.DictReader(source):
                if row["field"] != MELT:
                    continue
                alg, seed, policy, year = row["filter"], int(row["seed"]), row["policy"], int(row["year"])
                key = alg, seed, policy, year
                require(key not in seen and year in targets, "Duplicate or unaligned melt score")
                seen.add(key)
                case = project / f"pig82-rf-{revision}-{seed}-{policy}"
                score = json.loads((case / "scores.json").read_text())
                run = score["runs"][alg]
                anchor = run["parent_manifest_sha256"], run["observation_sha256"]
                require(score["status"] == "passed" and score["truth_sha256"] == digest
                        and run["source_commit"].startswith(revision)
                        and (run["seed"], run["noise_policy"]) == (seed, policy)
                        and parents.setdefault((alg, seed), anchor) == anchor, "Mismatched forecasts")
                values = load(case / alg / "full", year, run["run_id"], row["manifest"])[MELT][maps[MELT]]
                parts = list(regional_melt(values, targets[year]))
                weights = [item["nodes"] for item in parts]
                for field in ("rmse", "spread", "crps", "coverage90", "width90", "bias"):
                    exponent = 2 if field in ("rmse", "spread") else 1
                    pooled = np.average([p[field]**exponent for p in parts], weights=weights)
                    require(np.isclose(pooled, float(row[field])**exponent, rtol=1e-10, atol=1e-12),
                            f"Regional {field} disagrees with full grid")
                require(sum(p["wrong_nodes"] for p in parts) == int(row["wrong_nodes"]),
                        "Unanimous melt errors disagree")
                for part in parts:
                    yield dict(seed=seed, filter=alg, policy=policy, year=year, **part)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("project", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("audits", type=Path, nargs="+")
    args = parser.parse_args()
    rows = list(evaluate(args.project.resolve(), args.audits))
    require(len(rows) == 24 * (len(args.audits) + 2), "Incomplete regional comparison")
    with args.output.open("x", newline="") as dest:
        writer = csv.DictWriter(dest, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
