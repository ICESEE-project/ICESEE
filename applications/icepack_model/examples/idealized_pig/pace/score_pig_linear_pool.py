"""Postprocess paired forecasts as a fixed mixture of predictive distributions."""
import argparse
import csv
from pathlib import Path

import h5py
import numpy as np

from ICESEE.applications.icepack_model.examples.idealized_pig.pace import (
    score_pig_paired_forecast as pf, score_pig_background as bg,
)


def pool(original, trend):
    """Equal weights on two complete, dependent sets of member trajectories."""
    if not original or set(original) != set(trend):
        raise ValueError("Both policies must supply the same variables")
    pooled = {}
    for key, x in original.items():
        y = trend[key]
        if x.shape != y.shape or x.ndim != 2 or x.shape[1] < 2:
            raise ValueError("Matched node and member counts required")
        pooled[key] = np.concatenate([x, y], axis=1)
    return pooled


def run(project, revision, sd, seed):
    inputs = bg.resolve_inputs(project, include_cells=True)
    area, weights = pf.mesh_weights(inputs["geo"]["coordinates"], inputs["cells"])
    resumed = "8a0bf7f" if (sd, seed) == (100, 137) else None
    parents = bg.verified_cases(project, seed, "stress" if sd == 100 else "displaced",
                                pf.study.STARTS[sd], inputs, resumed)
    case = project/f"pig82-pf-{revision}-{sd}-{seed}-trend"
    children = {a: pf.verify_child(project, case, sd, seed, a, "trend", inputs, parents[a], revision)
                for a in pf.study.FILTERS}
    with h5py.File(inputs["truth"]) as ref:
        for year in range(66, 83):
            target = {k: ref["true_state"][i*bg.NODES:(i+1)*bg.NODES, year*bg.STEPS+int(k == bg.MELT)]
                      for i, k in enumerate(bg.FIELDS) if k != bg.MELT or year < 82}
            for arm in pf.study.FILTERS:
                child, rid, anchor = children[arm]
                before, _, original = bg.load(parents[arm][0], year, parents[arm][1], arm, inputs)
                after, _, trend = bg.load(child, year, rid, arm, inputs)
                row = dict(sd=sd, seed=seed, arm=arm, policy="mixture", year=year, anchor=anchor,
                           original=original, trend=trend, truth=inputs["digest"], observations=inputs["obs"])
                row.update(pf.summarize(pool(before, after), target, inputs, year, area, weights))
                yield row


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("project", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--sd", type=int, choices=pf.study.STARTS, required=True)
    p.add_argument("--seed", type=int, choices=pf.study.bg.SEEDS, required=True)
    p.add_argument("--revision", default="073133c")
    a = p.parse_args()
    rows = list(run(a.project.resolve(), a.revision, a.sd, a.seed))
    with a.output.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
