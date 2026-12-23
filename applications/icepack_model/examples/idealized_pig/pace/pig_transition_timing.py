"""Trace thickness errors at observed transitions in floating status.

Offline diagnostic using saved annual coordinates in the original mesh.
An event is the first sampled transition from nonfloating to floating
after year 66. A member may transition later, earlier, or never in this
window. A node need not stay floating. Evaluate cohort membership using
only the reference geometry, never forecast error thresholds.
"""
import argparse
import csv
from pathlib import Path

import h5py
import numpy as np

from ICESEE.applications.icepack_model.examples.idealized_pig.pace.score_pig_background import (
    FIELDS, NODES, STEPS, MELT, load, resolve_inputs, verify_case, require,
)


def first_transition(wet, years):
    if wet.dtype != bool or wet.ndim != 2 or len(wet) != len(years) or len(years) < 2:
        raise ValueError("Expected annual Boolean flotation histories")
    changed = ~wet[:-1] & wet[1:]
    return np.where(changed.any(axis=0), np.asarray(years)[1:][changed.argmax(axis=0)], -1)


def trace(project, seed):
    inputs = resolve_inputs(project)
    geo = inputs["geo"]
    years = list(range(66, 83))
    targets = {}
    with h5py.File(inputs["truth"]) as ref:
        for year in years:
            targets[year] = {k: ref["true_state"][i*NODES:(i+1)*NODES, year*STEPS+int(k == MELT)]
                             for i, k in enumerate(FIELDS) if k != MELT or year < 82}
    gaps = np.array([geo["margin"](targets[y]["s"]) for y in years])
    wet = gaps < 0
    transitions = first_transition(wet, years)
    depth = inputs["depth"]
    eligible = depth > 450.
    for y, mask in zip(years, wet):
        if y < 82:
            require(np.array_equal(mask & eligible, targets[y][MELT] > 0), "Reference flotation mismatch")
    for alg in ("enkf", "letkf"):
        root = project/f"pig82-rf-4338dbd-{seed}-trend"/alg/"full"
        info, _, _ = verify_case(root, alg, inputs["digest"], inputs["physical"],
                                 inputs["baseline"], inputs["first"])
        require(info["seed"] == seed and info["noise_policy"] == "trend", "Foreign run")
        for j, y in enumerate(years):
            fields, _, digest = load(root, y, info["run_id"], alg, inputs)
            error = fields["h"].mean(axis=1) - targets[y]["h"]
            melt = fields[MELT]
            require(np.all(melt.max(axis=0) > 0) and not (melt[~eligible] > 0).any(),
                    "Cannot infer floating fraction from melt")
            probability = (melt > 0).mean(axis=1)
            total = np.sum(error**2)
            # A fixed neighborhood across years avoids changing the sample at the peak.
            groups = {"ever_changed": (wet != wet[0]).any(axis=0),
                      "first_float_76_78": (transitions >= 76) & (transitions <= 78),
                      "never_changed": (wet == wet[0]).all(axis=0)}
            for label, mask in groups.items():
                selected = mask & eligible
                yield dict(seed=seed, arm=alg, year=y, region=label, nodes=int(mask.sum()),
                           h_rmse=float(np.sqrt(np.mean(error**2))),
                           h_mse_share=float(np.sum(error[mask]**2)/total),
                           h_bias=float(np.mean(error[mask])) if mask.any() else None,
                           eligible=int(selected.sum()), floating=int((selected & wet[j]).sum()),
                           expected_floating=float(probability[selected].sum()),
                           early_mass=float(probability[selected & ~wet[j]].sum()),
                           late_mass=float((1-probability[selected & wet[j]]).sum()), manifest=digest)
            # Log the node index for individual inspection of the dominant error.
            i = int(np.argmax(error**2))
            print(seed, alg, y, "largest", i, "h error", error[i], "share", error[i]**2/total,
                  "is floating", wet[j, i], "fraction", probability[i] if eligible[i] else None,
                  "first float", transitions[i], flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("project", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--seed", type=int, choices=(137, 211), required=True)
    args = p.parse_args()
    data = list(trace(args.project, args.seed))
    with args.output.open("x", newline="") as stream:
        w = csv.DictWriter(stream, fieldnames=data[0], lineterminator="\n")
        w.writeheader()
        w.writerows(data)
