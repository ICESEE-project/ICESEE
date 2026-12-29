"""Integrate signed thickness errors and separate compensating volume errors."""
import argparse
import csv
from itertools import product
from pathlib import Path

import h5py
import numpy as np

from ICESEE.applications.icepack_model.examples.idealized_pig.pace import (
    score_pig_paired_forecast as pf,
)


def volume_error(fields, target, weights):
    """Integrate the ensemble mean and its signed error using P1 weights."""
    h = np.asarray(fields)
    if (h.ndim != 2 or min(h.shape) < 1 or target.shape != weights.shape or target.shape != h.shape[:1]
            or not np.isfinite(h).all() or not np.isfinite(target).all()
            or not np.isfinite(weights).all() or (weights <= 0).any()):
        raise ValueError("Expected finite thickness and positive areas in one node order")
    error = h.mean(axis=1)-target
    volume = weights @ h * 1.e-9
    ref = weights @ target * 1.e-9
    lo, hi = np.quantile(volume, [.05, .95])
    return dict(reference_km3=ref, mean_km3=volume.mean(), signed_km3=(weights @ error)*1.e-9,
                nodal_abs_km3=(weights @ np.abs(error))*1.e-9, lo_km3=lo, hi_km3=hi,
                h_rmse=np.sqrt(np.mean(error**2)))


def run(project, revision, sd):
    bg = pf.bg
    inputs = bg.resolve_inputs(project, include_cells=True)
    _, weights = pf.mesh_weights(inputs["geo"]["coordinates"], inputs["cells"])
    with h5py.File(inputs["truth"]) as ref:
        for seed, arm in product(pf.study.bg.SEEDS, pf.study.FILTERS):
            parents = bg.verified_cases(project, seed, "stress" if sd == 100 else "displaced",
                                        pf.study.STARTS[sd], inputs,
                                        "8a0bf7f" if (sd, seed) == (100, 137) else None)
            case = project/f"pig82-pf-{revision}-{sd}-{seed}-bounded_long"
            child, rid, anchor = pf.verify_child(project, case, sd, seed, arm, "bounded_long",
                                                 inputs, parents[arm], revision)
            for year in range(66, 83):
                target = ref["true_state"][:bg.NODES, year*bg.STEPS]
                for policy, (root, identity) in (("original", parents[arm]), ("bounded_long", (child, rid))):
                    fields, _, digest = bg.load(root, year, identity, arm, inputs)
                    yield dict(sd=sd, seed=seed, arm=arm, policy=policy, year=year, anchor=anchor,
                               manifest=digest, truth=inputs["digest"], **volume_error(fields["h"], target, weights))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("project", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--sd", type=int, choices=pf.study.STARTS, required=True)
    parser.add_argument("--revision", default="ce8ac79")
    args = parser.parse_args()
    rows = list(run(args.project.resolve(), args.revision, args.sd))
    with args.output.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
