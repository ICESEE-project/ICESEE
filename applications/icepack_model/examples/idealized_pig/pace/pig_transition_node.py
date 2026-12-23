"""Offline area and local checks of a post hoc peak in the PIG reforecasts.

Keep the full domain. Trace a fixed node in other experiments, including
times when its error is small and times when another node dominates.
"""
import argparse
import csv
from pathlib import Path

import h5py
import numpy as np

from ICESEE.applications.icepack_model.examples.idealized_pig.pace.score_pig_background import (
    FIELDS, NODES, STEPS, MELT, load, resolve_inputs, verified_cases, require, paired,
)


def mesh_weights(xy, cells):
    """Area of each triangle and equal one-third contributions to its vertices."""
    corners = xy[cells]
    a, b = corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0]
    area = np.abs(a[:, 0]*b[:, 1] - a[:, 1]*b[:, 0]) / 2
    weights = np.bincount(cells.ravel(), weights=np.repeat(area/3, 3), minlength=len(xy))
    if not np.isfinite(area).all() or np.any(area <= 0) or np.any(weights <= 0):
        raise ValueError("Expected a nondegenerate mesh with no isolated nodes")
    return area, weights


def spatial_error(error, cells, area, weights, node):
    """Uniform nodes, lumped nodal areas and exact P1 integral of squared error."""
    square = error**2
    total = weights @ square
    # Integral of the squared linear interpolant on each triangle equals
    # area / 12 times (sum of squares + square of the sum).
    exact = (3*total + area @ (error[cells].sum(axis=1)**2))/12.
    return dict(rmse=np.sqrt(square.mean()), area_rmse=np.sqrt(total / area.sum()),
                p1_rmse=np.sqrt(exact / area.sum()),
                mse_share=square[node]/square.sum() if square.sum() else None,
                area_mse_share=weights[node]*square[node]/total if total else None)


def trace(project, seed, experiment, node, years, revision, enkf_resume=None):
    inputs = resolve_inputs(project, include_cells=True)
    geo, cells = inputs["geo"], inputs["cells"]
    xy, bed = geo["coordinates"], geo["bed"]
    area, weights = mesh_weights(xy, cells)
    ring = np.setdiff1d(np.unique(cells[(cells == node).any(axis=1)]), [node])
    fixed = dict(seed=seed, experiment=experiment, node=node, x_m=xy[node, 0], y_m=xy[node, 1],
                 bed_m=bed[node], depth_m=inputs["depth"][node], neighbors=len(ring),
                 ring_bed_mean=bed[ring].mean(), area_m2=weights[node], area_fraction=weights[node]/area.sum())
    cases = verified_cases(project, seed, experiment, revision, inputs, enkf_resume)
    with h5py.File(inputs["truth"]) as ref:
        for year in years:
            target = {k: ref["true_state"][i*NODES:(i+1)*NODES, year*STEPS+int(k == MELT)]
                      for i, k in enumerate(FIELDS) if k != MELT or year < 82}
            gap = geo["margin"](target["s"])
            for arm, (root, rid) in cases.items():
                fields, _, digest = load(root, year, rid, arm, inputs)
                out = dict(**fixed, year=year, arm=arm, manifest=digest, ref_margin=gap[node],
                           ref_ring_floating=int((gap[ring] < 0).sum()),
                           mean_margin=geo["margin"](fields["s"].mean(axis=1))[node])
                melt, h = fields[MELT], fields["h"]
                # Count positive rates directly. Only interpret this as flotation
                # at eligible depths if all members have positive amplitudes.
                out.update(active_members=int((melt[node] > 0).sum()),
                           zero_amplitudes=int((melt.max(axis=0) == 0).sum()),
                           h_min=h[node].min(), h_max=h[node].max(),
                           h_ring_mean=h[ring].mean(), ref_h_ring_mean=target["h"][ring].mean())
                for name in ("h", "s", "speed", "melt"):
                    key = MELT if name == "melt" else name
                    if key == MELT and year == 82:
                        continue
                    if name == "speed":
                        model, truth = (np.hypot(d["u"], d["v"]) for d in (fields, target))
                    else:
                        model, truth = fields[key], target[key]
                    mean = model.mean(axis=1)
                    error = mean - truth
                    require(np.isfinite(error).all(), "Invalid field")
                    out[name+"_mean"], out[name+"_ref"] = mean[node], truth[node]
                    out[name+"_ring_rmse"] = np.sqrt(np.mean(error[ring]**2))
                    metrics = spatial_error(error, cells, area, weights, node)
                    out.update({name+"_"+k: v for k, v in metrics.items()})
                out.update(max_h_node=int(np.argmax(np.abs(h.mean(axis=1)-target["h"]))))
                yield out
            print(seed, experiment, year, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("project", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--seed", type=int, choices=(137, 211), required=True)
    p.add_argument("--node", type=int, default=41539)
    p.add_argument("--experiment", choices=("shared", "trend", "displaced", "stress"), required=True)
    p.add_argument("--enkf-resume", help="Revision of the EnKF continuation, if any")
    p.add_argument("--revision", help="Displaced solver commit (default current checkout)")
    args = p.parse_args()
    require(0 <= args.node < NODES, "Invalid node")
    years = range(66 if args.experiment == "trend" else 0, 83)
    data = list(trace(args.project, args.seed, args.experiment, args.node, years,
                      args.revision or paired.revision(Path(__file__).resolve().parents[5])[:7], args.enkf_resume))
    with args.output.open("x", newline="") as stream:
        w = csv.DictWriter(stream, fieldnames=data[0], lineterminator="\n")
        w.writeheader()
        w.writerows(data)
