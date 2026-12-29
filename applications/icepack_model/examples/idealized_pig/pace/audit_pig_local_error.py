"""Separate the contribution of one persistent departure from the rest of the mesh.

Use a site identified by pre-update surface departures, fixed across the two
100 m LETKF starts. Keep every node in the headline verification scores.
"""
import argparse
import csv
from pathlib import Path

import h5py
import numpy as np

from ICESEE.applications.icepack_model.examples.idealized_pig.pace import (
    score_pig_paired_forecast as pf,
)

NODE = 30879


def partition_error(error, weights, node, ring):
    """Non-overlapping contributions to nodal MSE, plus integrated volume bias."""
    e, w = np.asarray(error), np.asarray(weights)
    ring = np.asarray(ring)
    if (e.ndim != 1 or w.shape != e.shape or not np.isfinite(e).all()
            or not np.isfinite(w).all() or (w <= 0).any()
            or not 0 <= node < len(e) or ring.ndim != 1 or not 0 < len(ring) < len(e)-1
            or ring.dtype.kind not in "iu" or node in ring or len(set(ring)) != len(ring)
            or ring.max() >= len(e) or ring.min() < 0):
        raise ValueError("Invalid fields, node or edge neighbors")
    outside = np.ones(e.size, dtype=bool)
    outside[node] = False
    outside[ring] = False
    return dict(site_error=e[node], neighbors=len(ring), neighbor_sse=e[ring] @ e[ring],
                outside_sse=e[outside] @ e[outside], volume_bias_km3=(w @ e)*1.e-9)


def run(project, revision):
    bg = pf.bg
    inputs = bg.resolve_inputs(project, include_cells=True)
    geo = inputs["geo"]
    edges = geo["edges"]
    ring = np.setdiff1d(np.unique(edges[(edges == NODE).any(axis=1)]), [NODE])
    _, weights = pf.mesh_weights(geo["coordinates"], inputs["cells"])
    with h5py.File(inputs["truth"]) as ref:
        for seed in (137, 211):
            parents = bg.verified_cases(project, seed, "stress", pf.study.STARTS[100], inputs,
                                        "8a0bf7f" if seed == 137 else None)
            case = project/f"pig82-pf-{revision}-100-{seed}-bounded_long"
            child, rid, anchor = pf.verify_child(project, case, 100, seed, "letkf", "bounded_long",
                                                 inputs, parents["letkf"], revision)
            for year in range(66, 83):
                target = ref["true_state"][:bg.NODES, year*bg.STEPS]
                for policy, (root, identity) in (("original", parents["letkf"]), ("bounded_long", (child, rid))):
                    fields, _, digest = bg.load(root, year, identity, "letkf", inputs)
                    prediction = fields["h"].mean(axis=1)
                    yield dict(seed=seed, policy=policy, year=year, node=NODE, anchor=anchor,
                               manifest=digest, truth=inputs["digest"], site_h=prediction[NODE],
                               site_ref=target[NODE], **partition_error(prediction-target, weights, NODE, ring))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("project", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--revision", default="ce8ac79")
    args = parser.parse_args()
    rows = list(run(args.project.resolve(), args.revision))
    with args.output.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
