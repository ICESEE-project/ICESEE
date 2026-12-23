"""Scan the unchanged PIG reference for isolated grounded vertices.

An isolated grounded vertex has only floating edge neighbors under the
PIG diagnostic. This is a test of resolution, not a decision to remove ice.
The model's threshold itself does not distinguish a physical pinning point
from a mesh artifact. Record the complete one-ring of a selected vertex.
"""
import argparse
import csv
from pathlib import Path

import h5py
import numpy as np

from ICESEE.applications.icepack_model.examples.idealized_pig.pace.score_pig_background import (
    FIELDS, NODES, STEPS, MELT, resolve_inputs, require,
)


def isolated(floating, edges):
    i, j = edges.T
    degree = np.bincount(edges.ravel(), minlength=len(floating))
    grounded = (np.bincount(i, weights=~floating[j], minlength=len(floating))
                + np.bincount(j, weights=~floating[i], minlength=len(floating)))
    return ~floating & (degree > 0) & (grounded == 0)


def reference_ring(project, node):
    inputs = resolve_inputs(project, include_cells=True)
    geo = inputs["geo"]
    coords, edges, cells = geo["coordinates"], geo["edges"], inputs["cells"]
    ring = np.setdiff1d(np.unique(edges[(edges == node).any(axis=1)]), [node])
    interior = len(ring) == (cells == node).any(axis=1).sum()
    with h5py.File(inputs["truth"]) as ref:
        for year in range(83):
            state = {k: ref["true_state"][i*NODES:(i+1)*NODES, year*STEPS+int(k == MELT)]
                     for i, k in enumerate(FIELDS) if k != MELT or year < 82}
            margin = geo["margin"](state["s"])
            floating = margin < 0
            if 0 < year < 82:
                require(np.array_equal(floating & (inputs["depth"] > 450), state[MELT] > 0),
                        "Inconsistent activity in reference")
            alone = isolated(floating, edges)
            for i in [node, *ring]:
                yield dict(year=year, center=node, node=i, interior_center=bool(interior),
                           x=coords[i, 0], y=coords[i, 1], distance=np.linalg.norm(coords[i]-coords[node]),
                           bed=geo["bed"][i], h=state["h"][i], s=state["s"][i],
                           speed=np.hypot(state["u"][i], state["v"][i]),
                           melt=state[MELT][i] if year < 82 else None, margin=margin[i],
                           isolated=bool(alone[i]), isolated_domain=int(alone.sum()), truth=inputs["digest"])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("project", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--node", type=int, default=41539)
    args = p.parse_args()
    require(0 <= args.node < NODES, "Invalid vertex")
    data = list(reference_ring(args.project, args.node))
    with args.output.open("x", newline="") as stream:
        w = csv.DictWriter(stream, fieldnames=data[0], lineterminator="\n")
        w.writeheader()
        w.writerows(data)
