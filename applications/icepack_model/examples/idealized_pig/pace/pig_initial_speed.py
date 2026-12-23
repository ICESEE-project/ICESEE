"""Measure how geometry perturbations affect the unassimilated spin-up."""
import argparse
import csv
from pathlib import Path

import h5py
import numpy as np

from ICESEE.applications.icepack_model.examples.idealized_pig.pace.score_pig_background import (
    FIELDS, NODES, STEPS, load, resolve_inputs, verified_cases, require,
)


def slope_rms(surface, xy, cells):
    """RMS norm of the linear surface gradient, weighting by triangle area."""
    a, b = (xy[cells[:, j]] - xy[cells[:, 0]] for j in (1, 2))
    ds, dt = (surface[cells[:, j]] - surface[cells[:, 0]] for j in (1, 2))
    det = a[:, 0]*b[:, 1] - a[:, 1]*b[:, 0]
    require(np.all(np.abs(det) > 0.), "Degenerate mesh")
    dx = (ds*b[:, 1]-dt*a[:, 1])/det
    dy = (dt*a[:, 0]-ds*b[:, 0])/det
    return np.sqrt(np.average(dx**2+dy**2, weights=np.abs(det)))


def initial_speed(project, years):
    inputs = resolve_inputs(project, include_cells=True)
    geo = inputs["geo"]
    xy, cells = geo["coordinates"], inputs["cells"]
    with h5py.File(inputs["truth"]) as ref:
        for year in years:
            target = {k: ref["true_state"][i*NODES:(i+1)*NODES, year*STEPS]
                      for i, k in enumerate(FIELDS) if k in ("s", "u", "v")}
            speed = np.hypot(target["u"], target["v"])
            wet = geo["margin"](target["s"]) < 0
            for experiment, revision in (("displaced", "124ddcc"), ("stress", "f1a8b98")):
                for seed in (137, 211):
                    root, rid = verified_cases(project, seed, experiment, revision, inputs)["open"]
                    fields, meta, manifest = load(root, year, rid, "open", inputs)
                    require(meta["analysis_events_completed"] == 0, "Assimilated run")
                    mean = np.hypot(fields["u"], fields["v"]).mean(axis=1)
                    surface = fields["s"].mean(axis=1)
                    changed = (geo["margin"](surface) < 0) != wet
                    error = (mean-speed)**2
                    i = int(np.argmax(error))
                    top = np.argsort(error)[-int(np.ceil(.01*len(error))):]
                    yield dict(year=year, experiment=experiment, seed=seed, manifest=manifest,
                               ref_slope=slope_rms(target["s"], xy, cells),
                               slope=slope_rms(surface, xy, cells),
                               slope_error=slope_rms(surface-target["s"], xy, cells),
                               speed_rmse=np.sqrt(error.mean()), median_error=np.median(np.sqrt(error)),
                               ref_peak=speed.max(), peak=mean.max(), peak_error_node=i,
                               peak_error=np.sqrt(error[i]), peak_error_wet=bool(wet[i]),
                               wet_share=error[wet].sum()/error.sum(), changed=int(changed.sum()),
                               changed_share=error[changed].sum()/error.sum(),
                               top_percent_share=error[top].sum()/error.sum(),
                               over_ref_peak=int((mean > speed.max()).sum()))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("project", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--years", type=int, nargs="+", choices=range(83), required=True)
    args = p.parse_args()
    data = list(initial_speed(args.project, sorted(set(args.years))))
    with args.output.open("x", newline="") as stream:
        w = csv.DictWriter(stream, fieldnames=data[0], lineterminator="\n")
        w.writeheader()
        w.writerows(data)
