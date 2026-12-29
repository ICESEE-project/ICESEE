"""Reconstruct the year-65 mean adjustment and measure clipping and volume."""
import argparse
import csv
import json
from pathlib import Path

import h5py
import numpy as np

from ICESEE.applications.icepack_model.examples.idealized_pig._surface_band import thickness_shift
from ICESEE.applications.icepack_model.examples.idealized_pig.pace import (
    prepare_pig_paired_forecast as study, score_pig_background as bg,
)
from ICESEE.applications.icepack_model.examples.idealized_pig.pace.score_pig_paired_forecast import (
    mesh_weights, verify_child,
)


def metrics(h, bed, y, sigma, freeboard, weights, floor):
    mean = h.mean(axis=1)
    shift = thickness_shift(mean, bed, y, sigma, freeboard, floor)
    raw = h + shift[:, None]
    final = np.maximum(raw, floor)
    before = np.maximum(mean+bed, mean*freeboard)
    after = np.maximum(final.mean(axis=1)+bed, final.mean(axis=1)*freeboard)
    mismatch = np.abs(after-y) > 3*sigma + 1.e-9
    impossible = np.maximum(floor+bed, freeboard*floor) > y+3*sigma
    return dict(nodes=int(np.count_nonzero(shift)), max_m=np.max(np.abs(shift)),
                rms_m=np.sqrt(np.mean(shift**2)), min_raw_h=raw.min(), clipped=int((raw < floor).sum()),
                min_shift=shift.min(), max_shift=shift.max(), worst_node=np.argmax(np.abs(shift)),
                volume_km3=weights @ (final-h).mean(axis=1)*1.e-9,
                volume_abs_km3=weights @ np.abs(final-h).mean(axis=1)*1.e-9,
                clipping_km3=weights @ (final-raw).mean(axis=1)*1.e-9,
                impossible=impossible.sum(), outside_before=(np.abs(before-y) > 3*sigma+1.e-9).sum(),
                outside_after=mismatch.sum(), outside_feasible=(mismatch & ~impossible).sum())


def run(project, revision):
    inputs = bg.resolve_inputs(project, include_cells=True)
    geo = inputs["geo"]
    _, weights = mesh_weights(geo["coordinates"], inputs["cells"])
    for sd, tag in study.STARTS.items():
        for seed in study.bg.SEEDS:
            resume = "8a0bf7f" if (sd, seed) == (100, 137) else None
            parents = bg.verified_cases(project, seed, "stress" if sd == 100 else "displaced",
                                        tag, inputs, resume)
            case = project/f"pig82-pf-{revision}-{sd}-{seed}-surface_band"
            with h5py.File(case/"observation-values-only.h5") as obs:
                loc = slice(3*bg.NODES, 4*bg.NODES)
                bg.require(obs.attrs["R_quantity"] == "standard_deviation"
                           and np.array_equal(obs["obs_t"][:], bg.EVENTS), "Unmatched survey")
                y, sigma = obs["hu_obs"][loc, -1], obs["R"][-1, loc]
            for arm in study.FILTERS:
                parent, rid = parents[arm]
                child, _, pin = verify_child(project, case, sd, seed, arm, "surface_band",
                                             inputs, parents[arm], revision)
                values, _, digest = bg.load(parent, 65, rid, arm, inputs)
                bg.require(digest == pin, "Unexpected launch state")
                result = metrics(values["h"], geo["bed"], y, sigma, geo["freeboard"], weights, 30.)
                logs = list(child.glob("logs-*/stdout.log"))
                messages = []
                for log in logs:
                    with log.open(errors="replace") as f:
                        messages.extend(json.loads(s.split("surface_band ", 1)[1]) for s in f
                                        if "[ICESEE] surface_band {" in s)
                bg.require(len(messages) == 1 and messages[0]["step"] == 1299
                           and all(np.isclose(messages[0][k], result[k], atol=1.e-9, rtol=1.e-10)
                                   for k in ("nodes", "max_m", "rms_m")), "Mismatch with launch log")
                yield dict(sd=sd, seed=seed, arm=arm, anchor=digest, observations=inputs["obs"], **result)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("project", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--revision", required=True)
    args = p.parse_args()
    rows = list(run(args.project.resolve(), args.revision))
    with args.output.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
