"""Verify the observed dates and starting ensembles before the first annual update."""
import csv
from pathlib import Path
import sys

import h5py
import numpy as np

from ICESEE.applications.icepack_model.examples.idealized_pig.pace.score_pig_annual import (
    NODES, STEPS, annual, bg, paired_scores, require, verify,
)


def audit(project):
    inputs = bg.resolve_inputs(project)
    source = inputs["frozen"] / annual.OBS
    origin = project / "pig82-annual-5f523cb-100-137-w11" / annual.OBS
    annual.paired.checked(origin, annual.ANNUAL_SHA256)
    surface = slice(3*NODES, 4*NODES)
    with h5py.File(inputs["truth"]) as ref, h5py.File(source) as old, h5py.File(origin) as new:
        for key in ("hu_obs", "R", "obs_t", "obs_index"):
            data = new[key][:]
            kept = data[:, ::2] if key == "hu_obs" else data[::2]
            require(np.array_equal(kept, old[key][:], equal_nan=True), f"Changed shared {key}")
        for i, year in enumerate(annual.YEARS):
            error = new["hu_obs"][surface, i] - ref["true_state"][surface, year*STEPS]
            require(np.all(np.isfinite(error)) and new["obs_index"][i] == year*STEPS
                    and new["obs_t"][i] == year, "Unmatched survey time or nonfinite observation")
            yield dict(year=year, group="added" if i%2 else "retained",
                       mean_m=error.mean(), sd_m=error.std(), rms_m=np.sqrt(np.mean(error**2)))
    for seed in annual.bg.SEEDS:
        case = project / f"pig82-bg-f1a8b98-{seed}"
        root, rid = bg.verify_run(case, seed, "open", inputs, "f1a8b98", False, 100)
        for year in (0, 1):
            fields, _, _ = bg.load(root, year, rid, "open", inputs)
            for window in annual.WINDOWS:
                for arm in annual.FILTERS:
                    full, uid = verify(project, "5f523cb", seed, window, arm, inputs)
                    test, _, _ = bg.load(full, year, uid, arm, inputs, events=annual.YEARS)
                    diff = paired_scores.replay_check(test, fields)
                    print("Maximum absolute differences", seed, window, arm, year, diff, flush=True)
                    for key in bg.FIELDS:
                        require(np.allclose(test[key], fields[key], rtol=1e-11, atol=1e-10),
                                f"Unmatched {key} at year {year}")


if __name__ == "__main__":
    rows = list(audit(Path(sys.argv[1])))
    with Path(sys.argv[2]).open("x", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=tuple(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
