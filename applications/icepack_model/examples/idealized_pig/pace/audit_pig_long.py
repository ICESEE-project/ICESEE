"""Compare the common years of the 12- and 48-rank bounded forecasts."""
import argparse
import csv
from itertools import product
from pathlib import Path

from ICESEE.applications.icepack_model.examples.idealized_pig.pace import (
    score_pig_paired_forecast as pf,
)


def compare(project, short, long, *, remaining=False):
    bg = pf.bg
    inputs = bg.resolve_inputs(project, include_cells=True)
    for sd, seed, arm in product(pf.study.STARTS, pf.study.bg.SEEDS, pf.study.FILTERS):
        if (sd == 100 and arm == "letkf") == remaining:
            continue
        parents = bg.verified_cases(project, seed, "stress" if sd == 100 else "displaced",
                                    pf.study.STARTS[sd], inputs,
                                    "8a0bf7f" if (sd, seed) == (100, 137) else None)
        runs = []
        # Five 12-rank surface_band launches were already feasible. Their
        # run IDs retain the historical policy even though no clipping occurred.
        previous = ("bounded_surface", short) if arm == "letkf" and (sd, seed) != (10, 137) else (
            "surface_band", "2a5fb8c")
        for policy, revision in (previous, ("bounded_long", long)):
            case = project/f"pig82-pf-{revision}-{sd}-{seed}-{policy}"
            runs.append(pf.verify_child(project, case, sd, seed, arm, policy, inputs,
                                        parents[arm], revision))
        (left, rid, anchor), (right, other, parent) = runs
        bg.require(rid.replace(":reforecast-v1:surface_band:", ":reforecast-v1:bounded_surface:") == other
                   and anchor == parent, "Different physical experiment or analysis")
        for year in range(66, 71):
            a, _, old = bg.load(left, year, rid, arm, inputs)
            b, _, new = bg.load(right, year, other, arm, inputs)
            deltas = pf.replay_check(a, b)
            yield dict(sd=sd, arm=arm, seed=seed, year=year, anchor=anchor, short_manifest=old,
                       long_manifest=new, **{"max_delta_"+k: v for k, v in deltas.items()})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("project", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--short", default="b6b8810")
    parser.add_argument("--long", default="ce8ac79")
    parser.add_argument("--remaining", action="store_true", help="Compare the six additional pairs")
    args = parser.parse_args()
    rows = list(compare(args.project.resolve(), args.short, args.long, remaining=args.remaining))
    with args.output.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
