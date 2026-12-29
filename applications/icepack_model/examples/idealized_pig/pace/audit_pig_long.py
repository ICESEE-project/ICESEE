"""Compare the common years of the 12- and 48-rank bounded forecasts."""
import argparse
import csv
from pathlib import Path

from ICESEE.applications.icepack_model.examples.idealized_pig.pace import (
    score_pig_paired_forecast as pf,
)


def compare(project, short, long):
    bg = pf.bg
    inputs = bg.resolve_inputs(project, include_cells=True)
    for seed in (137, 211):
        parents = bg.verified_cases(project, seed, "stress", pf.study.STARTS[100], inputs,
                                    "8a0bf7f" if seed == 137 else None)
        runs = []
        for policy, revision in (("bounded_surface", short), ("bounded_long", long)):
            case = project/f"pig82-pf-{revision}-100-{seed}-{policy}"
            runs.append(pf.verify_child(project, case, 100, seed, "letkf", policy, inputs,
                                        parents["letkf"], revision))
        (left, rid, anchor), (right, other, parent) = runs
        bg.require(rid == other and anchor == parent, "Different physical experiment or analysis")
        for year in range(66, 71):
            a, _, old = bg.load(left, year, rid, "letkf", inputs)
            b, _, new = bg.load(right, year, rid, "letkf", inputs)
            deltas = pf.replay_check(a, b)
            yield dict(seed=seed, year=year, anchor=anchor, short_manifest=old, long_manifest=new,
                       **{"max_delta_"+k: v for k, v in deltas.items()})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("project", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--short", default="b6b8810")
    parser.add_argument("--long", default="ce8ac79")
    args = parser.parse_args()
    rows = list(compare(args.project.resolve(), args.short, args.long))
    with args.output.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
