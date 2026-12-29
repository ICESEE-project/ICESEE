"""Check a fixed forecast mixture against both verified parent archives."""
import argparse
from itertools import product
import math
from pathlib import Path

if __package__:
    from . import archive_pig_paired as paired
else:
    import archive_pig_paired as paired

ANNUAL = paired.EVIDENCE/"pig-pool-annual.csv"
SUMMARY = paired.EVIDENCE/"pig-pool-summary.csv"


def verify(archive, mixtures):
    paired.verify(archive)
    index = {paired.key(r): r for r in archive}
    grid = set(product(paired.SCALES, paired.SEEDS, paired.ARMS, ["mixture"], paired.YEARS))
    paired.check(len(mixtures) == len(grid) and {paired.key(r) for r in mixtures} == grid,
                 "Expected one mixture per matched start and date")
    for row in mixtures:
        sd, seed, arm, _, y = paired.key(row)
        left, right = (index[sd, seed, arm, p, y] for p in ("original", "trend"))
        paired.check(row["original"] == left["manifest"] and row["trend"] == right["manifest"]
                     and all(row[k] == left[k] for k in ("anchor", "truth", "observations")),
                     "Unmatched trajectory hashes")
        paired.check(set(row) == (set(left)-{"manifest"}-set(paired.DELTAS)) | {"original", "trend"},
                     "Wrong mixture schema")
        for name in set(left)-set(paired.INDEX+paired.HASHES+paired.DELTAS):
            if not left[name]:
                paired.check(not row[name], f"Unexpected value for {name}")
                continue
            value = float(row[name])
            paired.check(math.isfinite(value), f"Invalid {name}")
            if name.endswith(("_coverage90", "_fraction", "_share")):
                paired.check(0 <= value <= 1, f"Invalid fraction in {name}")
            if name.endswith(("_rmse", "_crps", "_width90", "_spread")):
                paired.check(value >= 0, f"Negative {name}")
            if name.startswith(("reference_", "gl_reference_")) or name == "active_nodes":
                paired.check(math.isclose(value, float(left[name]), abs_tol=1e-10), "Reference differs")
            if name.endswith("_bias") or name == "forecast_amplitude":
                paired.check(math.isclose(value, (float(left[name])+float(right[name]))/2,
                                          abs_tol=1e-10), "Mixture mean differs")
            # The norm of the mean and the CRPS are convex in the distribution.
            if name.endswith("_crps") or name in ("h_rmse", "melt_rmse", "active_rmse", "s_rmse",
                                                   "speed_rmse", "velocity_rmse"):
                paired.check(value <= (float(left[name])+float(right[name]))/2 + 1e-9,
                             f"Mixture violates convexity for {name}")


def summarize(mixtures):
    table = []
    for sd, seed, arm in product(paired.SCALES, (*paired.SEEDS, "pooled"), paired.ARMS):
        rows = [r for r in mixtures if r["sd"] == sd and r["arm"] == arm and seed in ("pooled", r["seed"])]
        metrics = paired.aggregate(rows)
        table.append(dict(sd=sd, seed=seed, arm=arm, policy="mixture",
                          **{k: v for k, v in metrics.items() if k not in paired.DELTAS}))
    return table


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, nargs="?")
    args = parser.parse_args()
    if args.folder:
        rows = []
        for line in (args.folder/"jobs.txt").read_text().splitlines():
            sd, seed, job = line.split()
            data = paired.read(args.folder/f"scores-{job}.csv")
            paired.check(all((r["sd"], r["seed"]) == (sd, seed) for r in data), "Wrong job")
            rows.extend(data)
    else:
        rows = paired.read(ANNUAL)
    verify(paired.read(paired.EVIDENCE/paired.ANNUAL), rows)
    if args.folder:
        paired.write(ANNUAL, rows)
    paired.write(SUMMARY, summarize(rows))
    print("Verified", len(rows), "mixtures against both parent trajectories")
