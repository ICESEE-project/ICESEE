"""Check the 100 m LETKF forecasts from ce8ac79 and pool their annual scores.

Pass a directory with score-ids.txt and the two scores-<job>.csv files to
import. Without arguments verify both published tables without changing them.
"""
import argparse
from itertools import product
import math
from pathlib import Path
import re

if __package__:
    from . import archive_pig_paired as paired
else:
    import archive_pig_paired as paired

ANNUAL = paired.EVIDENCE/"pig-long-annual.csv"
SUMMARY = paired.EVIDENCE/"pig-long-summary.csv"
POLICIES = ("original", "bounded_long")
WINDOWS = {"66-82": paired.YEARS, "71-82": paired.YEARS[5:]}


def keys(seeds):
    return set(product(("100",), seeds, ("letkf",), POLICIES, paired.YEARS))


def collect(folder):
    jobs = {}
    for line in (folder/"score-ids.txt").read_text().splitlines():
        sd, seed, policy, job = line.split()
        paired.check(sd == "100" and seed in paired.SEEDS and policy == "bounded_long"
                     and seed not in jobs and job.isdecimal() and job not in jobs.values(),
                     f"Unexpected scoring job {line}")
        jobs[seed] = job
    paired.check(set(jobs) == set(paired.SEEDS), "Missing scoring job")
    rows = []
    for seed in paired.SEEDS:
        records = paired.read(folder/f"scores-{jobs[seed]}.csv")
        expected = keys([seed])
        paired.check(len(records) == len(expected) and set(paired.INDEX) <= records[0].keys()
                     and {paired.key(r) for r in records} == expected, f"Unmatched scores for {seed}")
        for r in records:
            paired.check(not set(paired.DELTAS).intersection(r), "Unexpected replay columns")
            r.update(dict.fromkeys(paired.DELTAS, ""))
        rows.extend(records)
    return rows


def verify(rows):
    # The original archive validator requires both filters. Verify that
    # archive in full, then use its LETKF rows as the checked reference.
    archive = paired.read(paired.EVIDENCE/paired.ANNUAL)
    paired.verify(archive)
    controls = {paired.key(r): r for r in archive if r["policy"] == "original"}
    previous = {r["manifest"] for r in archive}
    expected = keys(paired.SEEDS)
    paired.check(all(r.keys() == archive[0].keys() for r in rows), "Unexpected long forecast columns")
    paired.check(len(rows) == len(expected) and {paired.key(r) for r in rows} == expected,
                 "Missing, duplicate or unexpected long forecast")
    paired.check(len({r["manifest"] for r in rows}) == len(rows), "Reused checkpoint")
    for r in rows:
        sd, seed, arm, policy, year = k = paired.key(r)
        control = controls[sd, seed, arm, "original", year]
        if policy == "original":
            paired.check(paired.same_control(r, control), f"Changed control {k}")
            continue
        paired.check(re.fullmatch("[a-f0-9]{64}", r["manifest"]) and r["manifest"] not in previous
                     and all(r[n] == control[n] for n in ("anchor", "truth", "observations")),
                     f"Foreign or reused forecast {k}")
        for name in r.keys() - set(paired.INDEX + paired.HASHES):
            # Includes replay-only columns and undefined year-82 melt scores.
            if not control[name]:
                paired.check(r[name] == "", f"Unexpected {name} at {k}")
                continue
            value = float(r[name])
            paired.check(math.isfinite(value), f"Nonfinite {name} at {k}")
            if name.endswith(("_coverage90", "_fraction", "_share")):
                paired.check(0 <= value <= 1, f"Invalid fraction {name} at {k}")
            if name.endswith(("_rmse", "_spread", "_width90", "_crps")) or name == "gl_distance_m":
                paired.check(value >= 0, f"Negative {name} at {k}")
            if name.endswith("_peak_node"):
                paired.check(0 <= int(r[name]) < paired.NODES, f"Invalid node at {k}")
            if name.startswith(("reference_", "gl_reference_")) or name == "active_nodes":
                paired.check(math.isclose(value, float(control[name]), abs_tol=1e-10),
                             f"Different reference {name} at {k}")


def summarize(rows):
    verify(rows)
    result = []
    for window, years in WINDOWS.items():
        for seed, policy in product((*paired.SEEDS, "pooled"), POLICIES):
            group = [r for r in rows if r["policy"] == policy and seed in ("pooled", r["seed"])
                     and r["year"] in years]
            result.append(dict(sd="100", seed=seed, arm="letkf", policy=policy, window=window,
                               **paired.aggregate(group)))
    return result


def main(folder=None):
    rows = collect(folder) if folder else paired.read(ANNUAL)
    scores = summarize(rows)
    if folder:
        paired.write(ANNUAL, rows)
        paired.write(SUMMARY, scores)
    else:
        paired.check(paired.read(SUMMARY) == [{k: str(v) for k, v in r.items()} for r in scores],
                     "Long forecast summary differs from annual scores")
    print("Verified", len(rows), "annual scores and", len(scores), "summaries")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, nargs="?")
    main(parser.parse_args().folder)
