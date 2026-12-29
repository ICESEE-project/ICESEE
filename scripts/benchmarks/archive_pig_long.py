"""Check all eight bounded forecasts from ce8ac79 and pool their annual scores.

Pass a directory with all-scores.txt and eight scores-<job>.csv files to
import. Without arguments verify both published tables without changing them.
"""
import argparse
from itertools import product
from pathlib import Path

if __package__:
    from . import archive_pig_paired as paired
else:
    import archive_pig_paired as paired

ANNUAL = paired.EVIDENCE/"pig-long-annual.csv"
SUMMARY = paired.EVIDENCE/"pig-long-summary.csv"
CASES = tuple(product(paired.SCALES, paired.SEEDS, ("bounded_long",)))
STARTS = tuple(product(paired.SCALES, paired.SEEDS, paired.ARMS))
POLICIES = ("original", "bounded_long")
WINDOWS = {"66-82": paired.YEARS, "71-82": paired.YEARS[5:]}


def collect(folder):
    jobs = {}
    for line in (folder/"all-scores.txt").read_text().splitlines():
        sd, seed, policy, arm, job = line.split()
        start = sd, seed, arm
        paired.check(start in STARTS and policy == "bounded_long" and start not in jobs
                     and job.isdecimal() and job not in jobs.values(), f"Unexpected scoring job {line}")
        jobs[start] = job
    paired.check(set(jobs) == set(STARTS), "Missing scoring job")
    rows = []
    for start in STARTS:
        records = paired.read(folder/f"scores-{jobs[start]}.csv")
        expected = {(*start, p, y) for p, y in product(POLICIES, paired.YEARS)}
        paired.check(len(records) == len(expected) and set(paired.INDEX) <= records[0].keys()
                     and {paired.key(r) for r in records} == expected, f"Unmatched scores for {start}")
        for r in records:
            paired.check(not set(paired.DELTAS).intersection(r), "Unexpected replay columns")
            r.update(dict.fromkeys(paired.DELTAS, ""))
        rows.extend(records)
    return rows


def verify(rows):
    paired.verify(rows, cases=CASES)
    archive = paired.read(paired.EVIDENCE/paired.ANNUAL)
    paired.verify(archive)
    controls = {paired.key(r): r for r in archive if r["policy"] == "original"}
    previous = {r["manifest"] for r in archive}
    for name in ("pig-surface-band-annual.csv", "pig-bounded-reruns.csv"):
        path = paired.EVIDENCE/name
        if path.exists():
            previous.update(r["manifest"] for r in paired.read(path))
    for r in rows:
        sd, seed, arm, policy, year = k = paired.key(r)
        control = controls[sd, seed, arm, "original", year]
        if policy == "original":
            paired.check(paired.same_control(r, control), f"Changed control {k}")
        else:
            paired.check(r["manifest"] not in previous, f"Reused earlier forecast {k}")
            paired.check(all(r[n] == control[n] for n in ("anchor", "truth", "observations", "active_nodes")),
                         f"Different reference at {k}")


def summarize(rows):
    verify(rows)
    result = []
    for window, years in WINDOWS.items():
        for sd, seed, arm, policy in product(paired.SCALES, (*paired.SEEDS, "pooled"), paired.ARMS, POLICIES):
            group = [r for r in rows if r["sd"] == sd and r["arm"] == arm and r["policy"] == policy
                     and seed in ("pooled", r["seed"]) and r["year"] in years]
            result.append(dict(sd=sd, seed=seed, arm=arm, policy=policy, window=window,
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
