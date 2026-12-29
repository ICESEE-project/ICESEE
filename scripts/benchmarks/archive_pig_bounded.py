"""Combine three bounded reruns with the five launches already above the floor.

Run after archive_pig_paired.py --surface-band. Pass a PACE scoring directory
to import the three reruns or omit it to validate the published evidence.
"""
import argparse
from itertools import product
from pathlib import Path

if __package__:
    from . import archive_pig_paired as paired
else:
    import archive_pig_paired as paired

EVIDENCE = paired.EVIDENCE
ANNUAL = EVIDENCE/"pig-bounded-reruns.csv"
SUMMARY = EVIDENCE/"pig-bounded-summary.csv"
LAUNCH = EVIDENCE/"pig-bounded-launch.csv"
YEARS = paired.YEARS[:5]
CASES = tuple(product(paired.SCALES, paired.SEEDS, ("surface_band",)))
KEYS = tuple(product(paired.SCALES, paired.SEEDS, paired.ARMS))


def imported(folder):
    audit = (folder/"launch-audit.txt").read_text().strip()
    paired.check(audit.isdecimal(), "Invalid audit job")
    launches = paired.read(folder/f"scores-{audit}.csv")
    rows, ids = [], {audit}
    for line in (folder/"score-ids.txt").read_text().splitlines():
        sd, seed, policy, job = line.split()
        paired.check(policy == "bounded_surface" and job.isdecimal() and job not in ids,
                     "Unexpected scoring job")
        ids.add(job)
        records = paired.read(folder/f"scores-{job}.csv")
        paired.check(len(records) == 2*len(YEARS)
                     and {paired.key(r) for r in records} == set(product(
                         [sd], [seed], ["letkf"], ["original", policy], YEARS)), "Unmatched rerun")
        for record in records:
            paired.check(not set(paired.DELTAS).intersection(record), "Unexpected replay scores")
            record.update(dict.fromkeys(paired.DELTAS, ""))
        rows.extend(records)
    return launches, rows


def combine(launches, reruns):
    original = paired.read(EVIDENCE/"pig-surface-band-annual.csv")
    paired.verify(original, cases=CASES, years=YEARS)
    controls = {paired.key(r): r for r in paired.read(EVIDENCE/paired.ANNUAL)}
    for row in original:
        if row["policy"] == "original":
            paired.check(paired.same_control(row, controls[paired.key(row)]), "Changed forecast control")
    prior = {(r["sd"], r["seed"], r["arm"]): r for r in paired.read(EVIDENCE/"pig-surface-band-launch.csv")}
    starts = {(r["sd"], r["seed"], r["arm"]): r for r in launches}
    paired.check(len(launches) == len(KEYS) and set(prior) == set(starts) == set(KEYS),
                 "Incomplete launch audit")
    for group, row in starts.items():
        first = prior[group]
        reference = controls[(*group, "original", "66")]
        paired.check(all(row[k] == first[k] == reference[k] for k in ("anchor", "observations")),
                     "Unmatched launch")
        paired.check(float(row["min_raw_h"]) >= 30.-1e-10 and int(row["clipped"]) == 0
                     and float(row["clipping_km3"]) == 0, "Unresolved clipping")
        if int(first["clipped"]) == 0:
            paired.check(row["version"] == "2a5fb8c" and row["policy"] == "surface_band" and row["limited"] == "0"
                         and all(row[k] == v for k, v in first.items()), "Changed unaffected launch")
        else:
            paired.check(row["version"] == "b6b8810" and row["policy"] == "bounded_surface" and int(row["limited"]) > 0,
                         "Missing bounded treatment")
    needed = {(*g, p, y) for g in KEYS if starts[g]["policy"] == "bounded_surface"
              for p, y in product(("original", "bounded_surface"), YEARS)}
    paired.check({paired.key(r) for r in reruns} == needed and len(reruns) == len(needed),
                 "Missing or duplicated bounded run")
    prior_manifests = {r["manifest"] for r in original}
    chosen = []
    for row in reruns:
        if row["policy"] == "original":
            paired.check(paired.same_control(row, controls[paired.key(row)]), "Changed rerun control")
        else:
            paired.check(row["manifest"] not in prior_manifests, "Reused earlier forecast as corrected run")
            chosen.append(row)
    for row in original:
        if row["policy"] == "original":
            chosen.append(row)
        elif starts[paired.key(row)[:3]]["policy"] == "surface_band":
            # Group by the constraint satisfied. Preserve the source policy
            # and solver revision in the launch table and the annual inputs.
            chosen.append(dict(row, policy="bounded_surface"))
    cases = tuple(product(paired.SCALES, paired.SEEDS, ("bounded_surface",)))
    return paired.summarize(chosen, cases=cases, years=YEARS)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, nargs="?")
    args = parser.parse_args()
    launches, rows = imported(args.folder) if args.folder else (paired.read(LAUNCH), paired.read(ANNUAL))
    results = combine(launches, rows)
    if args.folder:
        paired.write(LAUNCH, launches)
        paired.write(ANNUAL, rows)
    paired.write(SUMMARY, results)
    print("Verified", len(launches), "launches and wrote", len(results), "summaries")
