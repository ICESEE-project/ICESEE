"""Validate the two rank-layout comparisons and the fixed-site error partition.

Run after archive_pig_long.py. Optional input is the PACE score directory.
"""
import argparse
import math
from itertools import product
from pathlib import Path

if __package__:
    from . import archive_pig_long as study
else:
    import archive_pig_long as study

p = study.paired
OVERLAP = p.EVIDENCE/"pig-long-overlap.csv"
SITE = p.EVIDENCE/"pig-long-site.csv"
VOLUME = p.EVIDENCE/"pig-long-volume.csv"
VOLUME_SCORES = p.EVIDENCE/"pig-long-volume-summary.csv"


def load_jobs(folder):
    def source(name):
        job = (folder/f"{name}-id.txt").read_text().strip()
        p.check(job.isdecimal(), "Expected job identifier")
        return p.read(folder/f"scores-{job}.csv")

    first = source("overlap")
    p.check(len(first) == 10 and all("arm" not in r and "sd" not in r for r in first),
            "Expected only the first two LETKF stress starts")
    overlap = [dict(sd="100", arm="letkf", **row) for row in first] + source("remaining")
    volume = []
    for scale in p.SCALES:
        rows = source("volume-"+scale)
        p.check({r["sd"] for r in rows} == {scale}, "Unexpected volume job")
        volume.extend(rows)
    return overlap, source("site"), volume


def check_overlap(annual, overlap):
    """Connect both sides of each member comparison to the audited launches."""
    launches = {(r["sd"], r["seed"], r["arm"]): r["policy"]
                for r in p.read(p.EVIDENCE/"pig-bounded-launch.csv")}
    short = {}
    for name in ("pig-surface-band-annual.csv", "pig-bounded-reruns.csv"):
        for r in p.read(p.EVIDENCE/name):
            start = p.key(r)[:3]
            if launches[start] == r["policy"]:
                short[(*start, r["year"])] = r
    long = {(*p.key(r)[:3], r["year"]): r for r in annual if r["policy"] == "bounded_long"}
    key = lambda r: (r["sd"], r["seed"], r["arm"], r["year"])
    p.check(set(short) == {key(r) for r in overlap} and len(short) == len(overlap) == 40,
            "Missing or duplicated overlapping year")
    for r in overlap:
        a, b = short[key(r)], long[key(r)]
        p.check(r["short_manifest"] == a["manifest"] and r["long_manifest"] == b["manifest"]
                and r["anchor"] == a["anchor"] == b["anchor"], "Unmatched overlap")
        p.check(all(0 <= float(r[k]) < math.inf for k in p.DELTAS), "Missing or nonfinite difference")
        if all(float(r[k]) == 0 for k in p.DELTAS):
            aligned = dict(a, policy=b["policy"], manifest=b["manifest"])
            p.check(p.same_control(aligned, b), "Identical fields produced different scores")


def check_site(annual, site):
    """Reconstruct whole-mesh RMSE from the three non-overlapping components."""
    key = lambda r: (r["seed"], r["policy"], r["year"])
    long = {key(r): r for r in annual if r["sd"] == "100" and r["arm"] == "letkf"}
    expected = set(product(p.SEEDS, study.POLICIES, p.YEARS))
    p.check(len(site) == len(expected) and {key(r) for r in site} == expected,
            "Missing or duplicate site record")
    p.check(len({r["neighbors"] for r in site}) == 1, "Changing neighborhood")
    targets = {}
    for r in site:
        a = long[key(r)]
        p.check(r["node"] == "30879" and 0 < int(r["neighbors"]) < p.NODES-1
                and all(r[k] == a[k] for k in ("anchor", "manifest", "truth")), "Foreign site record")
        h, ref, e, ring, rest = (float(r[k]) for k in
                                 ("site_h", "site_ref", "site_error", "neighbor_sse", "outside_sse"))
        p.check(all(math.isfinite(x) for x in (h, ref, e, ring, rest, float(r["volume_bias_km3"])))
                and min(ring, rest) >= 0 and targets.setdefault(r["year"], ref) == ref
                and math.isclose(h-ref, e, abs_tol=1.e-10), "Invalid site error")
        p.check(math.isclose((e*e+ring+rest)/p.NODES, float(a["h_rmse"])**2,
                             rel_tol=1.e-10, abs_tol=1.e-12), "Inconsistent error partition")


def check_volume(annual, site, volume):
    """Verify signed, absolute and member-integrated volume statistics."""
    expected = {r["manifest"]: r for r in annual}
    fixed = {r["manifest"]: float(r["volume_bias_km3"]) for r in site}
    targets = {}
    p.check(len(volume) == len(expected) and {r["manifest"] for r in volume} == set(expected),
            "Missing or repeated volume score")
    for r in volume:
        a = expected[r["manifest"]]
        p.check(p.key(a) == p.key(r) and (r["truth"], r["anchor"]) == (a["truth"], a["anchor"]),
                "Unmatched volume record")
        ref, mean, bias, total, low, high = (float(r[k+"_km3"]) for k in
                                            ("reference", "mean", "signed", "nodal_abs", "lo", "hi"))
        p.check(all(math.isfinite(v) for v in (ref, mean, bias, total, low, high))
                and ref > 0 and mean > 0 and 0 < low <= high and abs(bias) <= total+1.e-8
                and math.isclose(mean-ref, bias, abs_tol=1.e-8)
                and math.isclose(float(r["h_rmse"]), float(a["h_rmse"]), rel_tol=1.e-10)
                and math.isclose(targets.setdefault(r["year"], ref), ref, rel_tol=1.e-12)
                and math.isclose(fixed.get(r["manifest"], bias), bias, abs_tol=1.e-8),
                "Inconsistent volume or thickness score")


def volume_scores(rows):
    """Average over dates within each start, without mixing signed biases across seeds."""
    for sd, seed, arm in study.STARTS:
        for policy in study.POLICIES:
            sample = [r for r in rows if p.key(r)[:4] == (sd, seed, arm, policy)]
            last, = (r for r in sample if r["year"] == "82")
            covered = sum(float(r["lo_km3"]) <= float(r["reference_km3"]) <= float(r["hi_km3"])
                          for r in sample)
            yield dict(sd=sd, seed=seed, arm=arm, policy=policy,
                       volume_rmse_km3=p.average(sample, "signed_km3", rms=True),
                       year82_signed_km3=float(last["signed_km3"]),
                       mean_nodal_abs_km3=p.average(sample, "nodal_abs_km3"),
                       dates_covered=covered, dates=len(sample),
                       mean_width_km3=p.average(sample, "hi_km3") - p.average(sample, "lo_km3"))


def main(folder=None):
    rows = p.read(study.ANNUAL)
    study.verify(rows)
    overlap, site, volume = load_jobs(folder) if folder else (p.read(OVERLAP), p.read(SITE), p.read(VOLUME))
    check_overlap(rows, overlap)
    check_site(rows, site)
    check_volume(rows, site, volume)
    scores = list(volume_scores(volume))
    if folder:
        p.write(OVERLAP, overlap)
        p.write(SITE, site)
        p.write(VOLUME, volume)
        p.write(VOLUME_SCORES, scores)
    else:
        p.check(p.read(VOLUME_SCORES) == [{k: str(v) for k, v in r.items()} for r in scores],
                "Different volume summaries")
    print("Verified", len(volume), "annual volume errors")
    print("Verified", len(overlap), "rank comparisons and", len(site), "fixed-site records")
    print("Maximum absolute member differences", {k: max(float(r[k]) for r in overlap) for k in p.DELTAS})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, nargs="?")
    main(parser.parse_args().folder)
