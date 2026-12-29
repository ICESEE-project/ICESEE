"""Validate and summarize the eight trend forecasts and two restart controls.

Run with the PACE score directory containing score-ids.txt, or --from-annual
to verify the checked-in annual archive and reproduce just the summary.
"""
import argparse
import csv
from itertools import product
import json
import math
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[2]
EVIDENCE = ROOT / "docs/paper/evidence"
PINS = ROOT / "applications/icepack_model/examples/idealized_pig/pace/paired_forecast_anchors.json"
ANNUAL = "pig-matched-annual.csv"
SUMMARY = "pig-matched-summary.csv"
SCALES = {"10": "displaced", "100": "stress"}
ARMS = ("enkf", "letkf")
SEEDS = ("137", "211")
YEARS = tuple(map(str, range(66, 83)))
JOBS = (*product(SCALES, SEEDS, ("trend",)), ("100", "137", "replay"))
INDEX = ("sd", "seed", "arm", "policy", "year")
HASHES = ("anchor", "manifest", "truth", "observations")
FIELDS = ("h", "s", "speed", "melt")
PEAK = ("p1_rmse", "peak_node", "peak_error", "peak_share", "peak_area_share")
RING = ("h_peak_x", "h_peak_y", "h_peak_ref", "h_peak_mean", "h_peak_neighbors_ref",
        "h_peak_neighbors_mean", "h_peak_active", "h_peak_ref_active")
DIST = ("crps", "coverage90", "width90", "constant_fraction")
ACTIVE = ("nodes", *DIST, "rmse", "bias", "spread")
DELTAS = tuple("max_delta_"+f for f in ("h", "u", "v", "s", "basal_melt_field"))
NODES = 54123


def check(ok, message):
    if not ok:
        raise ValueError(message)


def read(path):
    with path.open(newline="") as stream:
        reader = csv.DictReader(stream)
        columns = reader.fieldnames
        check(columns and len(columns) == len(set(columns)), f"Invalid header in {path}")
        rows = list(reader)
        check(rows and all(None not in r and None not in r.values() for r in rows),
              f"Missing or ragged rows in {path}")
        return rows


def write(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def key(row):
    return tuple(row[k] for k in INDEX)


def grid(sd, seed, policy, *, years=YEARS):
    return {(sd, seed, arm, p, y)
            for arm, p, y in product(ARMS, ("original", policy), years)}


def same_control(a, b):
    for name in a:
        if a[name] == b.get(name):
            continue
        if name in INDEX + HASHES or not a[name] or not b.get(name):
            return False
        if not math.isclose(float(a[name]), float(b[name]), rel_tol=1e-9, abs_tol=1e-10):
            return False
    return a.keys() == b.keys()


def collect(source, *, cases=JOBS, years=YEARS):
    jobs = {}
    for line in (source/"score-ids.txt").read_text().splitlines():
        sd, seed, policy, job = line.split()
        case = sd, seed, policy
        check(case in cases and case not in jobs and job.isdecimal() and job not in jobs.values(),
              f"Unexpected scoring job {line}")
        jobs[case] = job
    check(len(jobs) == len(cases), "Missing scoring job")
    records = {}
    for case in cases:
        rows = read(source/f"scores-{jobs[case]}.csv")
        expected = grid(*case, years=years)
        check(set(INDEX) <= rows[0].keys() and len(rows) == len(expected)
              and {key(r) for r in rows} == expected, f"Unmatched dates or policies for {case}")
        for r in rows:
            if case[2] != "replay":
                check(not r.keys() & set(DELTAS), "Unexpected replay columns")
                r.update(dict.fromkeys(DELTAS, ""))
            k = key(r)
            if k in records:
                # The two scoring jobs independently read the same stress controls.
                check(r["policy"] == "original" and same_control(r, records[k]), f"Repeated control differs {k}")
            else:
                records[k] = r
    return list(records.values())


def parents():
    old = read(EVIDENCE/"pig-background-physics.csv")
    spatial = {r["manifest"]: r for r in read(EVIDENCE/"pig-transition-node.csv")}
    columns = list(old[0])
    shared = columns[columns.index("h_rmse"):columns.index("melt_bias")+1]
    scales = {ex: sd for sd, ex in SCALES.items()}
    table = {}
    for r in old:
        if r["experiment"] not in scales or r["arm"] not in ARMS or int(r["year"]) < 65:
            continue
        k = scales[r["experiment"]], r["seed"], r["arm"], r["year"]
        check(k not in table and r["updates"] == "26" and r["did_analysis"] == str(k[-1] == "65"),
              f"Invalid parent schedule {k}")
        n = spatial[r["manifest"]]
        r.update({f+"_p1_rmse": n[f+"_p1_rmse"] for f in FIELDS}, h_peak_node=n["max_h_node"])
        table[k] = r
    return table, shared


def schema(shared):
    metrics = [*shared, *(f+"_"+k for f in FIELDS for k in (*PEAK, *DIST)),
               *RING, "melt_spread", *("active_"+k for k in ACTIVE)]
    # A model field still exists at year 82, but its aligned reference does not.
    terminal = set(shared[shared.index("melt_rmse"):]) | {"h_peak_ref_active"}
    terminal.update(k for k in metrics if k.startswith(("melt_", "active_")))
    return metrics, terminal


def verify(rows, *, cases=JOBS, years=YEARS):
    old, shared = parents()
    anchors = json.loads(PINS.read_text())
    metrics, terminal = schema(shared)
    columns = set((*INDEX, *HASHES, *metrics, *DELTAS))
    expected = set().union(*(grid(*case, years=years) for case in cases))
    check(all(r.keys() == columns for r in rows), "Unexpected matched forecast columns")
    check(len(rows) == len(expected) and {key(r) for r in rows} == expected,
          "Missing, duplicate or unexpected forecast")
    check(len({r["manifest"] for r in rows}) == len(rows), "Reused checkpoint")
    for name in ("truth", "observations"):
        check(len({r[name] for r in rows}) == 1, f"Mixed {name}")
    support = {}
    for r in rows:
        sd, seed, arm, policy, y = k = key(r)
        pin = anchors[f"{sd}-{seed}-{arm}"]
        parent = old[sd, seed, arm, y]
        check(all(re.fullmatch("[a-f0-9]{64}", r[name]) for name in HASHES)
              and r["anchor"] == pin == old[sd, seed, arm, "65"]["manifest"]
              and r["truth"] == parent["truth"] and r["observations"] == parent["observations"],
              f"Foreign archive or anchor {k}")
        if policy == "original":
            check(r["manifest"] == parent["manifest"], f"Different control {k}")
        for name in (*metrics, *DELTAS):
            if (y == "82" and name in terminal) or (policy != "replay" and name in DELTAS):
                check(r[name] == "", f"Unexpected {name} at {k}")
                continue
            value = float(r[name])
            check(math.isfinite(value), f"Nonfinite {name} at {k}")
            if name.endswith(("_coverage90", "_fraction", "_share")):
                check(0 <= value <= 1, f"Invalid fraction {name} at {k}")
            if name.endswith(("_rmse", "_spread", "_width90", "_crps")) or name in (*DELTAS, "gl_distance_m"):
                check(value >= 0, f"Negative {name} at {k}")
            if name.endswith("_peak_node"):
                check(0 <= int(r[name]) < NODES, f"Invalid node {k}")
            if name in parent and (policy == "original" or name.startswith(("reference_", "gl_reference_"))):
                check(math.isclose(value, float(parent[name]), rel_tol=1e-9, abs_tol=1e-10),
                      f"Parent mismatch {name} at {k}")
        if y != "82":
            n = int(r["active_nodes"])
            check(0 < n <= NODES and support.setdefault(y, n) == n, f"Invalid active support {k}")


def average(rows, name, *, rms=False, active=False):
    weights = [int(r["active_nodes"]) if active else 1 for r in rows]
    total = math.fsum(w * float(r[name]) ** (2 if rms else 1) for r, w in zip(rows, weights))
    value = total / sum(weights)
    return math.sqrt(value) if rms else value


def aggregate(rows):
    """Pool squared errors and variances first. Give each active node-date equal weight."""
    melt = [r for r in rows if r["year"] != "82"]
    out = dict(velocity_rmse=average(rows, "velocity_rmse", rms=True),
               gl_distance_m=average(rows, "gl_distance_m"),
               active_nodes=sum(int(r["active_nodes"]) for r in melt))
    for field in (*FIELDS, "active"):
        data = melt if field in ("melt", "active") else rows
        for stat in ("rmse", "spread", "bias", *DIST, "p1_rmse"):
            if field == "active" and stat == "p1_rmse":
                continue
            name = field+"_"+stat
            out[name] = average(data, name, rms=stat in ("spread", "rmse", "p1_rmse"),
                                active=field == "active")
        rmse = out[field+"_rmse"]
        out[field+"_ratio"] = out[field+"_spread"]/rmse if rmse else ""
    for name in DELTAS:
        out[name] = max(float(r[name]) for r in rows) if rows[0]["policy"] == "replay" else ""
    return out


def summarize(rows, *, cases=JOBS, years=YEARS):
    verify(rows, cases=cases, years=years)
    policies = ("original", *dict.fromkeys(c[2] for c in cases))
    summary = []
    for sd, seed, arm, policy in product(SCALES, (*SEEDS, "pooled"), ARMS, policies):
        if policy != "original" and (sd, seed, policy) not in cases and seed != "pooled":
            continue
        if policy == "replay" and seed == "pooled":
            continue
        group = [r for r in rows if r["sd"] == sd and r["arm"] == arm and r["policy"] == policy
                 and seed in ("pooled", r["seed"])]
        summary.append(dict(sd=sd, seed=seed, arm=arm, policy=policy, **aggregate(group)))
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    args = parser.add_mutually_exclusive_group(required=True)
    args.add_argument("source", type=Path, nargs="?")
    args.add_argument("--from-annual", action="store_true")
    parser.add_argument("--surface-band", action="store_true",
                        help="Compare the eight geometry adjustments with years 66–70 of the originals")
    options = parser.parse_args()
    settings = {}
    if options.surface_band:
        settings.update(cases=tuple(product(SCALES, SEEDS, ("surface_band",))), years=YEARS[:5])
    study = "pig-surface-band" if options.surface_band else "pig-matched"
    annual_file, summary_file = (EVIDENCE/f"{study}-{suffix}.csv" for suffix in ("annual", "summary"))
    annual = read(annual_file) if options.from_annual else collect(options.source, **settings)
    scores = summarize(annual, **settings)
    if options.surface_band:
        controls = {key(r): r for r in read(EVIDENCE/ANNUAL)}
        for row in annual:
            if row["policy"] == "original":
                check(same_control(row, controls[key(row)]), "Original forecast scores differ")
    if not options.from_annual:
        write(annual_file, annual)
    write(summary_file, scores)
    print("Verified", len(annual), "annual scores and wrote", len(scores), "summaries")
