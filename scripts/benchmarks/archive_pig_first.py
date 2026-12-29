"""Reconcile the two first-survey score files with the original annual record."""
import argparse
import csv
from itertools import product
from pathlib import Path
import math
import re

EVIDENCE = Path(__file__).resolve().parents[2]/"docs/paper/evidence"
CASES = {"10": "displaced", "100": "stress"}
SEEDS, ARMS = ("137", "211"), ("enkf", "letkf")
RUNS = (*product(CASES, SEEDS, ("defer",)), ("100", "137", "replay"))
FIELDS = ("h", "u", "v", "s", "basal_melt_field")
ANNUAL = EVIDENCE/"pig-first-melt.csv"
SURVEYS = EVIDENCE/"pig-arriving-surveys.csv"


def check(condition, message):
    if not condition:
        raise ValueError(message)


def read(path):
    with path.open(newline="") as f:
        reader = csv.DictReader(f)
        rows = list(reader)
        check(rows and len(set(reader.fieldnames)) == len(reader.fieldnames)
              and all(None not in r and None not in r.values() for r in rows), "Ragged or empty scores")
        return rows


def write(path, rows):
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def collect(folder):
    lines = [line.split() for line in (folder/"score-ids.txt").read_text().splitlines()]
    ids = {tuple(r[:-1]): r[-1] for r in lines}
    next_id = (folder/"next-id.txt").read_text().strip()
    check(len(lines) == len(ids) and set(ids) == set(RUNS)
          and len(set(ids.values()) | {next_id}) == 6, "Expected five paired jobs and a survey job")
    rows = []
    for sd, seed, policy in RUNS:
        data = read(folder/f"scores-{ids[sd, seed, policy]}.csv")
        check(all((r["sd"], r["seed"], r["policy"]) == (sd, seed, policy) for r in data),
              "Unexpected score file")
        rows.extend(data)
    return rows, read(folder/f"scores-{next_id}.csv")


def key(row):
    return row["sd"], row["seed"], row["arm"], int(row["year"])


def verify(rows, surveys):
    parent = {(sd, r["seed"], r["arm"], int(r["year"])): r
              for r in read(EVIDENCE/"pig-background-physics.csv")
              for sd, ex in CASES.items() if ex == r["experiment"]}
    expected = {(sd, seed, arm, y, policy) for sd, seed, policy in RUNS
                for arm in ARMS for y in range(15, 18 if policy == "replay" else 26)}
    actual = {(*key(r), r["policy"]): r for r in rows}
    check(set(actual) == expected and len(rows) == len(expected) == len({r["manifest"] for r in rows}),
          "Missing, duplicated or reused annual state")
    for (sd, seed, arm, year, policy), row in actual.items():
        base = parent[sd, seed, arm, year]
        check(row["anchor"] == parent[sd, seed, arm, 14]["manifest"]
              and row["parent_manifest"] == base["manifest"]
              and re.fullmatch("[0-9a-f]{64}", row["manifest"])
              and row["manifest"] != base["manifest"]
              and all(row[k] == base[k] for k in ("truth", "observations", "updates"))
              and row["deferred"] == str(year == 15 and policy == "defer"), "Run identity or schedule")
        for name in ("h_rmse", "s_rmse", "speed_rmse", "velocity_rmse", "melt_rmse", "forecast_amplitude",
                     "gl_distance_m", "surface_balance_rms", "forecast_profile_rmse"):
            check(0 <= float(row[name]) < math.inf, f"Invalid {name}")
        for field in ("h", "melt", "s"):
            prior = "prior_"+field+"_rmse"
            check(0 <= float(row[prior]) < math.inf if year % 2 else not row[prior], "Wrong prior")
            if year == 15:
                check(math.isclose(float(row[prior]), float(base[prior]), abs_tol=1e-9),
                      "Unmatched first prior")
        if year == 15:
            check(0 <= float(row["first_innovation_gt3"]) <= 1
                  and 0 <= float(row["first_innovation_rms"]) < math.inf
                  and 0 <= float(row["first_innovation_median_abs"]) < math.inf, "Invalid innovations")
        if policy == "replay" or year == 15:
            for field in FIELDS:
                check(0 <= float(row["max_delta_"+field]) < math.inf, "Invalid state difference")
        check(math.isclose(float(row["reference_amplitude"]), float(base["reference_amplitude"])),
              "Melt time alignment")
    survey_keys = set(product(CASES, SEEDS, ARMS, range(15, 26, 2)))
    check(len(surveys) == len(survey_keys) and {key(r) for r in surveys} == survey_keys,
          "Missing or repeated survey")
    for r in surveys:
        row = actual[(*key(r), "defer")]
        check(r["defer_manifest"] == row["manifest"] and r["original_manifest"] == row["parent_manifest"]
              and r["observations"] == row["observations"], "Mismatch in incoming survey")
        for name in ("bias", "rmse", "rms_in_sigma"):
            old, new = [float(r[arm+"_"+name]) for arm in ("original", "defer")]
            check(math.isfinite(old) and math.isfinite(new) and (name == "bias" or min(old, new) >= 0),
                  "Invalid survey score")
            if r["year"] == "15":
                check(math.isclose(old, new, abs_tol=1e-9), "First survey differed")
    for var in FIELDS:
        for label, data in (("replay", [r for r in rows if r["policy"] == "replay"]),
                            ("first", [r for r in rows if r["policy"] == "defer" and r["year"] == "15"])):
            print(label, var, max(float(r["max_delta_"+var]) for r in data))
    print("Verified", len(rows), "annual states and", len(surveys), "paired pre-update means")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, nargs="?", help="Raw PACE scores. Omit to verify archive")
    args = parser.parse_args()
    data, incoming = collect(args.folder) if args.folder else (read(ANNUAL), read(SURVEYS))
    verify(data, incoming)
    if args.folder:
        write(ANNUAL, data)
        write(SURVEYS, incoming)
