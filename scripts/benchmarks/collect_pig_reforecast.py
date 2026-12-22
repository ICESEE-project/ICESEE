"""Check PACE audit files against the ten paired reports before archiving."""
import argparse
import ast
import csv
import json
import math
from pathlib import Path

EVIDENCE = Path(__file__).resolve().parents[2] / "docs/paper/evidence"
STUDIES = {
    "4b0d73b": (17483916, ("replay", "reduced", "stationary")),
    "0bf22a3": (17484913, ("fitted",)),
    "4338dbd": (17488356, ("trend",)),
}
MELT = "basal_melt_field"


def read(path):
    with path.open() as src:
        return list(csv.DictReader(src))


def write(path, rows):
    with path.open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def compare(a, b):
    require(math.isclose(float(a), float(b), rel_tol=1e-10, abs_tol=1e-12), f"Disagreement {a} vs {b}")


def key(row):
    return int(row["seed"]), row["filter"], row["policy"], int(row["year"]), row["field"]


def validate(project, first_only=False):
    seen = {}
    anchors = {}
    inputs = set()
    reports = []
    for rev, (job, policies) in STUDIES.items():
        summary = project / f"pig82-rf-{rev}-summary"
        audit = read(summary / f"pig-reforecast-{job}.csv")
        require(len(audit) == 44 * len(policies), "Incomplete distribution audit")
        for row in audit:
            require(key(row) not in seen and row["policy"] in policies, "Duplicate or foreign audit record")
            seen[key(row)] = row
        for seed in (137, 211):
            for policy in policies:
                path = project / f"pig82-rf-{rev}-{seed}-{policy}/scores.json"
                report = json.loads(path.read_text())
                require(report["status"] == "passed", "Score did not pass")
                for alg in ("enkf", "letkf"):
                    run = report["runs"][alg]
                    require((run["seed"], run["noise_policy"]) == (seed, policy)
                            and run["source_commit"].startswith(rev), "Unexpected run identity")
                    anchor = run["parent_manifest_sha256"]
                    require(anchors.setdefault((seed, alg), anchor) == anchor, "Unmatched year-65 parent")
                    inputs.add((report["truth_sha256"], run["observation_sha256"]))
                    reports.append(dict(seed=seed, filter=alg, policy=policy, source=run["source_commit"],
                                        parent=anchor, parent_scores=run["parent_report_sha256"],
                                        observations=run["observation_sha256"], truth=report["truth_sha256"],
                                        params=run["params_sha256"]))
                    require([r["year"] for r in run["results"]] == [70, 75, 80, 82], "Missing score date")
                    for event in run["results"]:
                        year = event["year"]
                        for field in (("h", "s") if year == 82 else ("h", "s", MELT)):
                            row = seen[seed, alg, policy, year, field]
                            expected = event["child"]["fields"][field]
                            require(row["manifest"] == event["child"]["manifest_sha256"], "Changed forecast")
                            for name, metric in (("rmse", "ensemble_mean_rmse"), ("bias", "ensemble_mean_bias"),
                                                 ("spread", "rms_member_sd"), ("ratio", "spread_skill")):
                                compare(row[name], expected[metric])
                            compare(seen[seed, alg, "replay", year, field]["rmse"],
                                    event["parent"]["fields"][field]["ensemble_mean_rmse"])
        if rev == "4b0d73b":
            checks = set()
            for line in (summary / f"audit-{job}.out").read_text().splitlines():
                if " maximum replay differences " in line:
                    case, delta = line.split(" maximum replay differences ")
                    diff = ast.literal_eval(delta)
                    require(set(diff) == {"h", "u", "v", "s", MELT}
                            and all(v == 0 for v in diff.values()), "Replay discrepancy")
                    checks.add(case)
            require(checks == {f"{s} {a} year {y}" for s in (137, 211) for a in ("enkf", "letkf")
                               for y in (70, 75, 80, 82)}, "Missing replay checks")
            early = read(summary / "interim-70.csv")
            require(len({key(r) for r in early}) == 36, "Incomplete year-70 check")
            for row in early:
                final = seen[key(row)]
                for metric in ("crps", "coverage90", "width90", "constant_fraction"):
                    compare(row[metric], final[metric])
                compare(row["ensemble_mean_rmse"], final["rmse"])
            if first_only:
                break
    require(len(inputs) == 1 and len(set(anchors.values())) == 4, "Unmatched inputs or duplicate parent")
    return seen, reports


def collect(project):
    scores, reports = validate(project)
    summary = project / "pig82-rf-4338dbd-summary"
    annual = read(summary / "annual-17488358.csv")
    regions = read(summary / "melt-regions-17488359.csv")
    series = {key(row): row for row in annual}
    require(len(annual) == len(series) == 1012 and len(regions) == 120, "Incomplete supplementary files")
    for k, row in scores.items():
        require(series[k]["manifest"] == row["manifest"], "Mismatched annual checkpoint")
        for metric in ("rmse", "spread", "bias"):
            compare(row[metric], series[k][metric])
        if row["field"] == MELT:
            pair = [r for r in regions if key(dict(r, field=MELT)) == k]
            require(len(pair) == 2 and {r["region"] for r in pair} == {"active", "inactive"}
                    and sum(int(r["nodes"]) for r in pair) == 54123, "Mismatched regions")
            for metric in ("rmse", "spread", "bias", "coverage90", "crps", "width90"):
                power = 2 if metric in ("rmse", "spread") else 1
                compare(float(row[metric])**power, sum(int(r["nodes"])*float(r[metric])**power
                                                       for r in pair)/54123)
    write(EVIDENCE / "pig-reforecast.csv", list(scores.values()))
    write(EVIDENCE / "pig-reforecast-runs.csv", reports)
    write(EVIDENCE / "pig-reforecast-annual.csv", annual)
    write(EVIDENCE / "pig-reforecast-melt-regions.csv", regions)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("project", type=Path)
    collect(p.parse_args().project)
