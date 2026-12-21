"""Compare the PIG contraction tests. Run with PROJECT_PATH SHORT_HASH > results.csv.

Each saved date receives equal weight within a period. Melt uses the forcing
at the saved time unless explicitly marked as lagged by one 0.05-year step.
The previous variant is the preceding treatment within the same seed and filter.
"""
import argparse
import csv
import json
import math
from pathlib import Path
import re
from statistics import mean
import sys


VARIANTS = ("moderate-rtpp", "thickness-rtpp", "flotation-rtpp")
FILTERS = {"paired_enkf": "EnKF", "candidate": "LETKF"}
YEARS = list(range(15, 66, 2)) + [70, 75, 80, 82]
FIELDS = {"h": "m", "s": "m", "basal_melt_field": "m/yr"}
PERIODS = {"53": [53], "65": [65], "82": [82], "analysis": YEARS[:26],
           "forecast": YEARS[26:]}


def rms(values):
    if any(not math.isfinite(v) or v < 0 for v in values):
        raise ValueError("Invalid RMSE or spread")
    return math.sqrt(mean(v*v for v in values))


def metrics(rows, field, period):
    years = PERIODS[period]
    melt = field == "basal_melt_field"
    if melt and period == "forecast":
        years = years[:-1]
    stats = [rows[y]["fields"][field] for y in years]
    spread = rms([s["rms_member_sd"] for s in stats])
    timing = "aligned"
    mixed = mismatch = None
    if melt and period != "82":
        aligned = [rows[y]["current_melt_partition"] for y in years]
        rmse = rms([p["melt_rmse"] for p in aligned])
        mixed = mean(p["mixed_nodes"] for p in aligned)
        mismatch = mean(p["mismatch_nodes"] for p in aligned)
    else:
        rmse = rms([s["ensemble_mean_rmse"] for s in stats])
        if melt:
            timing = "reference_lag_0.05yr"
    return dict(period=period, first_year=years[0], last_year=years[-1], dates=len(years),
                field=field, unit=FIELDS[field], timing=timing, rmse=rmse, rms_spread=spread,
                spread_skill=spread/rmse if rmse else None, mean_mixed_nodes=mixed,
                mean_mismatch_nodes=mismatch)


def summarize(project_path, short_hash):
    output = []
    inputs = set()
    for seed in (137, 211):
        initial = None
        previous = {}
        for i, variant in enumerate(VARIANTS):
            prefix = "long-75f7925" if i == 0 else "float-" + short_hash
            name = f"pig82-{prefix}-{seed}-{variant}"
            record = json.loads((project_path / name / "scores-letkf.json").read_text())
            if (record["study"] != dict(seed=seed, variant=variant)
                    or record["status"] != "passed" or record["full_horizon"] is not True
                    or record["through_year"] != 82 or record["analysis_events_scored"] != 26
                    or record["weighting"] != "uniform nodes"
                    or [r["year"] for r in record["results"]] != YEARS):
                raise ValueError(f"Invalid or incomplete report for {name}")
            for key, algorithm in FILTERS.items():
                run = record["runs"][key]
                hashes = record["truth_sha256"], run["observation_sha256"]
                inputs.add(hashes)
                if (run["filter"] != algorithm or len(inputs) != 1
                        or not all(re.fullmatch("[0-9a-f]{64}", s) for s in hashes)
                        or Path(run["root"]).parts[-3:] != (name, algorithm.lower(), "full")):
                    raise ValueError(f"Unmatched inputs or filter in {name} {key}")
                rows = {r["year"]: r[key] for r in record["results"]}
                for year, row in rows.items():
                    if (row["did_analysis"] is not (year <= 65)
                            or row["fields"].keys() != FIELDS.keys()
                            or (year < 82 and row["current_melt_partition"]["nodes"] != 54123)):
                        raise ValueError(f"Invalid scores in {name} {key} year {year}")
                prior = [rows[15]["updates"][f]["forecast_rmse"] for f in FIELDS]
                if initial is None:
                    initial = prior
                if not all(math.isclose(a, b, rel_tol=1e-9) for a, b in zip(initial, prior)):
                    raise ValueError(f"Unmatched first forecast errors in {name} {key}")
                for period in PERIODS:
                    for field in FIELDS:
                        m = metrics(rows, field, period)
                        k = key, period, field
                        output.append(dict(seed=seed, filter=algorithm, variant=variant,
                                           **m, previous_variant=VARIANTS[i-1] if i else None,
                                           rmse_minus_previous=m["rmse"]-previous[k] if i else None))
                        previous[k] = m["rmse"]
    return output


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("project_path", type=Path)
    parser.add_argument("short_hash")
    args = parser.parse_args()
    results = summarize(args.project_path, args.short_hash)
    writer = csv.DictWriter(sys.stdout, fieldnames=results[0].keys(), lineterminator="\n")
    writer.writeheader()
    writer.writerows(results)
