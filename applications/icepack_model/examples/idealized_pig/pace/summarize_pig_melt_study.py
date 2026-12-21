"""Summarize paired 48-member PIG experiments using independent seeds as replicates."""

import argparse
import json
import math
from pathlib import Path
from statistics import mean, stdev

from ICESEE.src.postprocessing.pig_comparison import FIELDS, validate_record

if __package__:
    from .prepare_pig_melt_experiment import VARIANTS
else:
    from prepare_pig_melt_experiment import VARIANTS


FILTERS = {"LETKF": "candidate", "EnKF": "paired_enkf"}
PERIODS = {"early_analysis": tuple(range(15, 40, 2)),
           "late_analysis": tuple(range(41, 66, 2)), "forecast": (70, 75, 80, 82)}


def _spread_skill(scores):
    """Ratio of pooled RMS spread to pooled ensemble-mean RMSE."""
    error = math.hypot(*(s["ensemble_mean_rmse"] for s in scores))
    return math.hypot(*(s["rms_member_sd"] for s in scores)) / error if error else None


def trajectory(rows, key, field):
    """Equal weight per saved date. Preserve the historical forcing convention across runs."""
    def rms(values):
        return math.hypot(*values) / math.sqrt(len(values))

    result = {}
    for period, years in PERIODS.items():
        scores = [rows[y][key]["fields"][field] for y in years]
        result[period] = dict(rmse=rms([v["ensemble_mean_rmse"] for v in scores]),
                              mean_bias=mean(v["ensemble_mean_bias"] for v in scores),
                              spread_skill=_spread_skill(scores))
        if field == "basal_melt_field" and "current_melt_partition" in rows[15][key]:
            current = [rows[y][key]["current_melt_partition"] for y in years if y < 82]
            result[period].update(aligned_dates=len(current),
                                  aligned_melt_rmse=rms([v["melt_rmse"] for v in current]),
                                  mean_mixed_fraction=mean(v["mixed_nodes"]/v["nodes"] for v in current),
                                  mean_mismatch_fraction=mean(v["mismatch_nodes"]/v["nodes"] for v in current))
    events = [rows[y][key] for y in PERIODS["early_analysis"] + PERIODS["late_analysis"]]
    if any("updates" in row for row in events):
        if not all("updates" in row for row in events):
            raise ValueError("Incomplete forecast / analysis series")
        updates = [row["updates"][field] for row in events]
        prior = [v["forecast_rmse"] for v in updates]
        posterior = [v["analysis_rmse"] for v in updates]
        if not all(math.isfinite(v) and v >= 0 for v in prior + posterior):
            raise ValueError("Invalid update RMSE")
        result["same_time_updates"] = dict(
            dates=len(events), improved=sum(b < a for a, b in zip(prior, posterior)),
            prior_rmse=rms(prior), analysis_rmse=rms(posterior),
            mean_update_reduction=mean(prior) - mean(posterior),
            mean_between_update_growth=mean(prior[1:]) - mean(posterior[:-1]))
    return result


def summarize(records):
    """Return paired left-minus-right differences at the analysis and forecast endpoints."""
    groups = {}
    inputs = set()
    for record in records:
        validate_record(record)
        study = record.get("study")
        if not isinstance(study, dict):
            raise ValueError("Missing study metadata")
        seed, variant = study.get("seed"), study.get("variant")
        if type(seed) is not int or not 0 <= seed < 2**31 or variant not in VARIANTS:
            raise ValueError("Invalid study seed or variant")
        runs = groups.setdefault(variant, {})
        if seed in runs:
            raise ValueError(f"Duplicate seed {seed} for {variant}")
        inputs.add((record["truth_sha256"], record["runs"]["candidate"]["observation_sha256"]))
        runs[seed] = {row["year"]: row for row in record["results"]}

    seeds = sorted(groups.get("control", {}))
    if len(seeds) < 2 or any(sorted(runs) != seeds for runs in groups.values()):
        raise ValueError("Require at least two control seeds and identical seeds for each variant")
    if len(inputs) != 1:
        raise ValueError("All study runs must share truth and observations")
    truth, obs = inputs.pop()
    comparisons = []
    for variant in sorted(groups):
        pairs = [((variant, "LETKF"), (variant, "EnKF"))]
        if variant != "control":
            pairs.extend(((variant, f), ("control", f)) for f in FILTERS)
        for left, right in pairs:
            for year in (65, 82):
                for field in FIELDS:
                    a, b = [
                        [groups[v][seed][year][FILTERS[f]]["fields"][field] for seed in seeds]
                        for v, f in (left, right)
                    ]
                    diff = [x["ensemble_mean_rmse"] - y["ensemble_mean_rmse"]
                            for x, y in zip(a, b)]
                    comparisons.append({
                        "left": "/".join(left), "right": "/".join(right),
                        "year": year, "field": field,
                        "mean_rmse_delta": mean(diff),
                        "se_rmse_delta": stdev(diff) / math.sqrt(len(seeds)),
                        "left_spread_skill": _spread_skill(a),
                        "right_spread_skill": _spread_skill(b),
                    })
    trajectories = [
        dict(seed=seed, variant=v, filter=f, field=field, **trajectory(groups[v][seed], key, field))
        for v in sorted(groups) for seed in seeds for f, key in FILTERS.items() for field in FIELDS]
    by_run = {(r["variant"], r["seed"], r["filter"], r["field"]): r for r in trajectories}
    windows = []
    for variant in sorted(set(groups) - {"control"}):
        for name in FILTERS:
            for field in FIELDS:
                for period in PERIODS:
                    def delta(seed):
                        a, b = (by_run[v, seed, name, field][period] for v in (variant, "control"))
                        return a["rmse"] - b["rmse"]
                    changes = [delta(seed) for seed in seeds]
                    windows.append(dict(variant=variant, filter=name, field=field, period=period,
                                        rmse_deltas_in_seed_order=changes, mean_rmse_delta=mean(changes),
                                        se_rmse_delta=stdev(changes) / math.sqrt(len(seeds))))
    return {"seeds": seeds, "truth_sha256": truth, "observation_sha256": obs,
            "comparisons": comparisons, "trajectories": trajectories, "window_comparisons": windows}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("files", type=Path, nargs="+")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    report = summarize(json.loads(path.read_text()) for path in args.files)
    data = json.dumps(report, indent=2, allow_nan=False)
    if args.output:
        args.output.write_text(data + "\n")
    else:
        print(data)


if __name__ == "__main__":
    main()
