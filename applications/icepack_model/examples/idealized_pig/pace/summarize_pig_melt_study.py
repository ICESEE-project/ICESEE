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


def _spread_skill(scores):
    """Ratio of pooled RMS spread to pooled ensemble-mean RMSE."""
    error = math.hypot(*(s["ensemble_mean_rmse"] for s in scores))
    return math.hypot(*(s["rms_member_sd"] for s in scores)) / error if error else None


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
    return {"seeds": seeds, "truth_sha256": truth, "observation_sha256": obs,
            "comparisons": comparisons}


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
