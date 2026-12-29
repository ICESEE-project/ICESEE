"""Prepare the 100 m PIG annual survey sensitivity from frozen inputs on PACE."""
import argparse
import json
from pathlib import Path
import shutil

import yaml

if __package__:
    from . import prepare_pig_background as bg
else:
    import prepare_pig_background as bg

paired = bg.paired
FILTERS = ("enkf", "letkf")
WINDOWS = (11, 6)
YEARS = tuple(range(15, 66))
RANKS = 48
OBS = "observation-values-only.h5"
# PACE job 17864930. Only this table is used across filters, histories and seeds.
ANNUAL_SHA256 = "da11157ffd7d35a8986ae8ca3b21bd8c90b3421482381c6734ea86bc71652602"


def configuration(base, case, arm, seed, window):
    if seed not in bg.SEEDS or window not in WINDOWS or arm not in FILTERS:
        raise ValueError("Unknown annual experiment")
    cfg = bg.configuration(base, case, arm, seed, background_sd=100)
    opts = cfg["enkf-parameters"]
    if ((opts["obs_start_time"], opts["obs_max_time"], opts["freq_obs"]) != (15, 65, 2)
            or any(opts.get(k) for k in ("generate_true_state", "generate_nurged_state",
                                         "generate_synthetic_obs", "observation_times",
                                         "observation_time_windows"))):
        raise ValueError("Expected frozen external biennial surveys")
    opts.update(freq_obs=1, basal_melt_trend_window=window)
    if arm == "enkf":
        # Original dates keep the original 1-based stream indices.
        opts["observation_perturbation_stream_ids"] = [
            i // 2 + (27 if i % 2 else 1) for i in range(len(YEARS))]
    return cfg


def prepare(source, case, frozen, observations, seed, window):
    paired.checked(observations, ANNUAL_SHA256)
    if seed not in bg.SEEDS or window not in WINDOWS:
        raise ValueError("Unknown annual experiment")
    paired.prepare(source, case, frozen, False, study_seed=seed, variant="background-moderate-rtpp")
    provenance = case / "provenance.json"
    record = json.loads(provenance.read_text())
    base = yaml.safe_load((frozen / "enkf/full/params.yaml").read_text())
    # Replace only the newly copied surveys. The frozen archive stays read-only.
    shutil.copyfile(observations, case / OBS)
    paired.checked(case / OBS, ANNUAL_SHA256)
    record["files"][OBS] = ANNUAL_SHA256
    for arm in FILTERS:
        params = case / arm / "full/params.yaml"
        cfg = configuration(base, case, arm, seed, window)
        params.write_text(yaml.safe_dump(cfg, sort_keys=False))
        record["files"][str(params.relative_to(case))] = paired.digest(params)
    record.update(study=dict(seed=seed, variant="annual-100m-v1", window=window), ranks=RANKS)
    provenance.write_text(json.dumps(record, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("source", "case", "frozen", "observations"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--seed", type=int, required=True, choices=bg.SEEDS)
    parser.add_argument("--window", type=int, required=True, choices=WINDOWS)
    args = parser.parse_args()
    prepare(args.source.resolve(), args.case.resolve(), args.frozen.resolve(),
            args.observations.resolve(), args.seed, args.window)
